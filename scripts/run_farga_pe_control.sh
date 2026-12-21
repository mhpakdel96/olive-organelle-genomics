#!/bin/bash
set -euo pipefail
export PATH="/cfs/earth/scratch/xpkk/.conda/envs/olive_cp/bin:$PATH"

BASE="/cfs/earth/scratch/xpkk/Olive_Organel"
DIR="$BASE/results/07_final_216/farga_control"
REF="$BASE/reference/irb_masked/OE9_chl-mit_IRbMasked.fa"
cd "$DIR"

# 1. دانلود ران استاندارد Paired-End فارگا (ERR375846, Insert=250bp, 10Gb)
echo "=== 1. Downloading Farga standard PE run ERR375846 ==="
wget -q -c ftp://ftp.sra.ebi.ac.uk/vol1/fastq/ERR375/ERR375846/ERR375846_1.fastq.gz
wget -q -c ftp://ftp.sra.ebi.ac.uk/vol1/fastq/ERR375/ERR375846/ERR375846_2.fastq.gz

# 2. مپینگ و حذف تکرارها روی مرجع IRb-masked
echo "=== 2. Mapping ERR375846 to OE9_chl-mit_IRbMasked.fa ==="
bwa-mem2 mem -t 12 -R "@RG\tID:Farga_PE\tSM:Farga_PE\tPL:ILLUMINA" \
  "$REF" ERR375846_1.fastq.gz ERR375846_2.fastq.gz \
  | samtools view -@ 4 -b -F 4 - \
  | samtools sort -@ 4 -n -o farga_pe.ns.bam -

samtools fixmate -@ 4 -m farga_pe.ns.bam farga_pe.fm.bam
samtools sort -@ 4 -o farga_pe.ps.bam farga_pe.fm.bam
samtools markdup -@ 4 -r farga_pe.ps.bam farga_pe.dedup.bam
samtools index -@ 4 farga_pe.dedup.bam
rm -f farga_pe.ns.bam farga_pe.fm.bam farga_pe.ps.bam

# 3. فراخوانی واریانت و ارزیابی با همان فیلترهای اصلی پایپ‌لاین
echo "=== 3. Calling & evaluating SNPs on Farga PE positive control ==="
bcftools mpileup -Ou -f "$REF" -q 30 -Q 20 -d 2000 -a FORMAT/DP,FORMAT/AD farga_pe.dedup.bam \
  | bcftools call -mv --ploidy 1 -Ou \
  | bcftools norm -m -any -f "$REF" -Oz -o farga_pe_raw.vcf.gz
bcftools index farga_pe_raw.vcf.gz

python3 - << 'PYEOF'
import gzip, subprocess
from collections import Counter
from pathlib import Path

BASE = Path("/cfs/earth/scratch/xpkk/Olive_Organel")
DIR  = BASE / "results/07_final_216/farga_control"

def med(hist):
    tot = sum(hist.values())
    if not tot: return 0.0
    m1, m2 = (tot - 1)//2, tot//2
    acc = 0; v1 = v2 = None
    for k in sorted(hist):
        acc += hist[k]
        if v1 is None and acc > m1: v1 = k
        if acc > m2: v2 = k; break
    return (v1 + v2) / 2.0

p = subprocess.Popen(["samtools", "depth", "-a", "-Q", "30", str(DIR / "farga_pe.dedup.bam")], stdout=subprocess.PIPE, text=True)
cp_lsc, cp_ira, mt_h = Counter(), Counter(), Counter()
cp_d, mt_d = {}, {}
for line in p.stdout:
    ctg, pos_s, d_s = line.split("\t")
    pos, d = int(pos_s), int(d_s)
    if "LR743800.1" in ctg:
        if pos > 129916: continue
        cp_d[pos] = d
        if 86613 <= pos <= 112354: cp_ira[d] += 1
        else: cp_lsc[d] += 1
    elif "LR743801.1" in ctg:
        mt_d[pos] = d
        mt_h[d] += 1
p.wait()

ml, mi, mm = med(cp_lsc), med(cp_ira), med(mt_h)
print(f"Farga PE (ERR375846) MQ>=30 Depths -> CP LSC/SSC={ml:.1f}x | CP IRa={mi:.1f}x ({mi/max(1,ml):.2f}x) | MT={mm:.1f}x")

mask_iv = [tuple(map(int, l.split("\t")[1:3])) for l in (BASE / "results/03_variants/mt/qc_eval/layer1_2_primary_mask.bed").open() if l.strip()]
def in_mt_mask(pos1):
    p0 = pos1 - 1
    return any(s <= p0 < e for s, e in mask_iv)

cp_snps, mt_snps = [], []
with gzip.open(DIR / "farga_pe_raw.vcf.gz", "rt") as fh:
    for line in fh:
        if line.startswith("#"): continue
        parts = line.rstrip("\n").split("\t")
        ctg, pos, ref, alt = parts[0], int(parts[1]), parts[3], parts[4]
        if len(ref) != 1 or len(alt) != 1: continue
        if parts[5] != "." and float(parts[5]) < 30: continue
        mq = 60.0
        for kv in parts[7].split(";"):
            if kv.startswith("MQ="): mq = float(kv.split("=")[1]); break
        if mq < 30: continue
        i_ad = parts[8].split(":").index("AD")
        ads = [int(x) if x.isdigit() else 0 for x in parts[9].split(":")[i_ad].split(",")]
        a0, a1 = (ads[0] if len(ads)>0 else 0), (ads[1] if len(ads)>1 else 0)
        tot = a0 + a1
        if tot < 10 or (a1 / tot) < 0.90: continue
        if "LR743800.1" in ctg:
            if pos > 129916: continue
            d = cp_d.get(pos, 0)
            exp = 2.0 * ml if (86613 <= pos <= 112354) else ml
            if 0.3 * exp <= d <= 2.0 * exp:
                cp_snps.append((pos, ref, alt, a0, a1, d))
        elif "LR743801.1" in ctg:
            if in_mt_mask(pos): continue
            d = mt_d.get(pos, 0)
            if 0.3 * mm <= d <= 2.0 * mm:
                mt_snps.append((pos, ref, alt, a0, a1, d))

print(f"Farga PE Control SNPs vs OE9 (AD>=90%, DP>=10, 0.3-2.0x, IRa=2x, MT L1+L2 masked):")
print(f"  CP SNPs = {len(cp_snps)} -> {cp_snps}")
print(f"  MT SNPs = {len(mt_snps)} -> {mt_snps}")
PYEOF
