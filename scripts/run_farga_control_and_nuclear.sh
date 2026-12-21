#!/bin/bash
set -euo pipefail
export PATH="/cfs/earth/scratch/xpkk/.conda/envs/olive_cp/bin:$PATH"

BASE="/cfs/earth/scratch/xpkk/Olive_Organel"
DIR="$BASE/results/07_final_216/farga_control"
REF="$BASE/reference/irb_masked/OE9_chl-mit_IRbMasked.fa"
cd "$DIR"

echo "=== 1. Mapping Farga (ERR1346606) to OE9_chl-mit_IRbMasked.fa ==="
bwa-mem2 mem -t 12 -R "@RG\tID:Farga\tSM:Farga\tPL:ILLUMINA" \
  "$REF" ERR1346606_1.fastq.gz ERR1346606_2.fastq.gz \
  | samtools view -@ 4 -b -F 4 - \
  | samtools sort -@ 4 -n -o farga.namesort.bam -

samtools fixmate -@ 4 -m farga.namesort.bam farga.fixmate.bam
samtools sort -@ 4 -o farga.possort.bam farga.fixmate.bam
samtools markdup -@ 4 -r farga.possort.bam farga.dedup.bam
samtools index -@ 4 farga.dedup.bam
rm -f farga.namesort.bam farga.fixmate.bam farga.possort.bam

echo "=== 2. Variant calling on Farga positive control (CP & MT) ==="
bcftools mpileup -Ou -f "$REF" -q 30 -Q 20 -d 2000 -a FORMAT/DP,FORMAT/AD farga.dedup.bam \
  | bcftools call -mv --ploidy 1 -Ou \
  | bcftools norm -m -any -f "$REF" -Oz -o farga_raw.vcf.gz
bcftools index farga_raw.vcf.gz

echo "=== 3. Preparing OLEA9 nuclear-only FASTA (excluding organellar contigs) & BLAST DB ==="
python3 - << 'PYEOF'
import gzip
from pathlib import Path
src = Path("GCA_902713445.1_OLEA9_genomic.fna.gz")
dst = Path("OLEA9_nuclear_only.fa")
skip = False
excl, kept = [], 0
with gzip.open(src, "rt") as fin, dst.open("w") as fout:
    for line in fin:
        if line.startswith(">"):
            low = line.lower()
            if any(k in low for k in ("lr743800", "lr743801", "chloroplast", "plastid", "mitochondri")):
                skip = True
                excl.append(line.strip()[:80])
            else:
                skip = False
                kept += 1
        if not skip:
            fout.write(line)
print(f"  Nuclear contigs kept: {kept} | Excluded organellar contigs ({len(excl)}):")
for e in excl:
    print("    " + e)
PYEOF

makeblastdb -in OLEA9_nuclear_only.fa -dbtype nucl -out olea9_nuc_db >/dev/null

echo "=== 4. Evaluating Farga control SNPs + Nuclear NUMT/NUPT BLAST for 23 Iran MT SNPs & CP 66347 ==="
python3 - << 'PYEOF'
import csv, gzip, subprocess
from collections import Counter
from pathlib import Path

BASE = Path("/cfs/earth/scratch/xpkk/Olive_Organel")
DIR  = BASE / "results/07_final_216/farga_control"
OUT  = BASE / "results/07_final_216"

# الف) محاسبه عمق میانه Farga در CP (LSC/SSC و IRa) و MT
def median_from_hist(hist):
    tot = sum(hist.values())
    if tot == 0: return 0.0
    m1, m2 = (tot - 1)//2, tot//2
    acc = 0; v1 = v2 = None
    for k in sorted(hist):
        acc += hist[k]
        if v1 is None and acc > m1: v1 = k
        if acc > m2: v2 = k; break
    return (v1 + v2) / 2.0

p = subprocess.Popen(["samtools", "depth", "-a", str(DIR / "farga.dedup.bam")], stdout=subprocess.PIPE, text=True)
cp_lsc, cp_ira, mt_h = Counter(), Counter(), Counter()
cp_d, mt_d = {}, {}
for line in p.stdout:
    ctg, pos_s, d_s = line.split("\t")
    pos, d = int(pos_s), int(d_s)
    if "LR743800.1" in ctg:
        if 129917 <= pos <= 155658: continue
        cp_d[pos] = d
        if 86613 <= pos <= 112354: cp_ira[d] += 1
        else: cp_lsc[d] += 1
    elif "LR743801.1" in ctg:
        mt_d[pos] = d
        mt_h[d] += 1
p.wait()
med_lsc = median_from_hist(cp_lsc)
med_ira = median_from_hist(cp_ira)
med_mt  = median_from_hist(mt_h)
print(f"Farga Depths -> CP LSC/SSC median={med_lsc:.1f}x | CP IRa median={med_ira:.1f}x (ratio={med_ira/max(1,med_lsc):.2f}x) | MT median={med_mt:.1f}x")

# خواندن ماسک لایه ۱ و ۲ میتوکندری
mask_iv = []
for line in (BASE / "results/03_variants/mt/qc_eval/layer1_2_primary_mask.bed").open():
    if line.strip():
        _, s, e = line.strip().split("\t")[:3]
        mask_iv.append((int(s), int(e)))
def in_mt_mask(pos1):
    p0 = pos1 - 1
    return any(s <= p0 < e for s, e in mask_iv)

# شمارش SNPهای باکیفیت Farga علیه مرجع خودش (OE9)
cp_snps, mt_snps = [], []
with gzip.open(DIR / "farga_raw.vcf.gz", "rt") as fh:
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
            if 129917 <= pos <= 155658: continue
            d = cp_d.get(pos, 0)
            exp = 2.0 * med_lsc if (86613 <= pos <= 112354) else med_lsc
            if 0.3 * exp <= d <= 2.0 * exp:
                cp_snps.append((pos, ref, alt, a0, a1, d))
        elif "LR743801.1" in ctg:
            if in_mt_mask(pos): continue
            d = mt_d.get(pos, 0)
            if 0.3 * med_mt <= d <= 2.0 * med_mt:
                mt_snps.append((pos, ref, alt, a0, a1, d))

print(f"Farga Positive Control SNPs vs OE9 (AD>=90%, DP>=10, 0.3-2.0x median, L1+L2 masked):")
print(f"  CP SNPs = {len(cp_snps)} -> {cp_snps}")
print(f"  MT SNPs = {len(mt_snps)} -> {mt_snps}")

# ب) ساخت پروب 101bp برای ۲۳ SNP میتوکندری ایران + CP 66347 و BLAST علیه ژنوم هسته‌ای OLEA9
ref_seqs = {}
cur = None
for line in (BASE / "reference/OE9_chl-mit.fa").open():
    if line.startswith(">"):
        cur = "CP" if "LR743800.1" in line else "MT"
        ref_seqs[cur] = []
    else:
        ref_seqs[cur].append(line.strip())
cp_seq = "".join(ref_seqs["CP"])
mt_seq = "".join(ref_seqs["MT"])

probes = DIR / "diag_snps_101bp.fa"
with probes.open("w") as out:
    out.write(f">CP_66347\n{cp_seq[66347-51:66347+50]}\n")
    for r in csv.DictReader((OUT / "iran_mt_diagnostic_snps.tsv").open(), delimiter="\t"):
        pos = int(r["Pos"])
        out.write(f">MT_{pos}\n{mt_seq[pos-51:pos+50]}\n")

res = subprocess.run(
    ["blastn", "-task", "megablast", "-query", str(probes), "-db", str(DIR / "olea9_nuc_db"),
     "-evalue", "1e-5", "-max_target_seqs", "5",
     "-outfmt", "6 qseqid sseqid pident length qstart qend sstart send evalue"],
    capture_output=True, text=True, check=True
)
hits = {}
for line in res.stdout.splitlines():
    qid, sid, pid, alen, qs, qe, ss, se, ev = line.split("\t")
    qs, qe, alen, pid = int(qs), int(qe), int(alen), float(pid)
    # فقط hitهایی که پایه مرکزی (51) را پوشش دهند و طول >= 50 و pid >= 85%
    if qs <= 51 <= qe and alen >= 50 and pid >= 85.0:
        if qid not in hits or pid > hits[qid][1]:
            hits[qid] = (sid, pid, alen, f"{ss}-{se}")

print(f"\nNuclear NUMT/NUPT BLAST Check (OLEA9 nuclear-only, len>=50bp, pid>=85%, covering SNP base):")
print(f"  CP_66347: {hits.get('CP_66347', 'CLEAN (no nuclear hit)')}")
n_hit = 0
for r in csv.DictReader((OUT / "iran_mt_diagnostic_snps.tsv").open(), delimiter="\t"):
    qid = f"MT_{r['Pos']}"
    h = hits.get(qid)
    if h:
        n_hit += 1
        print(f"  {qid:10s} (AD95={r['In_AD95']:5s}): NUCLEAR HIT -> {h[0]} pid={h[1]:.1f}% len={h[2]} ({h[3]})")
    else:
        print(f"  {qid:10s} (AD95={r['In_AD95']:5s}): CLEAN")
print(f"Summary: {n_hit}/23 Iranian diagnostic MT SNPs have nuclear BLAST hits (>=85% id, >=50bp).")
PYEOF
