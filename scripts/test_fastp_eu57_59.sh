#!/bin/bash
set -euo pipefail
export PATH="/cfs/earth/scratch/xpkk/.conda/envs/olive_cp/bin:$PATH"

BASE="/cfs/earth/scratch/xpkk/Olive_Organel"
REF="$BASE/reference/irb_masked/OE9_chl-mit_IRbMasked.fa"
WORK="$BASE/results/08_remapped_irb/fastp_sensitivity_test"
mkdir -p "$WORK"

for PAIR in "EU57:ERR3698231" "EU59:ERR3698229"; do
  S="${PAIR%%:*}"
  ACC="${PAIR##*:}"
  echo "=== Testing $S ($ACC) with EU70-114 default fastp (--detect_adapter_for_pe) ==="
  SUB="${ACC:0:6}"
  LAST="00${ACC: -1}"
  URL1="ftp://ftp.sra.ebi.ac.uk/vol1/fastq/${SUB}/${LAST}/${ACC}/${ACC}_1.fastq.gz"
  URL2="ftp://ftp.sra.ebi.ac.uk/vol1/fastq/${SUB}/${LAST}/${ACC}/${ACC}_2.fastq.gz"

  curl -sS -L -o "$WORK/${S}_raw_1.fq.gz" "$URL1"
  curl -sS -L -o "$WORK/${S}_raw_2.fq.gz" "$URL2"

  fastp -i "$WORK/${S}_raw_1.fq.gz" -I "$WORK/${S}_raw_2.fq.gz" \
        -o "$WORK/${S}_trim_1.fq.gz" -O "$WORK/${S}_trim_2.fq.gz" \
        --detect_adapter_for_pe --thread 8 \
        --html "$WORK/${S}_fastp.html" --json "$WORK/${S}_fastp.json" 2>&1 | tail -n 5

  bwa-mem2 mem -t 8 -R "@RG\tID:${S}\tSM:${S}\tPL:ILLUMINA" "$REF" \
    "$WORK/${S}_trim_1.fq.gz" "$WORK/${S}_trim_2.fq.gz" \
    | samtools fixmate -m -u -@ 4 - - \
    | samtools view -u -G 12 -@ 4 - \
    | samtools sort -@ 4 -m 2G -o "$WORK/${S}.default_fastp.bam" -
  samtools index "$WORK/${S}.default_fastp.bam"

  rm -f "$WORK/${S}_raw_"*.fq.gz "$WORK/${S}_trim_"*.fq.gz
done

echo ""
echo "=== Comparing genotypes at ALL Frozen CP (193) & MT (473) sites: original (-q 20 -u 30 -l 50) vs default fastp ==="
python3 - << 'PYEOF'
import gzip, subprocess
from pathlib import Path

BASE   = Path("/cfs/earth/scratch/xpkk/Olive_Organel")
REF    = BASE / "reference/irb_masked/OE9_chl-mit_IRbMasked.fa"
WORK   = BASE / "results/08_remapped_irb/fastp_sensitivity_test"
FROZEN = BASE / "results/10_frozen_215"

def check_org(org, vcf_gz):
    sites = []
    with gzip.open(vcf_gz, "rt") as fh:
        for l in fh:
            if l.startswith("#CHROM"):
                hdr = l.rstrip("\n").split("\t")[9:]
                continue
            if l.startswith("#"): continue
            p = l.rstrip("\n").split("\t")
            pos = int(p[1])
            gts = {s: f.split(":")[0] for s, f in zip(hdr, p[9:])}
            sites.append((p[0], pos, p[3], p[4], gts))
    reg_f = WORK / f"{org}_sites_215.tsv"
    with reg_f.open("w") as out:
        for ctg, pos, *_ in sites:
            out.write(f"{ctg}\t{pos}\n")

    for s in ["EU57", "EU59"]:
        bam = WORK / f"{s}.default_fastp.bam"
        cmd = f"bcftools mpileup -f {REF} -q 30 -Q 20 -T {reg_f} -a FORMAT/AD,FORMAT/DP -Ou {bam} | bcftools call -m --ploidy 1 -Ov"
        res = subprocess.run(cmd, shell=True, capture_output=True, text=True, check=True)
        new_gt = {}
        for l in res.stdout.splitlines():
            if l.startswith("#"): continue
            p = l.split("\t")
            pos = int(p[1])
            fmt = p[8].split(":")
            fld = p[9].split(":")
            ad = fld[fmt.index("AD")] if "AD" in fmt else "."
            if ad == "." or "," not in ad:
                new_gt[pos] = "."
                continue
            vals = list(map(int, ad.split(",")))
            dp = sum(vals)
            if dp < 10:
                new_gt[pos] = "."
                continue
            mx = max(vals)
            if mx / dp < 0.90:
                new_gt[pos] = "."
            else:
                idx = vals.index(mx)
                al_list = [p[3]] + p[4].split(",")
                new_gt[pos] = al_list[idx] if idx < len(al_list) else "."

        same = diff = newly_n = prev_n = 0
        diff_pos = []
        for ctg, pos, ref, alt, gts in sites:
            og = gts[s]
            o_al = ref if og == "0" else (alt if og == "1" else ".")
            n_al = new_gt.get(pos, ".")
            if o_al == "." and n_al == ".": same += 1
            elif o_al == ".": prev_n += 1
            elif n_al == ".": newly_n += 1
            elif o_al == n_al: same += 1
            else:
                diff += 1
                diff_pos.append((pos, o_al, n_al))
        print(f"  {org} | {s}: total_sites={len(sites)} | IDENTICAL={same} | DISCORDANT={diff} | prev_N_now_called={prev_n} | prev_called_now_N={newly_n} | diffs={diff_pos[:5]}")

check_org("CP", FROZEN / "cp_215_frozen.vcf.gz")
check_org("MT", FROZEN / "mt_215_frozen_biallelic.vcf.gz")
PYEOF
echo "=== FASTP SENSITIVITY TEST DONE ==="
