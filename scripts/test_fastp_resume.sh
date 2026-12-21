#!/bin/bash
set -euo pipefail
export PATH="/cfs/earth/scratch/xpkk/.conda/envs/olive_cp/bin:$PATH"

BASE="/cfs/earth/scratch/xpkk/Olive_Organel"
REF="$BASE/reference/irb_masked/OE9_chl-mit_IRbMasked.fa"
BAMS="$BASE/results/08_remapped_irb/bams"
WORK="$BASE/results/08_remapped_irb/fastp_sensitivity_test"
FROZEN="$BASE/results/10_frozen_215"
mkdir -p "$WORK"

# پاک‌سازی فایل tmp ناقص EU82
rm -f "$WORK"/EU82.strict_fastp.bam.tmp.*

echo "=== STEP 1: Finish local strict-fastp test on EU75, EU82, EU94, EU108 ==="
for S in EU75 EU82 EU94 EU108; do
  if [[ -f "$WORK/${S}.strict_fastp.bam.bai" ]]; then
    echo "  $S already done, skipping."
    continue
  fi
  if [[ ! -f "$WORK/${S}_strict_1.fq.gz" || ! -f "$WORK/${S}_strict_2.fq.gz" ]]; then
    echo "  Extracting & trimming $S..."
    samtools collate -@ 4 -u -O "$BAMS/${S}.irb_masked.bam" "$WORK/col_${S}" \
      | samtools fastq -@ 4 -1 "$WORK/${S}_r1.fq.gz" -2 "$WORK/${S}_r2.fq.gz" -0 /dev/null -s /dev/null -n 2>/dev/null
    fastp -i "$WORK/${S}_r1.fq.gz" -I "$WORK/${S}_r2.fq.gz" \
          -o "$WORK/${S}_strict_1.fq.gz" -O "$WORK/${S}_strict_2.fq.gz" \
          -w 8 --detect_adapter_for_pe -q 20 -u 30 -l 50 \
          -h "$WORK/${S}_strict.html" -j "$WORK/${S}_strict.json" 2>/dev/null
    rm -f "$WORK/${S}_r1.fq.gz" "$WORK/${S}_r2.fq.gz"
  else
    echo "  Reusing existing trimmed FASTQs for $S..."
    rm -f "$WORK/${S}_r1.fq.gz" "$WORK/${S}_r2.fq.gz"
  fi

  echo "  Mapping $S..."
  bwa-mem2 mem -t 8 -R "@RG\tID:${S}\tSM:${S}\tPL:ILLUMINA" "$REF" \
    "$WORK/${S}_strict_1.fq.gz" "$WORK/${S}_strict_2.fq.gz" 2>/dev/null \
    | samtools fixmate -m -u -@ 2 - - \
    | samtools view -u -G 12 -@ 2 - \
    | samtools sort -@ 4 -m 1G -T "$WORK/tmp_${S}" -o "$WORK/${S}.strict_fastp.bam" -
  samtools index "$WORK/${S}.strict_fastp.bam"
  rm -f "$WORK/${S}_strict_1.fq.gz" "$WORK/${S}_strict_2.fq.gz"
done

run_concordance() {
python3 -u - "$@" << 'PYEOF'
import gzip, subprocess, sys
from pathlib import Path

BASE   = Path("/cfs/earth/scratch/xpkk/Olive_Organel")
REF    = BASE / "reference/irb_masked/OE9_chl-mit_IRbMasked.fa"
WORK   = BASE / "results/08_remapped_irb/fastp_sensitivity_test"
FROZEN = BASE / "results/10_frozen_215"

mode = sys.argv[1]
if mode == "local4":
    tests = [
        ("EU75",  "strict_fastp", "default -> strict(-q20 -u30 -l50)"),
        ("EU82",  "strict_fastp", "default -> strict(-q20 -u30 -l50)"),
        ("EU94",  "strict_fastp", "default -> strict(-q20 -u30 -l50)"),
        ("EU108", "strict_fastp", "default -> strict(-q20 -u30 -l50)"),
    ]
else:
    tests = [("EU57", "default_fastp", "strict -> default")]

for org, vcf_gz in [("CP", FROZEN / "cp_215_frozen.vcf.gz"), ("MT", FROZEN / "mt_215_frozen_biallelic.vcf.gz")]:
    sites = []
    with gzip.open(vcf_gz, "rt") as fh:
        for l in fh:
            if l.startswith("#CHROM"): hdr = l.rstrip("\n").split("\t")[9:]; continue
            if l.startswith("#"): continue
            p = l.rstrip("\n").split("\t")
            sites.append((p[0], int(p[1]), p[3], p[4], {s: f.split(":")[0] for s, f in zip(hdr, p[9:])}))
    reg_f = WORK / f"{org}_sites_215.tsv"
    reg_f.write_text("".join(f"{c}\t{pos}\n" for c, pos, *_ in sites))

    print(f"  --- {org} ({len(sites)} frozen sites) ---", flush=True)
    for s, tag, desc in tests:
        bam = WORK / f"{s}.{tag}.bam"
        cmd = f"bcftools mpileup -f {REF} -q 30 -Q 20 -T {reg_f} -a FORMAT/AD,FORMAT/DP -Ou {bam} | bcftools call -m --ploidy 1 -Ov"
        res = subprocess.run(cmd, shell=True, capture_output=True, text=True, check=True)
        new_gt = {}
        for l in res.stdout.splitlines():
            if l.startswith("#"): continue
            p = l.split("\t")
            pos = int(p[1])
            fmt, fld = p[8].split(":"), p[9].split(":")
            ad = fld[fmt.index("AD")] if "AD" in fmt else "."
            if ad == "." or "," not in ad: new_gt[pos] = "."; continue
            vals = list(map(int, ad.split(",")))
            dp = sum(vals)
            if dp < 10 or (max(vals) / dp) < 0.90: new_gt[pos] = "."
            else:
                al_list = [p[3]] + p[4].split(",")
                idx = vals.index(max(vals))
                new_gt[pos] = al_list[idx] if idx < len(al_list) else "."

        same = diff = prev_n = newly_n = 0
        dpos = []
        for c, pos, ref, alt, gts in sites:
            og = gts[s]
            o_al = ref if og == "0" else (alt if og == "1" else ".")
            n_al = new_gt.get(pos, ".")
            if o_al == n_al: same += 1
            elif o_al == ".": prev_n += 1
            elif n_al == ".": newly_n += 1
            else: diff += 1; dpos.append((pos, o_al, n_al))
        print(f"  {s:6s} [{desc:33s}] | IDENTICAL={same:3d}/{len(sites)} | DISCORDANT={diff} | prevN->called={prev_n} | called->N={newly_n} | diffs={dpos[:3]}", flush=True)
PYEOF
}

echo ""
echo "=== STEP 2: Concordance for 4 Local Samples (EU75, EU82, EU94, EU108) ==="
run_concordance local4

echo ""
echo "=== STEP 3: Resuming ENA HTTPS download for EU57 (ERR3698231) with default fastp ==="
S="EU57"; ACC="ERR3698231"
URL1="https://ftp.sra.ebi.ac.uk/vol1/fastq/ERR369/001/ERR3698231/ERR3698231_1.fastq.gz"
URL2="https://ftp.sra.ebi.ac.uk/vol1/fastq/ERR369/001/ERR3698231/ERR3698231_2.fastq.gz"
curl -fSL -C - --retry 20 --retry-delay 15 -o "$WORK/${S}_raw_1.fq.gz" "$URL1"
curl -fSL -C - --retry 20 --retry-delay 15 -o "$WORK/${S}_raw_2.fq.gz" "$URL2"

fastp -i "$WORK/${S}_raw_1.fq.gz" -I "$WORK/${S}_raw_2.fq.gz" \
      -o "$WORK/${S}_trim_1.fq.gz" -O "$WORK/${S}_trim_2.fq.gz" \
      --detect_adapter_for_pe --thread 8 \
      --html "$WORK/${S}_def.html" --json "$WORK/${S}_def.json" 2>/dev/null

bwa-mem2 mem -t 8 -R "@RG\tID:${S}\tSM:${S}\tPL:ILLUMINA" "$REF" \
  "$WORK/${S}_trim_1.fq.gz" "$WORK/${S}_trim_2.fq.gz" 2>/dev/null \
  | samtools fixmate -m -u -@ 2 - - \
  | samtools view -u -G 12 -@ 2 - \
  | samtools sort -@ 4 -m 1G -T "$WORK/tmp_${S}" -o "$WORK/${S}.default_fastp.bam" -
samtools index "$WORK/${S}.default_fastp.bam"
rm -f "$WORK/${S}_raw_"*.fq.gz "$WORK/${S}_trim_"*.fq.gz

echo ""
echo "=== STEP 4: Concordance for EU57 (strict -> default fastp) ==="
run_concordance eu57
echo "=== ALL FASTP CHECKS DONE ==="
