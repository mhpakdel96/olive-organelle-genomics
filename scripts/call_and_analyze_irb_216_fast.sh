#!/bin/bash
set -euo pipefail
export PATH="/cfs/earth/scratch/xpkk/.conda/envs/olive_cp/bin:$PATH"

BASE="/cfs/earth/scratch/xpkk/Olive_Organel"
REF="$BASE/reference/irb_masked/OE9_chl-mit_IRbMasked.fa"
BAMS_DIR="$BASE/results/08_remapped_irb/bams"
OUT="$BASE/results/08_remapped_irb/final_call"
PHY="$BASE/results/05_phylogeny/final_216_irb"
CHUNKS="$OUT/chunks"
mkdir -p "$OUT" "$PHY" "$CHUNKS"

awk -F'\t' -v d="$BAMS_DIR" 'NR>1{print d"/"$1".irb_masked.bam"}' \
  "$BASE/results/07_final_216/olive_216_metadata.tsv" > "$OUT/bams_216.list"
echo "=== 1. Verified $(wc -l < "$OUT/bams_216.list") remapped BAMs ==="

CP_CTG=$(awk '$1 ~ /LR743800.1/{print $1}' "${REF}.fai")
MT_CTG=$(awk '$1 ~ /LR743801.1/{print $1}' "${REF}.fai")

# ساخت 4 پنجره برای CP (0..129916) و 8 پنجره برای MT (0..710796) بدون هم‌پوشانی
rm -f "$CHUNKS"/chunk_*.bed "$CHUNKS"/chunk_*.vcf.gz*
python3 - "$CP_CTG" "$MT_CTG" "$CHUNKS" << 'PYEOF'
import sys
from pathlib import Path
cp_ctg, mt_ctg, cdir = sys.argv[1], sys.argv[2], Path(sys.argv[3])
cp_bounds = [(0, 32500), (32500, 65000), (65000, 97500), (97500, 129916)]
for i, (s, e) in enumerate(cp_bounds, 1):
    (cdir / f"chunk_cp_{i:02d}.bed").write_text(f"{cp_ctg}\t{s}\t{e}\n")
mt_step = 90000
mt_len = 710796
idx = 1
for s in range(0, mt_len, mt_step):
    e = min(s + mt_step, mt_len)
    (cdir / f"chunk_mt_{idx:02d}.bed").write_text(f"{mt_ctg}\t{s}\t{e}\n")
    idx += 1
PYEOF

echo "=== 2. Parallel bcftools mpileup + call across 12 genomic chunks ==="
run_chunk() {
  local bed="$1"
  local vcf="${bed%.bed}.vcf.gz"
  bcftools mpileup -Ou -f "$REF" -R "$bed" -b "$OUT/bams_216.list" \
    -q 30 -Q 20 -d 1000 -a FORMAT/DP,FORMAT/AD \
    | bcftools call -mv --ploidy 1 -Ou \
    | bcftools norm -m -any -f "$REF" -Oz -o "$vcf"
  bcftools index -f "$vcf"
}
export -f run_chunk
export REF OUT

ls "$CHUNKS"/chunk_*.bed | xargs -P 12 -I {} bash -c 'run_chunk "$@"' _ {}

bcftools concat -Oz -o "$OUT/cp_216_irb_raw.vcf.gz" "$CHUNKS"/chunk_cp_*.vcf.gz
bcftools index -f "$OUT/cp_216_irb_raw.vcf.gz"
bcftools concat -Oz -o "$OUT/mt_216_irb_raw.vcf.gz" "$CHUNKS"/chunk_mt_*.vcf.gz
bcftools index -f "$OUT/mt_216_irb_raw.vcf.gz"
rm -rf "$CHUNKS"

echo "=== 3. Running filtering, callable depths, stats & IQ-TREE from existing pipeline ==="
# اجرای دقیق بخش‌های 3 و 4 از اسکریپت قبلی بدون تکرار mpileup
sed -n '/^python3 - << '\''PYEOF'\''/,$p' "$BASE/scripts/06_final_216/call_and_analyze_irb_216.sh" | bash
