#!/bin/bash
set -euo pipefail
export PATH="/cfs/earth/scratch/xpkk/.conda/envs/olive_cp/bin:$PATH"

BASE="/cfs/earth/scratch/xpkk/Olive_Organel"
OUT="$BASE/results/08_remapped_irb/final_call"
PHY="$BASE/results/05_phylogeny/final_216_irb"
DELIV="$BASE/results/09_final_deliverables"
mkdir -p "$PHY" "$DELIV"

echo "=== Running CP & MT IQ-TREE in parallel with -nm 5000 ==="

iqtree3 -s "$OUT/cp_216_irb_ad90_reldp.fasta" \
  -pre "$PHY/cp_216_irb_ad90_reldp" \
  -m MFP+ASC -B 1000 -nm 5000 -alrt 1000 -o IC150b \
  -nt AUTO -ntmax 4 --redo > "$PHY/cp_nm5000.stdout" 2>&1 &
PID_CP=$!

iqtree3 -s "$OUT/mt_216_irb_ad90_reldp_L12.fasta" \
  -pre "$PHY/mt_216_irb_ad90_reldp_L12" \
  -m MFP+ASC -B 1000 -nm 5000 -alrt 1000 -o IC150b \
  -nt AUTO -ntmax 4 --redo > "$PHY/mt_nm5000.stdout" 2>&1 &
PID_MT=$!

wait $PID_CP
wait $PID_MT

cp "$PHY/cp_216_irb_ad90_reldp.treefile" "$DELIV/"
cp "$PHY/mt_216_irb_ad90_reldp_L12.treefile" "$DELIV/"

echo ""
echo "=== Convergence & Best Score Summary ==="
for TAG in cp_216_irb_ad90_reldp mt_216_irb_ad90_reldp_L12; do
  echo "--- $TAG ---"
  grep -E "Best-fit model:|Bootstrap correlation|WARNING: bootstrap|TREE SEARCH COMPLETED|BEST SCORE FOUND" "$PHY/${TAG}.log" | tail -n 8
done

echo ""
echo "=== Updated deliverables ==="
ls -lh "$DELIV/"*.treefile
echo "=== DONE ==="
