#!/bin/bash
set -euo pipefail
export PATH="/cfs/earth/scratch/xpkk/.conda/envs/olive_cp/bin:$PATH"
FROZEN="/cfs/earth/scratch/xpkk/Olive_Organel/results/10_frozen_215"

python3 - << 'PYEOF'
from pathlib import Path
FROZEN = Path("/cfs/earth/scratch/xpkk/Olive_Organel/results/10_frozen_215")
# استخراج مستقیم 14 کلروتایپ 0%-N از فایل PopART NEXUS
lines = (FROZEN / "popart/cp_215_popart.nex").read_text().splitlines()
in_mat = False
with (FROZEN / "trees/cp_14_haplotypes_0pctN.fasta").open("w") as out:
    for l in lines:
        s = l.strip()
        if s == "MATRIX": in_mat = True; continue
        if in_mat and s == ";": break
        if in_mat and s:
            hid, seq = s.split()
            out.write(f">{hid}\n{seq}\n")
PYEOF

iqtree3 -s "$FROZEN/trees/cp_14_haplotypes_0pctN.fasta" \
  -pre "$FROZEN/trees/cp_14_haplotypes_stdboot" \
  -m MFP+ASC -b 1000 -o CP_H14 -nt AUTO -ntmax 4 --redo

grep -E "Best-fit model:" "$FROZEN/trees/cp_14_haplotypes_stdboot.log" | head -n 2
cat "$FROZEN/trees/cp_14_haplotypes_stdboot.treefile"
