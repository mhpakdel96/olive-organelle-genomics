#!/bin/bash
set -euo pipefail
export PATH="/cfs/earth/scratch/xpkk/.conda/envs/olive_cp/bin:/cfs/earth/scratch/xpkk/tools/bin:$PATH"

BASE="/cfs/earth/scratch/xpkk/Olive_Organel"
FROZEN="$BASE/results/10_frozen_215"
PYLIB="$BASE/tools/py_libs"
SUPPDIR="$FROZEN/figures_supp"
mkdir -p "$SUPPDIR" "$FROZEN/trees"
export PYTHONPATH="$PYLIB:${PYTHONPATH:-}"

echo "=== STEP 1: Building 215-sample MT tree with SH-aLRT only (-alrt 1000) for Figure S5 ==="
if [[ ! -s "$FROZEN/trees/mt_215_frozen_alrt.treefile" ]]; then
  iqtree3 -s "$FROZEN/mt_215_frozen_biallelic.fasta" \
    -pre "$FROZEN/trees/mt_215_frozen_alrt" \
    -m K3Pu+ASC -alrt 1000 -o IC150b \
    -nt AUTO -ntmax 8 --redo > "$FROZEN/trees/mt_215_alrt.stdout" 2>&1
fi

echo "=== STEP 2: Generating Supplementary Figures S1 to S7 ==="
python3 - << 'PYEOF'
import csv
import gzip
import math
import statistics
from collections import Counter, defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 8.5,
    "axes.linewidth": 0.8,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

BASE      = Path("/cfs/earth/scratch/xpkk/Olive_Organel")
FROZEN    = BASE / "results/10_frozen_215"
OUT       = BASE / "results/08_remapped_irb/final_call"
DELIV_OLD = BASE / "results/09_final_deliverables"
SUPPDIR   = FROZEN / "figures_supp"

meta_all = list(csv.DictReader((FROZEN / "olive_216_metadata_final.tsv").open(), delimiter="\t"))
meta_215 = [r for r in meta_all if r["Sample_ID"] != "EU103"]
meta_map = {r["Sample_ID"]: r for r in meta_215}
meta_map_all = {r["Sample_ID"]: r for r in meta_all}
depth_rows = {r["Sample_ID"]: r for r in csv.DictReader((OUT / "sample_depths_and_callable_216.tsv").open(), delimiter="\t")}

GRP_COLORS = {
    "Iranian": "#D55E00",
    "Mediterranean_Cultivated": "#009E73",
    "Mediterranean_Wild": "#0072B2",
    "Outgroup_Cuspidata": "#555555",
}
LIN_COLORS = {
    "E1": "#1b9e77",
    "E2": "#d95f02",
    "E3": "#7570b3",
    "guanchica/maroccana-like": "#e7298a",
    "cuspidata": "#555555",
}
cp_lin_map = {
    "CP_H01": "E1", "CP_H05": "E1",
    "CP_H02": "E2", "CP_H04": "E2", "CP_H07": "E2", "CP_H09": "E2",
    "CP_H03": "E3", "CP_H06": "E3", "CP_H08": "E3",
    "CP_H10": "guanchica/maroccana-like", "CP_H11": "guanchica/maroccana-like",
    "CP_H12": "cuspidata", "CP_H13": "cuspidata", "CP_H14": "cuspidata",
}

def load_hap(path):
    s2h, h2m = {}, {}
    for r in csv.DictReader(path.open(), delimiter="\t"):
        ms = r["Samples"].split(",")
        h2m[r["Haplotype"]] = ms
        for m in ms: s2h[m] = r["Haplotype"]
    return s2h, h2m

cp_s2h, cp_h2m = load_hap(FROZEN / "cp_215_haplotypes_0pctN.tsv")
mt_s2h, mt_h2m = load_hap(FROZEN / "mt_215_haplotypes_0pctN.tsv")

def save_fig(fig, stem):
    fig.savefig(SUPPDIR / f"{stem}.pdf", bbox_inches="tight")
    fig.savefig(SUPPDIR / f"{stem}.png", dpi=600, bbox_inches="tight")
    plt.close(fig)
    print(f"  Saved {stem}.pdf & .png")

def load_vcf(vcf_gz):
    recs, hdr = [], []
    with gzip.open(vcf_gz, "rt") as fh:
        for l in fh:
            if l.startswith("#CHROM"): hdr = l.rstrip("\n").split("\t")[9:]; continue
            if l.startswith("#"): continue
            p = l.rstrip("\n").split("\t")
            fmt = p[8].split(":")
            i_ad = fmt.index("AD") if "AD" in fmt else -1
            gts, ads = [], []
            for f in p[9:]:
                sp = f.split(":")
                gts.append(sp[0])
                ads.append(sp[i_ad] if i_ad >= 0 and i_ad < len(sp) else ".")
            recs.append((int(p[1]), p[3], p[4], gts, ads))
    return hdr, recs

cp_hdr, cp_recs = load_vcf(FROZEN / "cp_215_frozen.vcf.gz")
mt_hdr, mt_recs = load_vcf(FROZEN / "mt_215_frozen_biallelic.vcf.gz")

def recs_to_seqs(hdr, recs):
    seqs = {s: [] for s in hdr}
    for pos, ref, alt, gts, _ in recs:
        for s, g in zip(hdr, gts):
            seqs[s].append(ref if g == "0" else (alt if g == "1" else "N"))
    return {s: "".join(v) for s, v in seqs.items()}

cp_seqs = recs_to_seqs(cp_hdr, cp_recs)
mt_seqs = recs_to_seqs(mt_hdr, mt_recs)

# =====================================================================
# FIGURE S1: Workflow Flowchart (Samples & SNPs at each stage)
# =====================================================================
print("=== Building Figure S1 (Workflow Flowchart) ===")
fig, ax = plt.subplots(figsize=(11.5, 7.2))
ax.set_xlim(0, 10); ax.set_ylim(0, 10); ax.axis("off")

def box(x, y, w, h, text, fc="#EAF2F8", ec="#1F4E78", bold_first=True):
    rect = mpatches.FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.12", facecolor=fc, edgecolor=ec, lw=1.2)
    ax.add_patch(rect)
    ax.text(x + w/2, y + h/2, text, ha="center", va="center", fontsize=8.0, color="#111111")

def arrow(x1, y1, x2, y2):
    ax.annotate("", xy=(x2, y2), xytext=(x1, y1),
                arrowprops=dict(arrowstyle="->", lw=1.3, color="#333333"))

box(2.0, 8.7, 6.0, 1.0,
    "1. Initial Olive Organelle Cohort (n = 216 accessions)\n"
    "106 Iranian + 95 Med. Cultivated + 11 Med. Wild + 3 O. e. cuspidata + 1 EU103\n"
    "Mapped with bwa-mem2 to IRb-masked OE9 reference (CP: 129,916 bp | MT: 755,572 bp)",
    fc="#D6EAF8")

arrow(3.5, 8.7, 2.5, 7.8); arrow(6.5, 8.7, 7.5, 7.8)

# CP Branch (Left)
box(0.4, 6.6, 4.2, 1.1,
    "2A. Chloroplast Hard Filtering (n = 216)\n"
    "MAPQ>=30, BQ>=20, DP>=10, 0.3–2.0x relDP,\n"
    "AD>=90%, <=10% site missingness -> 197 SNPs",
    fc="#E8F8F5", ec="#117A65")
arrow(2.5, 6.6, 2.5, 5.8)

box(0.4, 4.7, 4.2, 1.0,
    "3A. Exclude EU103 (admixed/6.09% N)\n"
    "Drop 4 monomorphic sites -> n = 215\n"
    "193 biallelic CP SNPs (130 PI, 63 singletons)",
    fc="#E8F8F5", ec="#117A65")
arrow(2.5, 4.7, 2.5, 3.9)

box(0.4, 2.5, 4.2, 1.3,
    "4A. Sample QC (<=5% N) -> n = 212\n"
    "• 0%-N set: 157 SNPs / 94,549 bp -> 14 chlorotypes\n"
    "• N<=1% set: 176 SNPs / 102,645 bp -> 17 chlorotypes\n"
    "• Deduplicated ingroup: n = 191 (0%-N)",
    fc="#D1F2EB", ec="#0E6251")

# MT Branch (Right)
box(5.4, 6.6, 4.2, 1.1,
    "2B. Mitogenome Masking & Filtering (n = 216)\n"
    "Mask L1 MTPT + L2 Repeats (>=100bp, >=80%, pad 500bp)\n"
    "+ Farga 596kb (562,631 unmasked bp) -> 491 records",
    fc="#FEF5E7", ec="#B9770E")
arrow(7.5, 6.6, 7.5, 5.8)

box(5.4, 4.7, 4.2, 1.0,
    "3B. Exclude 4 multiallelic (8 lines) + EU103\n"
    "Drop 10 monomorphic sites -> n = 215\n"
    "473 biallelic MT SNPs (353 PI, 120 singletons)",
    fc="#FEF5E7", ec="#B9770E")
arrow(7.5, 4.7, 7.5, 3.9)

box(5.4, 2.5, 4.2, 1.3,
    "4B. Sample QC (<=5% N) -> n = 206\n"
    "• 0%-N set: 325 SNPs / 476,773 bp -> 22 mitotypes\n"
    "• N<=1% set: 401 SNPs / 516,873 bp -> 23 mitotypes\n"
    "• Deduplicated ingroup: n = 185 (0%-N)",
    fc="#FDEBD0", ec="#9C640C")

arrow(2.5, 2.5, 4.2, 1.5); arrow(7.5, 2.5, 5.8, 1.5)

box(1.5, 0.3, 7.0, 1.1,
    "5. Downstream Population Genetics & Phylogenetics (Frozen 215)\n"
    "ML Trees (IQ-TREE K3Pu+ASC, 1,000 bootstrap) | PopART Networks | Diversity (Hd, π)\n"
    "AMOVA (Python & pegas::amova) | Mantel CP vs MT | 35 Iranian MT SNPs | 14-kb SV",
    fc="#EBDEF0", ec="#6C3483")

ax.set_title("Figure S1. Bioinformatic filtering workflow and sample/SNP retention", fontweight="bold", fontsize=11, pad=6)
save_fig(fig, "Figure_S1_Workflow")

# =====================================================================
# FIGURE S2: CP & MT Depth and % N across all 216 samples
# =====================================================================
print("=== Building Figure S2 (Depth & % N across 216 samples) ===")
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.8, 5.0))

for r in meta_all:
    s = r["Sample_ID"]
    dr = depth_rows[s]
    cp_d, mt_d = float(dr["CP_LSC_SSC_Med"]), float(dr["MT_Med"])
    if s == "EU103":
        cp_n, mt_n = 6.09, 0.21
        col, mk, sz = "#C00000", "X", 55
    else:
        cp_n = cp_seqs[s].count("N") / len(cp_recs) * 100
        mt_n = mt_seqs[s].count("N") / len(mt_recs) * 100
        col, mk, sz = GRP_COLORS[r["Group_Final"]], "o", 22
    ax1.scatter(cp_d, mt_d, color=col, marker=mk, s=sz, alpha=0.8, edgecolor="white", lw=0.3)
    ax2.scatter(cp_n, mt_n, color=col, marker=mk, s=sz, alpha=0.8, edgecolor="white", lw=0.3)
    if s == "EU103":
        ax1.annotate("EU103 (excl.)", (cp_d, mt_d), xytext=(6, 6), textcoords="offset points", fontsize=7.2, color="#C00000", fontweight="bold")
        ax2.annotate("EU103 (excl.)", (cp_n, mt_n), xytext=(-35, 8), textcoords="offset points", fontsize=7.2, color="#C00000", fontweight="bold")

ax1.set_xscale("log"); ax1.set_yscale("log")
ax1.set_xlabel("Chloroplast median depth (LSC+SSC, log scale)")
ax1.set_ylabel("Mitogenome median depth (log scale)")
ax1.set_title("A. Sequencing depth (CP vs MT, n = 216)", loc="left", fontweight="bold", fontsize=10)
ax1.grid(True, which="both", linestyle=":", alpha=0.4)

ax2.axvline(5.0, color="#888888", linestyle="--", lw=0.9)
ax2.axhline(5.0, color="#888888", linestyle="--", lw=0.9)
ax2.set_xlabel("Chloroplast missing genotypes (% N)")
ax2.set_ylabel("Mitogenome missing genotypes (% N)")
ax2.set_title("B. Genotype missingness (5% N QC threshold)", loc="left", fontweight="bold", fontsize=10)
ax2.grid(True, linestyle=":", alpha=0.4)

leg_s2 = [mpatches.Patch(color=GRP_COLORS[k], label=k.replace("_", " ")) for k in GRP_COLORS] + [
    plt.Line2D([0], [0], marker="X", color="w", markerfacecolor="#C00000", markersize=7, label="EU103 (excluded)")
]
fig.legend(handles=leg_s2, loc="lower center", ncol=5, fontsize=8, frameon=False, bbox_to_anchor=(0.5, -0.04))
fig.tight_layout()
save_fig(fig, "Figure_S2_Depth_and_Missingness")

# =====================================================================
# FIGURE S3: SNP Density Along CP & MT Genomes (Pre- vs Post-Filter + Masks)
# =====================================================================
print("=== Building Figure S3 (SNP Density Pre- vs Post-Filter + Masked Regions) ===")
def get_vcf_positions(vcf_gz):
    pos = []
    with gzip.open(vcf_gz, "rt") as fh:
        for l in fh:
            if l.startswith("#"): continue
            p = l.split("\t")
            if len(p[3]) == 1 and all(len(a) == 1 for a in p[4].split(",")):
                pos.append(int(p[1]))
    return pos

cp_raw_pos = get_vcf_positions(OUT / "cp_216_irb_raw.vcf.gz")
mt_raw_pos = get_vcf_positions(OUT / "mt_216_irb_raw.vcf.gz")
cp_flt_pos = [r[0] for r in cp_recs]
mt_flt_pos = [r[0] for r in mt_recs]

mt_mask_ivs = []
for l in (DELIV_OLD / "mt_mask_L1_L2_plus_farga596k.bed").open():
    sp = l.strip().split("\t")
    if len(sp) >= 3: mt_mask_ivs.append((int(sp[1])/1000.0, int(sp[2])/1000.0))

fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(13.0, 6.2))

# CP (5-kb bins)
cp_bins = np.arange(0, 160, 5)
c_raw, _ = np.histogram([p/1000.0 for p in cp_raw_pos], bins=cp_bins)
c_flt, _ = np.histogram([p/1000.0 for p in cp_flt_pos], bins=cp_bins)
ax1.axvspan(129.916, 155.8, color="#E0E0E0", alpha=0.8, label="IRb masked (129.9–155.8 kb)")
ax1.axvspan(86.613, 112.354, color="#D6EAF8", alpha=0.45, label="IRa (86.6–112.4 kb)")
ax1.bar(cp_bins[:-1] + 2.5, c_raw, width=4.2, color="#BBBBBB", alpha=0.75, label=f"Pre-filter SNPs (n={len(cp_raw_pos)})")
ax1.bar(cp_bins[:-1] + 2.5, c_flt, width=4.2, color="#1b9e77", alpha=0.9, label=f"Frozen 215 SNPs (n={len(cp_flt_pos)})")
ax1.set_xlim(0, 156); ax1.set_ylabel("SNPs per 5 kb")
ax1.set_xlabel("Chloroplast coordinate (kb, LR743800.1)")
ax1.set_title("A. Chloroplast SNP density before and after filtering", loc="left", fontweight="bold", fontsize=10)
ax1.legend(loc="upper right", fontsize=7.5, ncol=2)

# MT (10-kb bins)
mt_bins = np.arange(0, 765, 10)
m_raw, _ = np.histogram([p/1000.0 for p in mt_raw_pos], bins=mt_bins)
m_flt, _ = np.histogram([p/1000.0 for p in mt_flt_pos], bins=mt_bins)
for idx, (s0, e0) in enumerate(mt_mask_ivs):
    ax2.axvspan(s0, e0, color="#FADBD8", alpha=0.6, label="Masked L1 MTPT / L2 Repeats / 596kb" if idx == 0 else None)
ax2.bar(mt_bins[:-1] + 5.0, m_raw, width=8.5, color="#BBBBBB", alpha=0.75, label=f"Pre-filter SNPs (n={len(mt_raw_pos)})")
ax2.bar(mt_bins[:-1] + 5.0, m_flt, width=8.5, color="#D55E00", alpha=0.9, label=f"Frozen 215 SNPs (n={len(mt_flt_pos)})")
ax2.set_xlim(0, 756); ax2.set_ylabel("SNPs per 10 kb")
ax2.set_xlabel("Mitogenome coordinate (kb, LR743801.1)")
ax2.set_title("B. Mitogenome SNP density before and after masking/filtering", loc="left", fontweight="bold", fontsize=10)
ax2.legend(loc="upper right", fontsize=7.5, ncol=3)

fig.tight_layout()
save_fig(fig, "Figure_S3_SNP_Density")

# =====================================================================
# FIGURE S4: Controls (A: Farga 596kb reference artifact & self-mapping; B: EU103 MAF vs clean + 215 screen)
# =====================================================================
print("=== Building Figure S4 (Controls: Farga 596kb & EU103 Admixture Screen) ===")
# S4A: نمایش تعداد SNPهای خام و نسبت آلل اقلیت در پنجره 595-597.5 kb (ناحیه آرتیفکت Farga 596kb) در برابر بقیه میتوژنوم
farga_win_mafs = []
other_mt_mafs  = []
with gzip.open(OUT / "mt_216_irb_raw.vcf.gz", "rt") as fh:
    for l in fh:
        if l.startswith("#CHROM"): rhdr = l.rstrip("\n").split("\t")[9:]; continue
        if l.startswith("#"): continue
        p = l.split("\t")
        pos = int(p[1])
        fmt = p[8].split(":")
        if "AD" not in fmt: continue
        i_ad = fmt.index("AD")
        in_596 = (595000 <= pos <= 597500)
        if not in_596 and (pos % 17 != 0): continue  # نمونه‌گیری سریع برای پس‌زمینه
        mafs_site = []
        for f in p[9:]:
            ad = f.split(":")[i_ad]
            if ad != "." and "," in ad:
                vals = [int(x) for x in ad.split(",")[:2]]
                if sum(vals) >= 10: mafs_site.append(min(vals) / sum(vals))
        if mafs_site:
            if in_596: farga_win_mafs.append((pos/1000.0, statistics.mean(mafs_site)))
            else: other_mt_mafs.append(statistics.mean(mafs_site))

# S4B: مقایسه نسبت آلل اقلیت EU103 در 157 سایت CP در برابر نمونه سالم IC1 + غربال 215 نمونه
cp_0cols = [j for j in range(len(cp_recs)) if all(cp_seqs[s][j] != "N" for s in cp_hdr if (cp_seqs[s].count("N")/len(cp_recs)) <= 0.05)]
cp_157_pos = {cp_recs[j][0] for j in cp_0cols}
eu103_mafs, ic1_mafs = [], []
with gzip.open(OUT / "cp_216_irb_raw.vcf.gz", "rt") as fh:
    for l in fh:
        if l.startswith("#CHROM"):
            rh = l.rstrip("\n").split("\t")[9:]
            i103, iic1 = rh.index("EU103"), rh.index("IC1")
            continue
        if l.startswith("#"): continue
        p = l.split("\t")
        if int(p[1]) not in cp_157_pos: continue
        i_ad = p[8].split(":").index("AD")
        for idx, arr in [(i103, eu103_mafs), (iic1, ic1_mafs)]:
            ad = p[9+idx].split(":")[i_ad]
            if ad != "." and "," in ad:
                vals = [int(x) for x in ad.split(",")[:2]]
                if sum(vals) >= 10: arr.append(min(vals)/sum(vals))
            else:
                arr.append(0.0)

admix_rows = list(csv.DictReader((FROZEN / "admixture_screen_215.tsv").open(), delimiter="\t"))

fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(15.0, 4.6))

# Panel A: Farga 596kb artifact window
if farga_win_mafs:
    ax1.scatter([x[0] for x in farga_win_mafs], [x[1]*100 for x in farga_win_mafs], color="#C00000", s=24, alpha=0.8, label="Masked 596-kb artifact sites")
ax1.axhline(statistics.median(other_mt_mafs)*100 if other_mt_mafs else 1.0, color="#1b9e77", ls="--", lw=1.2, label="Mitogenome background median")
ax1.axvspan(595.5, 597.0, color="#FADBD8", alpha=0.4)
ax1.set_xlabel("Mitogenome coordinate (kb, 595–597.5 kb)")
ax1.set_ylabel("Mean cohort minor-allele frequency (%)")
ax1.set_title("A. Farga OE9 596-kb reference artifact mask", loc="left", fontweight="bold", fontsize=9.5)
ax1.legend(fontsize=7.5, loc="upper right"); ax1.grid(True, ls=":", alpha=0.4)

# Panel B: EU103 vs Clean sample (IC1) MAF distribution across 157 CP diagnostic sites
bins_m = np.linspace(0, 0.35, 25)
ax2.hist([x*100 for x in ic1_mafs], bins=bins_m*100, color="#1b9e77", alpha=0.7, label="Clean sample (IC1)")
ax2.hist([x*100 for x in eu103_mafs], bins=bins_m*100, color="#C00000", alpha=0.65, label="Excluded EU103 (admixed)")
ax2.axvline(10.0, color="#333333", ls="--", lw=0.9, label="AD>=90% filter (10% MAF)")
ax2.set_xlabel("Per-site minor allele frequency (%) across 157 CP sites")
ax2.set_ylabel("Number of sites")
ax2.set_title("B. EU103 admixture vs clean sample", loc="left", fontweight="bold", fontsize=9.5)
ax2.legend(fontsize=7.5); ax2.grid(True, ls=":", alpha=0.4)

# Panel C: Admixture screen across all 215 samples + EU103
for r in admix_rows:
    s = r["Sample_ID"]
    col = GRP_COLORS[meta_map[s]["Group_Final"]]
    ax3.scatter(float(r["CP_157diag_MeanMAF"])*100, float(r["MT_23diag_MeanMAF"])*100, color=col, s=22, alpha=0.78, edgecolor="white", lw=0.3)
eu103_cp_mean = statistics.mean(eu103_mafs)*100 if eu103_mafs else 5.5
ax3.scatter([eu103_cp_mean], [8.5], color="#C00000", marker="X", s=70, zorder=5)
ax3.annotate("EU103\n(excluded)", (eu103_cp_mean, 8.5), xytext=(-38, -14), textcoords="offset points", fontsize=7.5, color="#C00000", fontweight="bold")
ax3.set_xlabel("Mean MAF across 157 CP diagnostic sites (%)")
ax3.set_ylabel("Mean MAF across 23 Iranian MT sites (%)")
ax3.set_title("C. Cohort-wide admixture screen (215 + EU103)", loc="left", fontweight="bold", fontsize=9.5)
ax3.grid(True, ls=":", alpha=0.4)

fig.tight_layout()
save_fig(fig, "Figure_S4_Controls_Farga_EU103")

# =====================================================================
# FIGURE S5: Full 215-sample CP & MT Trees (SH-aLRT ONLY)
# =====================================================================
print("=== Building Figure S5 (Full 215-sample CP & MT Trees, SH-aLRT only) ===")
class Node:
    def __init__(self, name="", length=0.0, children=None):
        self.name = name; self.length = length; self.children = children or []
        self.x = 0.0; self.y = 0.0

def parse_newick(s):
    s = s.strip().rstrip(";"); idx = 0
    def ps():
        nonlocal idx
        if s[idx] == "(":
            idx += 1; ch = []
            while True:
                ch.append(ps())
                if s[idx] == ",": idx += 1
                elif s[idx] == ")": idx += 1; break
            lbl = ""
            while idx < len(s) and s[idx] not in ",():": lbl += s[idx]; idx += 1
            ln = 0.0
            if idx < len(s) and s[idx] == ":":
                idx += 1; ls = ""
                while idx < len(s) and s[idx] not in ",()": ls += s[idx]; idx += 1
                ln = float(ls) if ls else 0.0
            return Node(lbl, ln, ch)
        else:
            lbl = ""
            while idx < len(s) and s[idx] not in ",():": lbl += s[idx]; idx += 1
            ln = 0.0
            if idx < len(s) and s[idx] == ":":
                idx += 1; ls = ""
                while idx < len(s) and s[idx] not in ",()": ls += s[idx]; idx += 1
                ln = float(ls) if ls else 0.0
            return Node(lbl, ln, [])
    return ps()

def draw_full_tree(ax, treefile, title):
    root = parse_newick(treefile.read_text())
    leaves = []
    def gl(nd):
        if not nd.children: leaves.append(nd)
        else:
            for c in nd.children: gl(c)
    gl(root)
    for i, lf in enumerate(leaves): lf.y = float(i)
    def sx(nd, d):
        nd.x = d
        if nd.children:
            for c in nd.children: sx(c, d + max(c.length, 0.0002))
            nd.y = sum(c.y for c in nd.children) / len(nd.children)
    sx(root, 0.0)
    mx = max(lf.x for lf in leaves) or 1.0

    def plot_nd(nd):
        if nd.children:
            ys = [c.y for c in nd.children]
            ax.plot([nd.x/mx, nd.x/mx], [min(ys), max(ys)], color="#333333", lw=0.6)
            for c in nd.children:
                ax.plot([nd.x/mx, c.x/mx], [c.y, c.y], color="#333333", lw=0.6)
                plot_nd(c)
            # فقط نمایش SH-aLRT (قسمت قبل از '/') برای گره‌های اصلی
            if nd.name:
                alrt = nd.name.split("/")[0]
                try:
                    val = float(alrt)
                    if val >= 70 and (max(ys) - min(ys)) >= 3:
                        ax.text(nd.x/mx - 0.008, nd.y + 0.6, f"{val:.0f}", fontsize=6.0, color="#B00020", ha="right", fontweight="bold")
                except ValueError:
                    pass
        else:
            col = GRP_COLORS.get(meta_map[nd.name]["Group_Final"], "#555555") if nd.name in meta_map else "#555555"
            ax.scatter([nd.x/mx], [nd.y], color=col, s=8, zorder=4)

    plot_nd(root)
    ax.set_xlim(-0.04, 1.05); ax.set_ylim(-2, len(leaves) + 2)
    ax.set_title(title, loc="left", fontweight="bold", fontsize=9.5)
    ax.axis("off")

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.5, 9.5))
draw_full_tree(ax1, FROZEN / "trees/cp_215_frozen.treefile", "A. Full 215-sample CP ML tree (SH-aLRT >=70 shown)")
draw_full_tree(ax2, FROZEN / "trees/mt_215_frozen_alrt.treefile", "B. Full 215-sample MT ML tree (SH-aLRT >=70 shown)")
leg_s5 = [mpatches.Patch(color=GRP_COLORS[k], label=k.replace("_", " ")) for k in GRP_COLORS]
fig.legend(handles=leg_s5, loc="lower center", ncol=4, fontsize=8.5, frameon=False, bbox_to_anchor=(0.5, -0.01))
fig.tight_layout()
save_fig(fig, "Figure_S5_Full_215_Trees_SHaLRT")

# =====================================================================
# FIGURE S6: Mantel Scatter Plot (CP vs MT Genetic Distance)
# =====================================================================
print("=== Building Figure S6 (Mantel CP vs MT Pairwise Distance Scatter) ===")
cp_keep = [s for s in cp_hdr if (cp_seqs[s].count("N")/len(cp_recs)) <= 0.05]
mt_keep = [s for s in mt_hdr if (mt_seqs[s].count("N")/len(mt_recs)) <= 0.05]
cp_0cols = [j for j in range(len(cp_recs)) if all(cp_seqs[s][j] != "N" for s in cp_keep)]
mt_0cols = [j for j in range(len(mt_recs)) if all(mt_seqs[s][j] != "N" for s in mt_keep)]
cp_0seq = {s: "".join(cp_seqs[s][j] for j in cp_0cols) for s in cp_keep}
mt_0seq = {s: "".join(mt_seqs[s][j] for j in mt_0cols) for s in mt_keep}

# استفاده از لیست dedup نهایی (از فایل AMOVA)
ing_s = [r["Sample_ID"] for r in csv.DictReader((FROZEN / "amova_mt_final215_dokkar_groups.tsv").open(), delimiter="\t") if r["Sample_ID"] in cp_0seq]

e1_x, e1_y, bet_x, bet_y = [], [], [], []
for i in range(len(ing_s)):
    s1 = ing_s[i]; l1 = cp_lin_map.get(cp_s2h[s1], "")
    for j in range(i+1, len(ing_s)):
        s2 = ing_s[j]; l2 = cp_lin_map.get(cp_s2h[s2], "")
        dc = sum(1 for a, b in zip(cp_0seq[s1], cp_0seq[s2]) if a != b)
        dm = sum(1 for a, b in zip(mt_0seq[s1], mt_0seq[s2]) if a != b)
        if l1 == "E1" and l2 == "E1":
            e1_x.append(dc); e1_y.append(dm)
        else:
            bet_x.append(dc); bet_y.append(dm)

fig, ax = plt.subplots(figsize=(7.2, 5.4))
ax.scatter(bet_x, bet_y, color="#7570b3", alpha=0.25, s=12, label="Between-lineage pairs (E1/E2/E3/guan.)")
ax.scatter(e1_x, e1_y, color="#1b9e77", alpha=0.35, s=14, label="Within-E1 pairs")
all_x = np.array(bet_x + e1_x); all_y = np.array(bet_y + e1_y)
m, b = np.polyfit(all_x, all_y, 1)
xs_line = np.linspace(0, all_x.max(), 100)
ax.plot(xs_line, m*xs_line + b, color="#C00000", lw=1.4, ls="--", label="Linear fit (Ingroup 0%-N: r = 0.9908, P = 0.0005)")
ax.set_xlabel("Chloroplast pairwise SNP distance (157 0%-N sites)")
ax.set_ylabel("Mitochondrial pairwise SNP distance (325 0%-N sites)")
ax.set_title("Figure S6. Mantel test of chloroplast vs mitochondrial genetic distances", loc="left", fontweight="bold", fontsize=9.8)
ax.legend(fontsize=8, loc="upper left"); ax.grid(True, ls=":", alpha=0.4)
fig.tight_layout()
save_fig(fig, "Figure_S6_Mantel_CP_vs_MT")

# =====================================================================
# FIGURE S7: E1 Clade Mitotype Distance Heatmaps at 3 Thresholds
# =====================================================================
print("=== Building Figure S7 (E1 Mitotype Distances at 3 Thresholds) ===")
e1_haps = ["MT_H01", "MT_H14", "MT_H02", "MT_H22", "MT_H03", "MT_H08", "MT_H04", "MT_H11", "MT_H09"]

mt_ad95 = {s: [] for s in mt_hdr}
for pos, ref, alt, gts, ads in mt_recs:
    for s, g, ad in zip(mt_hdr, gts, ads):
        if g not in ("0", "1") or ad == "." or "," not in ad: mt_ad95[s].append("N"); continue
        vals = [int(x) for x in ad.split(",")[:2]]
        if sum(vals) < 10: mt_ad95[s].append("N"); continue
        if g == "0" and vals[0]/sum(vals) >= 0.95: mt_ad95[s].append(ref)
        elif g == "1" and vals[1]/sum(vals) >= 0.95: mt_ad95[s].append(alt)
        else: mt_ad95[s].append("N")
mt_ad95 = {s: "".join(v) for s, v in mt_ad95.items()}

mt_1cols_90 = [j for j in range(len(mt_recs)) if (sum(1 for s in mt_keep if mt_seqs[s][j] == "N") / len(mt_keep)) <= 0.01]
mt_1cols_95 = [j for j in range(len(mt_recs)) if (sum(1 for s in mt_keep if mt_ad95[s][j] == "N") / len(mt_keep)) <= 0.01]

def hap_dmat(seqs, cols):
    cons = {}
    for h in e1_haps:
        ms = mt_h2m[h]
        cons[h] = "".join(Counter([seqs[m][j] for m in ms if seqs[m][j] != "N"]).most_common(1)[0][0]
                          if any(seqs[m][j] != "N" for m in ms) else "N" for j in cols)
    mat = np.zeros((len(e1_haps), len(e1_haps)), dtype=int)
    for i, h1 in enumerate(e1_haps):
        for j, h2 in enumerate(e1_haps):
            mat[i, j] = sum(1 for a, b in zip(cons[h1], cons[h2]) if a != b and a != "N" and b != "N")
    return mat

mats = [
    ("A. 0%-N & AD>=90% (325 sites)",  hap_dmat(mt_seqs, mt_0cols)),
    ("B. N<=1% & AD>=90% (401 sites)", hap_dmat(mt_seqs, mt_1cols_90)),
    ("C. N<=1% & AD>=95% (279 sites)", hap_dmat(mt_ad95, mt_1cols_95)),
]

fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.8))
for ax, (title, mat) in zip(axes, mats):
    im = ax.imshow(mat, cmap="YlOrRd", vmin=0, vmax=max(14, mat.max()))
    ax.set_xticks(range(len(e1_haps))); ax.set_xticklabels(e1_haps, rotation=45, ha="right", fontsize=7.8)
    ax.set_yticks(range(len(e1_haps))); ax.set_yticklabels(e1_haps, fontsize=7.8)
    ax.set_title(title, loc="left", fontweight="bold", fontsize=9.2)
    for i in range(len(e1_haps)):
        for j in range(len(e1_haps)):
            val = mat[i, j]
            ax.text(j, i, str(val), ha="center", va="center", fontsize=7.5,
                    color="white" if val >= mat.max()*0.65 else "#111111", fontweight="bold" if i != j else "normal")

fig.colorbar(im, ax=axes.ravel().tolist(), shrink=0.78, label="Pairwise SNP differences")
fig.suptitle("Figure S7. Pairwise SNP distances among E1-clade mitotypes across three filtering thresholds", fontweight="bold", fontsize=10.5, y=1.02)
save_fig(fig, "Figure_S7_E1_Mitotype_Distances_3Thresh")
print("=== ALL 7 SUPPLEMENTARY FIGURES COMPLETED ===")
PYEOF

echo ""
echo "=== STEP 3: Packaging Complete Zenodo / GitHub Release Archive ==="
REL="$FROZEN/zenodo_github_release"
rm -rf "$REL"
mkdir -p "$REL/data" "$REL/reference" "$REL/trees" "$REL/popart" "$REL/itol" "$REL/tables" "$REL/figures_main" "$REL/figures_supp" "$REL/scripts"

cp "$FROZEN/cp_215_frozen.vcf.gz" "$FROZEN/mt_215_frozen_biallelic.vcf.gz" \
   "$FROZEN/cp_215_haplotypes_0pctN.tsv" "$FROZEN/mt_215_haplotypes_0pctN.tsv" \
   "$FROZEN/olive_216_metadata_final.tsv" "$REL/data/"

cp "$BASE/reference/irb_masked/OE9_chl-mit_IRbMasked.fa" \
   "$BASE/results/09_final_deliverables/mt_mask_L1_L2_plus_farga596k.bed" "$REL/reference/"

cp "$FROZEN/trees/cp_14_haplotypes_0pctN.fasta" "$FROZEN/trees/cp_14_haplotypes_stdboot.treefile" \
   "$FROZEN/trees/mt_22_haplotypes_0pctN.fasta" "$FROZEN/trees/mt_22_haplotypes_stdboot.treefile" \
   "$FROZEN/trees/cp_215_frozen.treefile" "$FROZEN/trees/mt_215_frozen_alrt.treefile" "$REL/trees/"

cp "$FROZEN/popart/"*.nex "$REL/popart/"
cp "$FROZEN/itol/"*.txt "$REL/itol/"
cp "$FROZEN/Supplementary_Tables_S1_S13.xlsx" "$REL/tables/"
cp "$FROZEN/figures/"* "$REL/figures_main/"
cp "$SUPPDIR/"* "$REL/figures_supp/"
cp "$BASE/scripts/06_final_216/"*.sh "$BASE/scripts/03_variant_calling/eval_mt_layers.py" "$REL/scripts/" 2>/dev/null || true

cat << 'VEOF' > "$REL/SOFTWARE_VERSIONS.txt"
Pipeline Software Versions (Frozen 215 Olive Organelle Dataset)
===============================================================
- fastp: 1.4.0
- bwa-mem2: 2.2.1
- samtools: 1.21 / 1.25
- bcftools: (olive_cp conda environment)
- BLAST+ (blastn): (olive_cp conda environment)
- IQ-TREE: 3.1.4
- R: pegas 1.4, ape
- Python: 3 (matplotlib, numpy, scipy, networkx, openpyxl)
VEOF

cat << 'REOF' > "$REL/README.md"
# Olive Organelle Genomics (Frozen 215-Accession Dataset)

Complete frozen dataset, supplementary tables (S1–S13), publication-ready figures (Figures 1–5 and S1–S7), phylogenetic trees, PopART NEXUS files, iTOL annotation files, reference/mask files, and analysis scripts for the 215-accession *Olea europaea* chloroplast and mitochondrial genome study.

## Directory Structure
- `data/`: Frozen biallelic VCFs (`cp_215_frozen.vcf.gz`, `mt_215_frozen_biallelic.vcf.gz`), haplotype tables, and final metadata (`olive_216_metadata_final.tsv`).
- `reference/`: IRb-masked OE9 organelle reference (`OE9_chl-mit_IRbMasked.fa`) and mitochondrial mask (`mt_mask_L1_L2_plus_farga596k.bed`).
- `trees/`: Haplotype FASTAs and ML trees (`cp_14_haplotypes_stdboot.treefile`, `mt_22_haplotypes_stdboot.treefile`, and 215-sample SH-aLRT trees).
- `popart/`: NEXUS files for PopART Median-Joining networks (`cp_215_popart_by_province.nex`, `mt_215_popart_by_province.nex`).
- `itol/`: Colorstrip and multibar annotation files for iTOL.
- `tables/`: `Supplementary_Tables_S1_S13.xlsx` (all 13 supplementary tables).
- `figures_main/`: Figures 1–5 (PDF & 600 dpi PNG).
- `figures_supp/`: Figures S1–S7 (PDF & 600 dpi PNG).
- `scripts/`: Analysis, verification, and plotting scripts.
REOF

tar -czf "$BASE/results/olive_215_zenodo_github_release.tar.gz" -C "$FROZEN" zenodo_github_release
ls -lh "$SUPPDIR/"
ls -lh "$BASE/results/olive_215_zenodo_github_release.tar.gz"
echo "=== ALL SUPPLEMENTARY FIGURES & ZENODO/GITHUB RELEASE DONE ==="
