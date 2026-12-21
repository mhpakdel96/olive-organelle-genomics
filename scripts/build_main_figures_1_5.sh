#!/bin/bash
set -euo pipefail
export PATH="/cfs/earth/scratch/xpkk/.conda/envs/olive_cp/bin:$PATH"

BASE="/cfs/earth/scratch/xpkk/Olive_Organel"
FROZEN="$BASE/results/10_frozen_215"
PYLIB="$BASE/tools/py_libs"
FIGDIR="$FROZEN/figures"
mkdir -p "$PYLIB" "$FIGDIR" "$FROZEN/geo"
export PYTHONPATH="$PYLIB:${PYTHONPATH:-}"

# نصب کتابخانه‌های رسم در صورت نیاز
for PKG in matplotlib numpy scipy networkx; do
  if ! python3 -c "import $PKG" 2>/dev/null; then
    echo "Installing $PKG into $PYLIB..."
    pip install --quiet --target "$PYLIB" "$PKG"
  fi
done

# دانلود مرزهای جغرافیایی سبک (Natural Earth GeoJSON) برای نقشه شکل 1
GEO_WORLD="$FROZEN/geo/countries.geojson"
if [[ ! -s "$GEO_WORLD" ]]; then
  curl -sSL --retry 3 "https://raw.githubusercontent.com/datasets/geo-countries/master/data/countries.geojson" -o "$GEO_WORLD" || true
fi

python3 - << 'PYEOF'
import csv
import gzip
import json
import math
import re
import statistics
import subprocess
from collections import Counter, defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.collections import PatchCollection
from matplotlib.patches import Polygon, Wedge, Circle, FancyArrowPatch
import numpy as np
import networkx as nx

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 8.5,
    "axes.linewidth": 0.8,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

BASE   = Path("/cfs/earth/scratch/xpkk/Olive_Organel")
FROZEN = BASE / "results/10_frozen_215"
FIGDIR = FROZEN / "figures"
BAMS   = BASE / "results/08_remapped_irb/bams"
FAI    = BASE / "reference/irb_masked/OE9_chl-mit_IRbMasked.fa.fai"

# =====================================================================
# بارگذاری داده‌های فریز نهایی (پس از اصلاح Dokkar/EU63/Provinces)
# =====================================================================
meta_all = list(csv.DictReader((FROZEN / "olive_216_metadata_final.tsv").open(), delimiter="\t"))
meta_215 = [r for r in meta_all if r["Sample_ID"] != "EU103"]
meta_map = {r["Sample_ID"]: r for r in meta_215}

def load_hap(path):
    s2h, h2m = {}, {}
    for r in csv.DictReader(path.open(), delimiter="\t"):
        ms = r["Samples"].split(",")
        h2m[r["Haplotype"]] = ms
        for m in ms: s2h[m] = r["Haplotype"]
    return s2h, h2m

cp_s2h, cp_h2m = load_hap(FROZEN / "cp_215_haplotypes_0pctN.tsv")
mt_s2h, mt_h2m = load_hap(FROZEN / "mt_215_haplotypes_0pctN.tsv")

cp_lin_map = {
    "CP_H01": "E1", "CP_H05": "E1",
    "CP_H02": "E2", "CP_H04": "E2", "CP_H07": "E2", "CP_H09": "E2",
    "CP_H03": "E3", "CP_H06": "E3", "CP_H08": "E3",
    "CP_H10": "guanchica/maroccana-like", "CP_H11": "guanchica/maroccana-like",
    "CP_H12": "cuspidata", "CP_H13": "cuspidata", "CP_H14": "cuspidata",
}
LIN_COLORS = {
    "E1": "#1b9e77",
    "E2": "#d95f02",
    "E3": "#7570b3",
    "guanchica/maroccana-like": "#e7298a",
    "cuspidata": "#555555",
}
GRP_COLORS = {
    "Iranian": "#D55E00",
    "Mediterranean_Cultivated": "#009E73",
    "Mediterranean_Wild": "#0072B2",
    "Outgroup_Cuspidata": "#555555",
}
MITO_IR_COLORS = {
    "MT_H01": "#4E79A7",
    "MT_H02": "#E15759",
    "MT_H03": "#F28E2B",
    "MT_H22": "#76B7B2",
}
# پالت رنگی منظم بر اساس استان (مرتب از شمال به غرب و جنوب)
PROV_ORDER = [
    "Golestan", "Tarom", "Ilam", "Kermanshah", "Lorestan", "Khuzestan",
    "Kohgiluyeh", "Fars", "Bushehr", "Yazd", "Khoor va Biabanak", "South Khorasan",
    "Not recorded", "Iran_Collection_Control"
]
PROV_COLORS = {
    "Golestan": "#1f77b4", "Tarom": "#aec7e8", "Ilam": "#d62728", "Kermanshah": "#ff9896",
    "Lorestan": "#9467bd", "Khuzestan": "#c5b0d5", "Kohgiluyeh": "#ff7f0e", "Fars": "#ffbb78",
    "Bushehr": "#8c564b", "Yazd": "#e377c2", "Khoor va Biabanak": "#bcbd22", "South Khorasan": "#17becf",
    "Not recorded": "#999999", "Iran_Collection_Control": "#cccccc",
}

def save_fig(fig, stem):
    fig.savefig(FIGDIR / f"{stem}.pdf", bbox_inches="tight")
    fig.savefig(FIGDIR / f"{stem}.png", dpi=600, bbox_inches="tight")
    plt.close(fig)
    print(f"  Saved {stem}.pdf & .png")

# =====================================================================
# FIGURE 1: Map (A: Mediterranean + Iran; B: Iran provinces pie charts)
# =====================================================================
print("=== Building Figure 1 (Maps: Med+Iran & Iran Province Mitotype Pies) ===")
geo_path = FROZEN / "geo/countries.geojson"
world_polys = []
if geo_path.exists() and geo_path.stat().st_size > 10000:
    gj = json.loads(geo_path.read_text())
    for feat in gj.get("features", []):
        geom = feat.get("geometry", {})
        gtype = geom.get("type")
        coords = geom.get("coordinates", [])
        if gtype == "Polygon":
            world_polys.append(coords[0])
        elif gtype == "MultiPolygon":
            for poly in coords:
                world_polys.append(poly[0])

def draw_basemap(ax, xlim, ylim):
    ax.set_facecolor("#EAF2F8")
    patches = []
    for ring in world_polys:
        xs = [p[0] for p in ring]; ys = [p[1] for p in ring]
        if max(xs) < xlim[0]-2 or min(xs) > xlim[1]+2 or max(ys) < ylim[0]-2 or min(ys) > ylim[1]+2:
            continue
        patches.append(Polygon(ring, closed=True))
    if patches:
        pc = PatchCollection(patches, facecolor="#F5F5F0", edgecolor="#888888", linewidth=0.5, zorder=1)
        ax.add_collection(pc)
    ax.set_xlim(xlim); ax.set_ylim(ylim)
    ax.set_xlabel("Longitude (°E)"); ax.set_ylabel("Latitude (°N)")
    ax.grid(True, linestyle=":", linewidth=0.4, color="#BBBBBB", zorder=0)

def draw_pie(ax, x, y, counts, colors_map, radius):
    tot = sum(counts.values())
    if tot == 0: return
    ang = 90.0
    for k, v in counts.items():
        if v <= 0: continue
        delta = 360.0 * (v / tot)
        w = Wedge((x, y), radius, ang, ang + delta, facecolor=colors_map.get(k, "#999999"),
                  edgecolor="white", linewidth=0.6, zorder=5)
        ax.add_patch(w)
        ang += delta
    circ = Circle((x, y), radius, facecolor="none", edgecolor="#222222", linewidth=0.6, zorder=6)
    ax.add_patch(circ)

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.5, 5.2), gridspec_kw={"width_ratios": [1.35, 1.0]})

# Panel A: Mediterranean & Iran
draw_basemap(ax1, (-11, 63), (24, 46))
ax1.set_title("A. Geographic origin of 215 olive accessions", loc="left", fontweight="bold", fontsize=10)
# مختصات کشوری تمیز برای نمونه‌های مدیترانه و ایران
country_xy = {
    "Spain": (-3.7, 40.0), "Portugal": (-8.2, 39.6), "France": (2.5, 43.8), "Italy": (12.5, 42.5),
    "Greece": (22.5, 38.5), "Albania": (20.1, 41.1), "Croatia": (15.8, 44.2), "Turkey": (32.0, 39.0),
    "Syria": (38.0, 35.0), "Lebanon": (35.8, 33.9), "Israel": (35.1, 31.8), "Palestine": (35.2, 31.9),
    "Egypt": (30.8, 27.5), "Tunisia": (9.5, 34.5), "Algeria": (3.0, 36.2), "Morocco": (-6.0, 32.0),
    "Cyprus": (33.3, 35.1), "Iran": (53.0, 33.5),
}
loc_grp = defaultdict(Counter)
for r in meta_215:
    c = r["Country"]
    if c in country_xy:
        loc_grp[c][r["Group_Final"]] += 1
for c, cnts in loc_grp.items():
    x, y = country_xy[c]
    tot = sum(cnts.values())
    rad = 0.65 + 0.28 * math.sqrt(tot)
    draw_pie(ax1, x, y, cnts, GRP_COLORS, rad)
    dy = -rad - 0.9 if c not in ("Albania", "Syria") else rad + 0.7
    ax1.text(x, y + dy, f"{c}\n(n={tot})", ha="center", va="center", fontsize=6.5, fontweight="bold", zorder=7)

leg_a = [mpatches.Patch(color=GRP_COLORS[k], label=k.replace("_", " ")) for k in GRP_COLORS]
ax1.legend(handles=leg_a, loc="lower left", fontsize=7.5, framealpha=0.92, title="Group")

# Panel B: Iran Province Mitotype Pie Charts (n=100 Iranian samples with MT hap & recorded province)
draw_basemap(ax2, (44.0, 62.5), (25.0, 40.0))
ax2.set_title("B. Mitotype distribution across Iranian provinces", loc="left", fontweight="bold", fontsize=10)

prov_xy = {
    "Golestan": (55.14, 37.29), "Tarom": (48.95, 36.85), "Ilam": (46.42, 33.64),
    "Kermanshah": (47.06, 34.31), "Lorestan": (48.35, 33.49), "Khuzestan": (48.67, 31.32),
    "Kohgiluyeh": (50.85, 30.67), "Fars": (52.53, 29.59), "Bushehr": (50.84, 28.92),
    "Yazd": (54.36, 31.90), "Khoor va Biabanak": (55.08, 33.77), "South Khorasan": (59.22, 32.87),
}
prov_mito = defaultdict(Counter)
for r in meta_215:
    if r["Group_Final"] == "Iranian" and r["Province_Final"] in prov_xy:
        s = r["Sample_ID"]
        if s in mt_s2h:
            prov_mito[r["Province_Final"]][mt_s2h[s]] += 1

label_offsets = {
    "Golestan": (0.0, 1.35), "Tarom": (0.0, 1.3), "Ilam": (-1.4, -0.8),
    "Kermanshah": (-1.3, 0.9), "Lorestan": (1.2, 0.7), "Khuzestan": (-1.3, -0.9),
    "Kohgiluyeh": (1.1, 0.8), "Fars": (0.8, -1.0), "Bushehr": (-1.3, -0.6),
    "Yazd": (1.0, -0.6), "Khoor va Biabanak": (1.6, 0.4), "South Khorasan": (-0.4, 0.9),
}
for prov, cnts in prov_mito.items():
    x, y = prov_xy[prov]
    tot = sum(cnts.values())
    rad = 0.35 + 0.14 * math.sqrt(tot)
    draw_pie(ax2, x, y, cnts, MITO_IR_COLORS, rad)
    ox, oy = label_offsets.get(prov, (0, rad + 0.5))
    ax2.text(x + ox, y + oy, f"{prov} (n={tot})", ha="center", va="center", fontsize=6.8, fontweight="bold",
             bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.75), zorder=7)

leg_b = [mpatches.Patch(color=MITO_IR_COLORS[k], label=k) for k in ["MT_H01", "MT_H02", "MT_H03", "MT_H22"]]
ax2.legend(handles=leg_b, loc="lower right", fontsize=7.5, framealpha=0.92, title="Mitotype (0%-N)")
fig.tight_layout()
save_fig(fig, "Figure_1_Maps")

# =====================================================================
# FIGURE 2: Haplotype Networks (A: 14 CP, B: 22 MT)
# =====================================================================
print("=== Building Figure 2 (Haplotype Networks: 14 CP & 22 MT) ===")
def parse_nex_seqs(nex_path):
    seqs = {}
    in_mat = False
    for l in nex_path.read_text().splitlines():
        s = l.strip()
        if s == "MATRIX": in_mat = True; continue
        if in_mat and s == ";": break
        if in_mat and s:
            hid, sq = s.split()
            seqs[hid] = sq
    return seqs

def draw_hap_network(ax, seqs, h2m, title):
    G = nx.Graph()
    hids = list(seqs.keys())
    for h in hids: G.add_node(h)
    for i in range(len(hids)):
        for j in range(i+1, len(hids)):
            d = sum(1 for a, b in zip(seqs[hids[i]], seqs[hids[j]]) if a != b)
            G.add_edge(hids[i], hids[j], weight=d)
    T = nx.minimum_spanning_tree(G, weight="weight")
    pos = nx.kamada_kawai_layout(T, weight="weight")
    # نرمال‌سازی مختصات به [-1, 1]
    xs = [p[0] for p in pos.values()]; ys = [p[1] for p in pos.values()]
    xr = max(xs) - min(xs) or 1.0; yr = max(ys) - min(ys) or 1.0
    pos = {k: ((v[0]-min(xs))/xr*2-1, (v[1]-min(ys))/yr*2-1) for k, v in pos.items()}

    for u, v, d in T.edges(data=True):
        x1, y1 = pos[u]; x2, y2 = pos[v]
        ax.plot([x1, x2], [y1, y2], color="#444444", linewidth=1.1, zorder=1)
        mx, my = (x1+x2)/2, (y1+y2)/2
        ax.text(mx, my, str(d["weight"]), fontsize=6.5, color="#222222", ha="center", va="center",
                bbox=dict(boxstyle="circle,pad=0.12", fc="white", ec="#AAAAAA", lw=0.4), zorder=3)

    for h in hids:
        x, y = pos[h]
        mems = h2m[h]
        cnts = Counter(meta_map[m]["Group_Final"] for m in mems)
        rad = 0.045 + 0.015 * math.sqrt(len(mems))
        draw_pie(ax, x, y, cnts, GRP_COLORS, rad)
        ax.text(x, y - rad - 0.055, f"{h}\n(n={len(mems)})", ha="center", va="top", fontsize=6.5, fontweight="bold", zorder=8)

    ax.set_title(title, loc="left", fontweight="bold", fontsize=10)
    ax.set_aspect("equal")
    ax.set_xlim(-1.3, 1.3); ax.set_ylim(-1.35, 1.25)
    ax.axis("off")

cp_nex_seqs = parse_nex_seqs(FROZEN / "popart/cp_215_popart.nex")
mt_nex_seqs = parse_nex_seqs(FROZEN / "popart/mt_215_popart.nex")

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.0, 6.2))
draw_hap_network(ax1, cp_nex_seqs, cp_h2m, "A. Chloroplast haplotype network (14 chlorotypes, 157 SNPs)")
draw_hap_network(ax2, mt_nex_seqs, mt_h2m, "B. Mitochondrial haplotype network (22 mitotypes, 325 SNPs)")
leg2 = [mpatches.Patch(color=GRP_COLORS[k], label=k.replace("_", " ")) for k in GRP_COLORS]
fig.legend(handles=leg2, loc="lower center", ncol=4, fontsize=8.5, frameon=False, bbox_to_anchor=(0.5, -0.02))
fig.tight_layout()
save_fig(fig, "Figure_2_Haplotype_Networks")

# =====================================================================
# FIGURE 3: Mirrored Trees (14 CP vs 22 MT) + ALL Bootstrap + Lineage + 14-kb Marker
# =====================================================================
print("=== Building Figure 3 (Mirrored 14-CP & 22-MT Trees with ALL Bootstraps & 14-kb Marker) ===")
class Node:
    def __init__(self, name="", length=0.0, children=None):
        self.name = name; self.length = length; self.children = children or []
        self.x = 0.0; self.y = 0.0

def parse_newick(s):
    s = s.strip().rstrip(";")
    idx = 0
    def parse_sub():
        nonlocal idx
        if s[idx] == "(":
            idx += 1
            ch = []
            while True:
                ch.append(parse_sub())
                if s[idx] == ",": idx += 1
                elif s[idx] == ")": idx += 1; break
            lbl = ""
            while idx < len(s) and s[idx] not in ",():":
                lbl += s[idx]; idx += 1
            length = 0.0
            if idx < len(s) and s[idx] == ":":
                idx += 1; ls = ""
                while idx < len(s) and s[idx] not in ",()":
                    ls += s[idx]; idx += 1
                length = float(ls) if ls else 0.0
            return Node(lbl, length, ch)
        else:
            lbl = ""
            while idx < len(s) and s[idx] not in ",():":
                lbl += s[idx]; idx += 1
            length = 0.0
            if idx < len(s) and s[idx] == ":":
                idx += 1; ls = ""
                while idx < len(s) and s[idx] not in ",()":
                    ls += s[idx]; idx += 1
                length = float(ls) if ls else 0.0
            return Node(lbl, length, [])
    return parse_sub()

def layout_tree(root, mirror=False):
    leaves = []
    def get_leaves(nd):
        if not nd.children: leaves.append(nd)
        else:
            for c in nd.children: get_leaves(c)
    get_leaves(root)
    for i, lf in enumerate(leaves):
        lf.y = float(len(leaves) - 1 - i)
    def set_xy(nd, depth):
        nd.x = depth
        if nd.children:
            for c in nd.children:
                set_xy(c, depth + max(c.length, 0.0005))
            nd.y = sum(c.y for c in nd.children) / len(nd.children)
    set_xy(root, 0.0)
    max_x = max(lf.x for lf in leaves) or 1.0
    def norm_x(nd):
        nd.x = (1.0 - nd.x / max_x) if mirror else (nd.x / max_x)
        for c in nd.children: norm_x(c)
    norm_x(root)
    return {lf.name: lf.y for lf in leaves}

cp_tree = parse_newick((FROZEN / "trees/cp_14_haplotypes_stdboot.treefile").read_text())
mt_tree = parse_newick((FROZEN / "trees/mt_22_haplotypes_stdboot.treefile").read_text())
cp_leaf_y = layout_tree(cp_tree, mirror=False)
mt_leaf_y = layout_tree(mt_tree, mirror=True)
# هم‌مقیاس کردن محور y دو درخت به [0, 1]
cp_max_y = max(cp_leaf_y.values()) or 1.0
mt_max_y = max(mt_leaf_y.values()) or 1.0

def scale_y(nd, my):
    nd.y /= my
    for c in nd.children: scale_y(c, my)
scale_y(cp_tree, cp_max_y)
scale_y(mt_tree, mt_max_y)
cp_leaf_y = {k: v / cp_max_y for k, v in cp_leaf_y.items()}
mt_leaf_y = {k: v / mt_max_y for k, v in mt_leaf_y.items()}

# میتوتایپ‌های دارای قطعه 14kb (تبار E3)
has_14kb = {"MT_H07", "MT_H10", "MT_H13", "MT_H15", "MT_H19"}
# تبار غالب هر میتوتایپ
mt_dom_lin = {}
for h, ms in mt_h2m.items():
    ls = [cp_lin_map[cp_s2h[m]] for m in ms if m in cp_s2h]
    mt_dom_lin[h] = Counter(ls).most_common(1)[0][0] if ls else "cuspidata"

fig, ax = plt.subplots(figsize=(13.5, 7.8))

def draw_tree_on(ax, nd, x_off, x_scale, is_right=False):
    if nd.children:
        ys = [c.y for c in nd.children]
        x_cur = x_off + nd.x * x_scale
        ax.plot([x_cur, x_cur], [min(ys), max(ys)], color="#222222", lw=1.0, zorder=2)
        for c in nd.children:
            xc = x_off + c.x * x_scale
            ax.plot([x_cur, xc], [c.y, c.y], color="#222222", lw=1.0, zorder=2)
            draw_tree_on(ax, c, x_off, x_scale, is_right)
        # نمایش مقدار بوت‌استرپ همه گره‌ها (حتی گره‌های ضعیف)
        if nd.name and nd.name.replace(".", "").isdigit():
            dx = 0.012 if is_right else -0.012
            ha = "left" if is_right else "right"
            ax.text(x_cur + dx, nd.y + 0.011, nd.name, fontsize=6.5, color="#B00020",
                    fontweight="bold" if float(nd.name) >= 70 else "normal", ha=ha, va="bottom", zorder=5)

draw_tree_on(ax, cp_tree, 0.0, 0.36, is_right=False)
draw_tree_on(ax, mt_tree, 0.64, 0.36, is_right=True)

# برچسب برگ‌های CP و نقاط رنگ تبار
for h, y in cp_leaf_y.items():
    lin = cp_lin_map[h]
    col = LIN_COLORS[lin]
    ax.scatter([0.365], [y], color=col, s=42, edgecolor="black", lw=0.4, zorder=4)
    ax.text(0.376, y, f"{h} (n={len(cp_h2m[h])})", va="center", ha="left", fontsize=7.5, fontweight="bold", color=col)

# برچسب برگ‌های MT، رنگ تبار و نشانگر حضور قطعه 14kb
for h, y in mt_leaf_y.items():
    lin = mt_dom_lin[h]
    col = LIN_COLORS[lin]
    ax.scatter([0.635], [y], color=col, s=42, edgecolor="black", lw=0.4, zorder=4)
    mark14 = " ★14kb" if h in has_14kb else ""
    ax.text(0.624, y, f"{h} (n={len(mt_h2m[h])}){mark14}", va="center", ha="right", fontsize=7.2,
            fontweight="bold", color=col)

# خطوط اتصال بین کلروتایپ و میتوتایپِ نمونه‌های مشترک
links = Counter((cp_s2h[s], mt_s2h[s]) for s in meta_map if s in cp_s2h and s in mt_s2h)
for (ch, mh), cnt in links.items():
    col = LIN_COLORS[cp_lin_map[ch]]
    lw = 0.6 + 0.25 * math.sqrt(cnt)
    ax.plot([0.455, 0.545], [cp_leaf_y[ch], mt_leaf_y[mh]], color=col, alpha=0.45, lw=lw, zorder=1)

ax.text(0.18, 1.05, "Chloroplast ML tree (14 chlorotypes, K3Pu+ASC, 1,000 bootstrap)", ha="center", fontweight="bold", fontsize=9.5)
ax.text(0.82, 1.05, "Mitochondrial ML tree (22 mitotypes, K3Pu+ASC, 1,000 bootstrap)", ha="center", fontweight="bold", fontsize=9.5)
leg3 = [mpatches.Patch(color=LIN_COLORS[k], label=k) for k in LIN_COLORS] + [
    mpatches.Patch(color="none", label="★14kb = Presence of 14-kb MT segment (456–470 kb)")
]
ax.legend(handles=leg3, loc="lower center", ncol=3, fontsize=8, frameon=False, bbox_to_anchor=(0.5, -0.07))
ax.set_xlim(-0.02, 1.02); ax.set_ylim(-0.04, 1.09)
ax.axis("off")
fig.tight_layout()
save_fig(fig, "Figure_3_Mirrored_Trees")

# =====================================================================
# FIGURE 4: Allelic Matrix of ALL 35 Iranian MT SNPs + CP 66,347
# =====================================================================
print("=== Building Figure 4 (Allelic Matrix: 35 Iranian MT SNPs + CP 66,347) ===")
def load_vcf_map(vcf_gz):
    hdr = []; m = {}
    with gzip.open(vcf_gz, "rt") as fh:
        for l in fh:
            if l.startswith("#CHROM"): hdr = l.rstrip("\n").split("\t")[9:]; continue
            if l.startswith("#"): continue
            p = l.rstrip("\n").split("\t")
            pos = int(p[1]); ref, alt = p[3], p[4]
            m[pos] = (ref, alt, {s: (ref if f.split(":")[0]=="0" else (alt if f.split(":")[0]=="1" else "N")) for s, f in zip(hdr, p[9:])})
    return m

cp_vmap = load_vcf_map(FROZEN / "cp_215_frozen.vcf.gz")
mt_vmap = load_vcf_map(FROZEN / "mt_215_frozen_biallelic.vcf.gz")

s6_rows = [r for r in csv.DictReader((FROZEN / "iran_mt_35_diagnostic_snps_nuclear_check.tsv").open(), delimiter="\t")]
new12_set = {55855, 166143, 268102, 273565, 334557, 480978, 498653, 574566, 603323, 605909, 634303, 649743}
s35 = [r for r in s6_rows if r["Set"] == "23" or int(r["MT_Pos"]) in new12_set]
s35.sort(key=lambda r: int(r["MT_Pos"]))

clean6_set = {6856, 221156, 268102, 411939, 543236, 552414}
alt_nuc_set = {int(r["MT_Pos"]) for r in s35 if r["Nuclear_Match"] == "ALT"}

row_haps = [
    ("MT_H01 (Iran+Med)", mt_h2m["MT_H01"]),
    ("MT_H02 (Iran-spec)", mt_h2m["MT_H02"]),
    ("MT_H22 (Iran-spec)", mt_h2m["MT_H22"]),
    ("MT_H03 (Iran-spec)", mt_h2m["MT_H03"]),
    ("MT_H04 (Med E1)", mt_h2m["MT_H04"]),
    ("MT_H08 (Syria E1)", mt_h2m["MT_H08"]),
    ("MT_H09 (Greece E1)", mt_h2m["MT_H09"]),
    ("MT_H11 (Greece E1)", mt_h2m["MT_H11"]),
    ("MT_H14 (Syria E1)", mt_h2m["MT_H14"]),
    ("cuspidata (H20/H23)", mt_h2m["MT_H20"] + mt_h2m["MT_H23"]),
]

base_colors = {"A": "#A6CEE3", "C": "#B2DF8A", "G": "#FDBF6F", "T": "#FB9A99", "N": "#E0E0E0"}
cols_lbl = [f"MT_{r['MT_Pos']}" for r in s35] + ["CP_66347"]
n_rows, n_cols = len(row_haps), len(cols_lbl)

fig, ax = plt.subplots(figsize=(16.5, 5.8))
for j, col_name in enumerate(cols_lbl):
    is_cp = (col_name == "CP_66347")
    pos = 66347 if is_cp else int(col_name.split("_")[1])
    vmap = cp_vmap if is_cp else mt_vmap
    ref, alt, smap = vmap[pos]
    # آلل‌های ردیف‌های غیر-ایرانی (Med E1 + cuspidata) برای تشخیص آلل اختصاصی ایران
    non_ir_als = set()
    row_als = []
    for r_idx, (r_lbl, mems) in enumerate(row_haps):
        als = [smap[m] for m in mems if m in smap and smap[m] != "N"]
        al = Counter(als).most_common(1)[0][0] if als else "N"
        row_als.append(al)
        if r_idx >= 4 or r_idx == 0:
            if al != "N": non_ir_als.add(al)

    for i, al in enumerate(row_als):
        y = n_rows - 1 - i
        fc = base_colors.get(al, "#E0E0E0")
        is_ir_priv = (i in (1, 2, 3)) and (al != "N") and (al not in non_ir_als)
        ec = "#C00000" if is_ir_priv else "#FFFFFF"
        lw = 1.6 if is_ir_priv else 0.5
        rect = mpatches.Rectangle((j, y), 1, 1, facecolor=fc, edgecolor=ec, linewidth=lw, zorder=2 if is_ir_priv else 1)
        ax.add_patch(rect)
        ax.text(j + 0.5, y + 0.5, al, ha="center", va="center", fontsize=7.5,
                fontweight="bold" if is_ir_priv else "normal", color="#111111", zorder=3)

    # نوار بالایی وضعیت هسته‌ای / پاک بودن
    if is_cp:
        top_c, top_t = "#333333", "CP"
    elif pos in clean6_set:
        top_c, top_t = "#1b9e77", "★"
    elif pos in alt_nuc_set:
        top_c, top_t = "#d95f02", "A"
    else:
        top_c, top_t = "#7570b3", "R"
    ax.add_patch(mpatches.Rectangle((j, n_rows + 0.15), 1, 0.55, facecolor=top_c, edgecolor="white", lw=0.5))
    ax.text(j + 0.5, n_rows + 0.425, top_t, ha="center", va="center", fontsize=7, color="white", fontweight="bold")

ax.set_xlim(0, n_cols); ax.set_ylim(0, n_rows + 0.85)
ax.set_xticks([j + 0.5 for j in range(n_cols)])
ax.set_xticklabels(cols_lbl, rotation=90, fontsize=7.2)
ax.set_yticks([n_rows - 1 - i + 0.5 for i in range(n_rows)])
ax.set_yticklabels([r[0] for r in row_haps], fontsize=8.5, fontweight="bold")
ax.set_title("Allelic matrix of all 35 Iranian diagnostic MT SNPs and chloroplast site CP_66347", loc="left", fontweight="bold", fontsize=10.5, pad=10)
ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)

leg4 = [
    mpatches.Patch(color="#1b9e77", label="★ = Nuclear-CLEAN (6 sites)"),
    mpatches.Patch(color="#7570b3", label="R = Nuclear REF-match (25 sites)"),
    mpatches.Patch(color="#d95f02", label="A = Nuclear ALT-match (4 sites)"),
    mpatches.Patch(facecolor="white", edgecolor="#C00000", lw=1.6, label="Red box = Iran-private allele"),
]
ax.legend(handles=leg4, loc="upper center", ncol=4, fontsize=8, frameon=False, bbox_to_anchor=(0.5, -0.22))
fig.tight_layout()
save_fig(fig, "Figure_4_Allelic_Matrix_35SNPs")

# =====================================================================
# FIGURE 5: 14-kb MT Segment (A: Depth profiles + breakpoints + 30-31kb link; B: 215 samples by lineage)
# =====================================================================
print("=== Building Figure 5 (14-kb MT Segment Profiles, Breakpoints & 215-Sample Relative Depth) ===")
mt_ctg = [l.split("\t")[0] for l in FAI.open() if "LR743801.1" in l][0]
seg14_rows = list(csv.DictReader((FROZEN / "mt_14kb_456k_470k_reldepth_215.tsv").open(), delimiter="\t"))
mt_med_map = {r["Sample_ID"]: float(r["MT_Median_Depth"]) for r in seg14_rows}

# انتخاب 1 نمونه نماینده از هر تبار
rep_samples = [
    ("E3 (EU32 / MT_H07)",           mt_h2m["MT_H07"][0], LIN_COLORS["E3"]),
    ("E1 (IC1 / MT_H02, Iran)",      "IC1",               LIN_COLORS["E1"]),
    ("E2 (EU10 / MT_H05)",           mt_h2m["MT_H05"][0], LIN_COLORS["E2"]),
    ("guan./mar.-like (MT_H17)",     mt_h2m["MT_H17"][0], LIN_COLORS["guanchica/maroccana-like"]),
    ("cuspidata (IC150b / MT_H23)",  "IC150b",            LIN_COLORS["cuspidata"]),
]

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.5, 5.2), gridspec_kw={"width_ratios": [1.25, 1.0]})

win = 200
start_bp, end_bp = 450000, 476000
bins = np.arange(start_bp, end_bp, win)

ax1.axvspan(456.0, 470.0, color="#FFF3CD", alpha=0.65, zorder=0, label="14-kb segment (456–470 kb)")
ax1.axvspan(455.838, 456.364, color="#E15759", alpha=0.35, zorder=1)
ax1.axvline(470.160, color="#C00000", linestyle="--", lw=1.1, zorder=4)
ax1.axvline(456.10, color="#C00000", linestyle="--", lw=1.1, zorder=4)

for lbl, s, col in rep_samples:
    bam = BAMS / f"{s}.irb_masked.bam"
    res = subprocess.run(["samtools", "depth", "-a", "-Q", "30", "-r", f"{mt_ctg}:{start_bp}-{end_bp}", str(bam)],
                         capture_output=True, text=True, check=True)
    arr = np.zeros(end_bp - start_bp + 1)
    for l in res.stdout.splitlines():
        _, ps, ds = l.split("\t")
        idx = int(ps) - start_bp
        if 0 <= idx < len(arr): arr[idx] = int(ds)
    med = mt_med_map[s] or 1.0
    xs = [(b + win/2) / 1000.0 for b in bins]
    ys = [np.mean(arr[b-start_bp:b-start_bp+win]) / med for b in bins]
    ax1.plot(xs, ys, label=lbl, color=col, lw=1.5, zorder=3)

ax1.annotate("Left breakpoint cluster\n455,838–456,364 bp\n(split reads -> 30–31 kb)",
             xy=(456.1, 1.25), xytext=(450.3, 1.48), fontsize=7, color="#900000", fontweight="bold",
             arrowprops=dict(arrowstyle="->", color="#900000", lw=0.9))
ax1.annotate("Right sharp breakpoint\n470,160 bp\n(split reads -> 30–31 kb)",
             xy=(470.16, 1.25), xytext=(467.8, 1.48), fontsize=7, color="#900000", fontweight="bold",
             arrowprops=dict(arrowstyle="->", color="#900000", lw=0.9))

ax1.set_xlim(450, 476); ax1.set_ylim(-0.05, 1.75)
ax1.set_xlabel("Mitogenome coordinate (kb, LR743801.1)")
ax1.set_ylabel("Relative read depth (Depth / MT median)")
ax1.set_title("A. Normalized depth profiles & structural breakpoints", loc="left", fontweight="bold", fontsize=10)
ax1.legend(loc="lower center", fontsize=7.2, framealpha=0.9, ncol=2)
ax1.grid(True, linestyle=":", alpha=0.4)

# Panel B: 215-sample relative depth by CP Lineage
lin_order = ["E3", "E1", "E2", "guanchica/maroccana-like", "cuspidata"]
by_lin = defaultdict(list)
for r in seg14_rows:
    s = r["Sample_ID"]
    lin = cp_lin_map.get(cp_s2h.get(s, ""), "E1" if meta_map[s]["Group_Final"]=="Iranian" else "cuspidata")
    by_lin[lin].append(float(r["Seg14kb_Relative_Depth"]))

rng = np.random.default_rng(42)
for idx, lin in enumerate(lin_order):
    vals = by_lin[lin]
    col = LIN_COLORS[lin]
    xj = idx + rng.uniform(-0.22, 0.22, size=len(vals))
    ax2.scatter(xj, vals, color=col, alpha=0.72, s=22, edgecolor="white", lw=0.3, zorder=3)
    if vals:
        med_v = statistics.median(vals)
        ax2.plot([idx - 0.3, idx + 0.3], [med_v, med_v], color="black", lw=2.0, zorder=4)

ax2.axhline(0.5, color="#888888", linestyle="--", lw=0.8)
ax2.set_xticks(range(len(lin_order)))
ax2.set_xticklabels([f"{l.replace('-like','')}\n(n={len(by_lin[l])})" for l in lin_order], fontsize=7.8)
ax2.set_ylabel("Relative depth of 456–470 kb segment")
ax2.set_ylim(-0.05, 1.25)
ax2.set_title("B. 14-kb segment relative depth across 215 samples", loc="left", fontweight="bold", fontsize=10)
ax2.grid(True, axis="y", linestyle=":", alpha=0.4)

fig.tight_layout()
save_fig(fig, "Figure_5_14kb_Segment")
print("=== ALL 5 MAIN FIGURES COMPLETED ===")
PYEOF
