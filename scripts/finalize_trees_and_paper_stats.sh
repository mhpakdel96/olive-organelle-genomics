#!/bin/bash
set -euo pipefail
export PATH="/cfs/earth/scratch/xpkk/.conda/envs/olive_cp/bin:$PATH"

BASE="/cfs/earth/scratch/xpkk/Olive_Organel"
OUT="$BASE/results/08_remapped_irb/final_call"
PHY="$BASE/results/05_phylogeny/final_216_irb"
DELIV="$BASE/results/09_final_deliverables"
mkdir -p "$PHY" "$DELIV"

echo "=== 1. Running final IQ-TREE phylogenies (+ASC, 1000 UFBoot/SH-aLRT) ==="
iqtree3 -s "$OUT/cp_216_irb_ad90_reldp.fasta" -pre "$PHY/cp_216_irb_ad90_reldp" \
  -m MFP+ASC -B 1000 -alrt 1000 -o IC150b -nt AUTO -ntmax 12 --redo

iqtree3 -s "$OUT/mt_216_irb_ad90_reldp_L12.fasta" -pre "$PHY/mt_216_irb_ad90_reldp_L12" \
  -m MFP+ASC -B 1000 -alrt 1000 -o IC150b -nt AUTO -ntmax 12 --redo

echo ""
echo "=== 2. Paper-focused analyses: IRa SNPs, fixed 1%-N tables, AMOVA/Phi_ST, SNP annotation & PopART NEXUS ==="
python3 - << 'PYEOF'
import csv, gzip, random, urllib.request
from collections import Counter, defaultdict
from pathlib import Path

BASE  = Path("/cfs/earth/scratch/xpkk/Olive_Organel")
OUT   = BASE / "results/08_remapped_irb/final_call"
DELIV = BASE / "results/09_final_deliverables"
META  = BASE / "results/07_final_216/olive_216_metadata.tsv"

meta_rows = list(csv.DictReader(META.open(), delimiter="\t"))
meta_map  = {r["Sample_ID"]: r for r in meta_rows}

def get_group(r):
    if "cuspidata" in r["Taxon_Subspecies"].lower() or r["Geographic_Region"] == "Outgroup_Cuspidata":
        return "Outgroup_Cuspidata"
    if r["Country"] == "Iran":
        return "Iranian"
    if "wild" in r["Status"].lower() or "wild" in r["Cultivar_or_Name"].lower() or "oleaster" in r["Status"].lower():
        return "Mediterranean_Wild"
    return "Mediterranean_Cultivated"

def get_trait(r):
    g = get_group(r)
    if g == "Iranian":
        return r["Geographic_Region"]
    return g

def load_fa(path):
    seqs, name, buf = {}, None, []
    for l in path.open():
        l = l.strip()
        if l.startswith(">"):
            if name: seqs[name] = "".join(buf)
            name, buf = l[1:], []
        elif l: buf.append(l)
    if name: seqs[name] = "".join(buf)
    return seqs

# ---------------------------------------------------------------------
# A. لیست 7 SNP بازیابی‌شده در IRa + آنوتاسیون ژنومی از NCBI Feature Table
# ---------------------------------------------------------------------
def fetch_ft_genes(acc):
    url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id={acc}&rettype=ft&retmode=text"
    txt = urllib.request.urlopen(url, timeout=30).read().decode()
    feats = []
    cur_type = cur_iv = None
    cur_gene = cur_prod = ""
    def flush():
        if cur_type in ("gene", "CDS", "tRNA", "rRNA") and cur_iv:
            feats.append((cur_iv[0], cur_iv[1], cur_type, cur_gene or cur_prod or cur_type))
    for line in txt.splitlines():
        if not line.strip() or line.startswith(">Feature"): continue
        if not line.startswith("\t"):
            flush()
            p = line.split("\t")
            if len(p) >= 3:
                s = int(p[0].lstrip("<>"))
                e = int(p[1].lstrip("<>"))
                cur_iv = (min(s, e), max(s, e))
                cur_type = p[2].strip()
                cur_gene = cur_prod = ""
        else:
            p = line.strip().split("\t")
            if len(p) == 2:
                if p[0] == "gene": cur_gene = p[1]
                elif p[0] == "product": cur_prod = p[1]
    flush()
    return feats

def annot_pos(pos, feats):
    hits = [f"{ft}:{nm}" for s, e, ft, nm in feats if s <= pos <= e]
    if not hits:
        # پیدا کردن نزدیک‌ترین ژن‌ها
        left  = [(pos - e, nm) for s, e, ft, nm in feats if ft == "gene" and e < pos]
        right = [(s - pos, nm) for s, e, ft, nm in feats if ft == "gene" and s > pos]
        l_str = min(left)[1] if left else "start"
        r_str = min(right)[1] if right else "end"
        return f"intergenic ({l_str}--{r_str})"
    return "; ".join(sorted(set(hits)))

print("--- A. Fetching NCBI feature tables for LR743800.1 (CP) & LR743801.1 (MT) ---")
try:
    cp_feats = fetch_ft_genes("LR743800.1")
    mt_feats = fetch_ft_genes("LR743801.1")
    print(f"  Loaded features: CP={len(cp_feats)} | MT={len(mt_feats)}")
except Exception as e:
    print(f"  Warning: Could not fetch NCBI feature tables ({e}); skipping gene names.")
    cp_feats, mt_feats = [], []

print("\n--- B. 7 Recovered SNPs inside CP IRa (86,613-112,354 bp) ---")
ira_rows = []
with gzip.open(OUT / "cp_216_irb_ad90_reldp.vcf.gz", "rt") as fh:
    for line in fh:
        if line.startswith("#CHROM"):
            hdr = line.rstrip("\n").split("\t")[9:]
            continue
        if line.startswith("#"): continue
        p = line.rstrip("\n").split("\t")
        pos = int(p[1])
        if 86613 <= pos <= 112354:
            gts = [f.split(":")[0] for f in p[9:]]
            alt_grps = Counter(get_group(meta_map[s]) for s, g in zip(hdr, gts) if g == "1")
            n_miss = gts.count(".")
            ann = annot_pos(pos, cp_feats) if cp_feats else "NA"
            ira_rows.append((pos, p[3], p[4], n_miss, dict(alt_grps), ann))
            print(f"  CP IRa pos={pos:6d} {p[3]}>{p[4]} | N={n_miss:2d} | ALT groups={dict(alt_grps)} | {ann}")

print("\n--- C. Genomic Annotation of 23 Iranian Diagnostic MT SNPs ---")
diag_in = BASE / "results/07_final_216/iran_mt_diagnostic_snps.tsv"
diag_out = DELIV / "iran_mt_diagnostic_snps_annotated.tsv"
coding_c = inter_c = 0
with diag_in.open() as fin, diag_out.open("w", newline="") as fout:
    rd = csv.DictReader(fin, delimiter="\t")
    w = csv.writer(fout, delimiter="\t")
    w.writerow(rd.fieldnames + ["Annotation"])
    for r in rd:
        pos = int(r["Pos"])
        ann = annot_pos(pos, mt_feats) if mt_feats else "NA"
        if "CDS:" in ann or "tRNA:" in ann or "rRNA:" in ann: coding_c += 1
        elif ann.startswith("intergenic"): inter_c += 1
        w.writerow([r[k] for k in rd.fieldnames] + [ann])
        print(f"  MT {pos:7d} ({r['Ref']}/{r['Alt']}, AD95={r['In_AD95']:5s}) -> {ann}")
print(f"  Summary: coding/RNA={coding_c}, intergenic={inter_c} (total=23)")

# ---------------------------------------------------------------------
# D. اصلاح جدول 1pctN (نگه‌داشتن تک‌عضوهای با N در هاپلوتایپ مستقل خودشان)
# ---------------------------------------------------------------------
cp_seqs = load_fa(OUT / "cp_216_irb_ad90_reldp.fasta")
mt_seqs = load_fa(OUT / "mt_216_irb_ad90_reldp_L12.fasta")

def export_fixed_1pct(org, seqs):
    n_sites = len(next(iter(seqs.values())))
    keep_s = [s for s in seqs if (seqs[s].count("N") / n_sites) <= 0.05]
    cols = [j for j in range(n_sites) if (sum(1 for s in keep_s if seqs[s][j] == "N") / len(keep_s)) <= 0.01]
    full_groups = defaultdict(list)
    partial_s = []
    for s in keep_s:
        sub = "".join(seqs[s][j] for j in cols)
        if "N" not in sub: full_groups[sub].append(s)
        else: partial_s.append((s, sub))
    ambig = []
    for s, sub in partial_s:
        matches = [hseq for hseq in full_groups if all(a == b or a == "N" for a, b in zip(sub, hseq))]
        if len(matches) == 1:
            full_groups[matches[0]].append(s)
        elif len(matches) == 0:
            # هاپلوتایپ یکتا با اندکی N -> هاپلوتایپ مستقل
            full_groups[sub].append(s)
        else:
            ambig.append((s, len(matches)))
    ranked = sorted(full_groups.items(), key=lambda kv: -len(kv[1]))
    grp_names = ["Iranian", "Mediterranean_Cultivated", "Mediterranean_Wild", "Outgroup_Cuspidata"]
    out_p = DELIV / f"{org.lower()}_216_irb_haplotypes_1pctN_fixed.tsv"
    with out_p.open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["Haplotype", "Total"] + grp_names + ["Samples"])
        for idx, (_, members) in enumerate(ranked, 1):
            cnts = Counter(get_group(meta_map[m]) for m in members)
            w.writerow([f"{org}_H{idx:02d}", len(members)] + [cnts[g] for g in grp_names] + [",".join(members)])
    print(f"\n--- D. Fixed {org} [1pctN]: {len(ranked)} haplotypes (ambiguous multi-match={len(ambig)}: {ambig}) ---")
    return keep_s, cols

cp_keep, _ = export_fixed_1pct("CP", cp_seqs)
mt_keep, _ = export_fixed_1pct("MT", mt_seqs)

# ---------------------------------------------------------------------
# E. آزمون AMOVA و Pairwise Phi_ST (Excoffier et al. 1992, 1000 permutations)
# ---------------------------------------------------------------------
def calc_phist(seqs_sub, labels, n_perm=1000, seed=42):
    n = len(seqs_sub)
    # ماتریس فاصله نوکلئوتیدی جفتی (بدون N)
    dmat = [[0.0]*n for _ in range(n)]
    for i in range(n):
        si = seqs_sub[i]
        for j in range(i+1, n):
            sj = seqs_sub[j]
            d = sum(1 for a, b in zip(si, sj) if a != b and a != "N" and b != "N")
            dmat[i][j] = dmat[j][i] = float(d)

    def phi_from_labels(lbls):
        grps = defaultdict(list)
        for idx, l in enumerate(lbls): grps[l].append(idx)
        k = len(grps)
        if k < 2: return 0.0
        ssd_tot = sum(dmat[i][j] for i in range(n) for j in range(i+1, n)) / n
        ssd_wp = 0.0
        sum_n2 = 0.0
        for idxs in grps.values():
            ni = len(idxs)
            sum_n2 += ni * ni
            if ni > 1:
                ssd_wp += sum(dmat[a][b] for p, a in enumerate(idxs) for b in idxs[p+1:]) / ni
        ssd_ap = ssd_tot - ssd_wp
        df_ap = k - 1
        df_wp = n - k
        if df_wp <= 0: return 0.0
        ms_ap = ssd_ap / df_ap
        ms_wp = ssd_wp / df_wp
        n0 = (n - sum_n2 / n) / df_ap
        va = (ms_ap - ms_wp) / n0
        vb = ms_wp
        return va / (va + vb) if (va + vb) > 0 else 0.0

    obs = phi_from_labels(labels)
    rng = random.Random(seed)
    ge = 0
    perm_l = list(labels)
    for _ in range(n_perm):
        rng.shuffle(perm_l)
        if phi_from_labels(perm_l) >= obs - 1e-12:
            ge += 1
    pval = (ge + 1) / (n_perm + 1)
    return obs, pval

print("\n--- E. AMOVA & Pairwise Phi_ST on MT (0%-N SNPs, 1000 permutations) ---")
n_mt = len(next(iter(mt_seqs.values())))
mt_zero = [j for j in range(n_mt) if all(mt_seqs[s][j] != "N" for s in mt_keep)]
mt_0seq = {s: "".join(mt_seqs[s][j] for j in mt_zero) for s in mt_keep}

amova_rows = []
# 1. بین 3 گروه اصلی (Iranian vs Med_C vs Med_W)
ing_s = [s for s in mt_keep if get_group(meta_map[s]) != "Outgroup_Cuspidata"]
phi_all, p_all = calc_phist([mt_0seq[s] for s in ing_s], [get_group(meta_map[s]) for s in ing_s])
print(f"  Global AMOVA (Iran vs Med_C vs Med_W, n={len(ing_s)}): Phi_ST = {phi_all:.4f} (p = {p_all:.4f})")
amova_rows.append(("Global_3Groups", "Iran_vs_MedC_vs_MedW", len(ing_s), f"{phi_all:.4f}", f"{p_all:.4f}"))

for g1, g2 in [("Iranian", "Mediterranean_Cultivated"), ("Iranian", "Mediterranean_Wild"), ("Mediterranean_Cultivated", "Mediterranean_Wild")]:
    sub = [s for s in ing_s if get_group(meta_map[s]) in (g1, g2)]
    ph, pv = calc_phist([mt_0seq[s] for s in sub], [get_group(meta_map[s]) for s in sub])
    print(f"  Pairwise {g1:24s} vs {g2:24s} (n={len(sub):3d}): Phi_ST = {ph:.4f} (p = {pv:.4f})")
    amova_rows.append(("Pairwise_Major", f"{g1}_vs_{g2}", len(sub), f"{ph:.4f}", f"{pv:.4f}"))

# 2. بین 4 منطقه جغرافیایی داخل ایران
iran_s = [s for s in mt_keep if get_group(meta_map[s]) == "Iranian"]
regs = sorted(set(meta_map[s]["Geographic_Region"] for s in iran_s))
phi_ir, p_ir = calc_phist([mt_0seq[s] for s in iran_s], [meta_map[s]["Geographic_Region"] for s in iran_s])
print(f"\n  Within-Iran AMOVA ({len(regs)} regions, n={len(iran_s)}): Phi_ST = {phi_ir:.4f} (p = {p_ir:.4f})")
amova_rows.append(("Within_Iran_AMOVA", "4_Iranian_Regions", len(iran_s), f"{phi_ir:.4f}", f"{p_ir:.4f}"))

for i, r1 in enumerate(regs):
    for r2 in regs[i+1:]:
        sub = [s for s in iran_s if meta_map[s]["Geographic_Region"] in (r1, r2)]
        ph, pv = calc_phist([mt_0seq[s] for s in sub], [meta_map[s]["Geographic_Region"] for s in sub])
        print(f"  Pairwise {r1:18s} vs {r2:18s} (n={len(sub):2d}): Phi_ST = {ph:.4f} (p = {pv:.4f})")
        amova_rows.append(("Pairwise_Iran_Regions", f"{r1}_vs_{r2}", len(sub), f"{ph:.4f}", f"{pv:.4f}"))

with (DELIV / "amova_phist_mt_results.tsv").open("w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["Analysis", "Comparison", "N_Samples", "Phi_ST", "P_value_1000perm"])
    w.writerows(amova_rows)

# ---------------------------------------------------------------------
# F. ساخت فایل NEXUS آماده برای PopART (Median-Joining Haplotype Network)
# ---------------------------------------------------------------------
def write_popart_nexus(org, seqs, keep_s, out_nex):
    n_sites = len(next(iter(seqs.values())))
    zero_cols = [j for j in range(n_sites) if all(seqs[s][j] != "N" for s in keep_s)]
    hgroups = defaultdict(list)
    for s in keep_s:
        hgroups["".join(seqs[s][j] for j in zero_cols)].append(s)
    ranked = sorted(hgroups.items(), key=lambda kv: -len(kv[1]))
    traits = ["Iran_North", "Iran_West", "Iran_Center_South", "Iran_Southwest",
              "Mediterranean_Cultivated", "Mediterranean_Wild", "Outgroup_Cuspidata"]
    with out_nex.open("w") as fh:
        fh.write("#NEXUS\n\nBEGIN DATA;\n")
        fh.write(f"DIMENSIONS NTAX={len(ranked)} NCHAR={len(zero_cols)};\n")
        fh.write("FORMAT DATATYPE=DNA MISSING=? GAP=-;\nMATRIX\n")
        for idx, (hseq, _) in enumerate(ranked, 1):
            fh.write(f"{org}_H{idx:02d}  {hseq}\n")
        fh.write(";\nEND;\n\nBEGIN TRAITS;\n")
        fh.write(f"Dimensions NTRAITS={len(traits)};\n")
        fh.write("Format labels=yes missing=? separator=Comma;\n")
        fh.write("TraitLabels " + " ".join(traits) + ";\nMatrix\n")
        for idx, (_, members) in enumerate(ranked, 1):
            cnts = Counter(get_trait(meta_map[m]) for m in members)
            fh.write(f"{org}_H{idx:02d} " + ",".join(str(cnts[t]) for t in traits) + "\n")
        fh.write(";\nEND;\n")
    print(f"  Wrote PopART NEXUS: {out_nex} ({len(ranked)} haplotypes x {len(zero_cols)} sites)")

print("\n--- F. Exporting PopART NEXUS files (0%-N haplotypes + geographic traits) ---")
write_popart_nexus("MT", mt_seqs, mt_keep, DELIV / "mt_216_popart.nex")
write_popart_nexus("CP", cp_seqs, cp_keep, DELIV / "cp_216_popart.nex")
PYEOF

echo ""
echo "=== 3. Copying final deliverables into $DELIV ==="
cp "$PHY/cp_216_irb_ad90_reldp.treefile" "$DELIV/"
cp "$PHY/mt_216_irb_ad90_reldp_L12.treefile" "$DELIV/"
cp "$OUT/cp_216_irb_haplotypes_0pctN.tsv" "$DELIV/"
cp "$OUT/mt_216_irb_haplotypes_0pctN.tsv" "$DELIV/"
cp "$OUT/sample_depths_and_callable_216.tsv" "$DELIV/"
ls -lh "$DELIV/"
echo "=== ALL FINALIZED ==="
