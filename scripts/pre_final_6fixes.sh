#!/bin/bash
set -euo pipefail
export PATH="/cfs/earth/scratch/xpkk/.conda/envs/olive_cp/bin:/cfs/earth/scratch/xpkk/tools/bin:$PATH"

BASE="/cfs/earth/scratch/xpkk/Olive_Organel"
FROZEN="$BASE/results/10_frozen_215"
RLIB="$BASE/tools/R_libs"

echo "================================================================================"
echo "=== [ITEM 6] Exact BLAST Thresholds in eval_mt_layers.py (MTPT & Intra-MT Repeats) ==="
sed -n '68,112p' "$BASE/scripts/03_variant_calling/eval_mt_layers.py"

echo ""
echo "================================================================================"
echo "=== Running Python Fixes for ITEMS 1, 2, 3, 4, 5 ==="
python3 - << 'PYEOF'
import csv
import gzip
import json
import math
import random
import subprocess
import urllib.parse
import urllib.request
from collections import Counter, defaultdict
from pathlib import Path

BASE   = Path("/cfs/earth/scratch/xpkk/Olive_Organel")
FROZEN = BASE / "results/10_frozen_215"
OUT    = BASE / "results/08_remapped_irb/final_call"
OLD    = BASE / "results/07_final_216"
REF_FA = BASE / "reference/irb_masked/OE9_chl-mit_IRbMasked.fa"

meta_all = list(csv.DictReader((OLD / "olive_216_metadata.tsv").open(), delimiter="\t"))
meta_215 = [r for r in meta_all if r["Sample_ID"] != "EU103"]
meta_map = {r["Sample_ID"]: r for r in meta_215}

def get_group(r):
    if "cuspidata" in r["Taxon_Subspecies"].lower() or r["Geographic_Region"] == "Outgroup_Cuspidata":
        return "Outgroup_Cuspidata"
    if r["Country"] == "Iran": return "Iranian"
    if "wild" in r["Status"].lower() or "wild" in r["Cultivar_or_Name"].lower() or "oleaster" in r["Status"].lower():
        return "Mediterranean_Wild"
    return "Mediterranean_Cultivated"

def norm_cult_fixed(sample_id, cult_name):
    # حفظ هر دو Megaritiki به‌عنوان دو درخت متمایز
    if sample_id == "EU60":  return "megaritiki_eu60"
    if sample_id == "EU107": return "megaritiki_eu107"
    # ادغام ۴ جفت/گروه تکراری جاافتاده
    aliases = {
        "EU94": "amygdalolia", "IC70": "amygdalolia",
        "EU41": "chemlaldekabylie", "EU59": "chemlaldekabylie",
        "EU51": "frantoio", "EU57": "frantoio",
        "EU36": "lechindesevilla", "EU64": "lechindesevilla", "EU65": "lechindesevilla",
    }
    if sample_id in aliases:
        return aliases[sample_id]
    return "".join(ch for ch in cult_name.lower() if ch.isalnum())

def dedup_fixed(slist):
    seen, out = set(), []
    for s in slist:
        c = norm_cult_fixed(s, meta_map[s]["Cultivar_or_Name"])
        if c and not c.startswith("wild") and not c.startswith("ic") and not c.startswith("ct"):
            if c in seen: continue
            seen.add(c)
        out.append(s)
    return out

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

def recs_to_seqs(hdr, recs):
    seqs = {s: [] for s in hdr}
    for pos, ref, alt, gts, _ in recs:
        for s, g in zip(hdr, gts):
            seqs[s].append(ref if g == "0" else (alt if g == "1" else "N"))
    return {s: "".join(v) for s, v in seqs.items()}

cp_hdr, cp_recs = load_vcf(FROZEN / "cp_215_frozen.vcf.gz")
mt_hdr, mt_recs = load_vcf(FROZEN / "mt_215_frozen_biallelic.vcf.gz")
cp_seqs = recs_to_seqs(cp_hdr, cp_recs)
mt_seqs = recs_to_seqs(mt_hdr, mt_recs)

cp_keep = [s for s in cp_hdr if (cp_seqs[s].count("N") / len(cp_recs)) <= 0.05]
mt_keep = [s for s in mt_hdr if (mt_seqs[s].count("N") / len(mt_recs)) <= 0.05]
cp_0cols = [j for j in range(len(cp_recs)) if all(cp_seqs[s][j] != "N" for s in cp_keep)]
cp_1cols = [j for j in range(len(cp_recs)) if (sum(1 for s in cp_keep if cp_seqs[s][j] == "N") / len(cp_keep)) <= 0.01]
mt_0cols = [j for j in range(len(mt_recs)) if all(mt_seqs[s][j] != "N" for s in mt_keep)]
mt_1cols = [j for j in range(len(mt_recs)) if (sum(1 for s in mt_keep if mt_seqs[s][j] == "N") / len(mt_keep)) <= 0.01]

def load_hap(path):
    s2h, h2m = {}, {}
    with path.open() as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            ms = r["Samples"].split(",")
            h2m[r["Haplotype"]] = ms
            for m in ms: s2h[m] = r["Haplotype"]
    return s2h, h2m

cp_s2h0, cp_h2m0 = load_hap(FROZEN / "cp_215_haplotypes_0pctN.tsv")
mt_s2h0, mt_h2m0 = load_hap(FROZEN / "mt_215_haplotypes_0pctN.tsv")

# هاپلوتایپ‌های 1%-N از Table S1 فریز
cp_s2h1, mt_s2h1 = {}, {}
with (FROZEN / "Table_S1_215_samples.tsv").open() as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        if not r["CP_Haplotype_1pctN"].startswith(("Ambig", "Drop")): cp_s2h1[r["Sample_ID"]] = r["CP_Haplotype_1pctN"]
        if not r["MT_Haplotype_1pctN"].startswith(("Ambig", "Drop")): mt_s2h1[r["Sample_ID"]] = r["MT_Haplotype_1pctN"]

# =====================================================================
# [ITEM 1] بازمحاسبه Hd, pi, AMOVA و Mantel با فهرست تکراری اصلاح‌شده
# =====================================================================
print("\n=== [ITEM 1] Recomputed Hd, pi, AMOVA & Mantel with Corrected Duplicate List ===")
L_cp0, L_cp1 = 94549, 102645
L_mt0, L_mt1 = 476773, 516873

def calc_hd(slist, s2h):
    sub = [s for s in slist if s in s2h]
    n = len(sub)
    hc = Counter(s2h[s] for s in sub)
    hd = (n / (n - 1)) * (1.0 - sum((c / n) ** 2 for c in hc.values())) if n > 1 else 0.0
    return n, len(hc), hd

def calc_pi(sub_seqs, cols, denom):
    tot = 0.0
    for j in cols:
        als = [s[j] for s in sub_seqs if s[j] != "N"]
        nv = len(als)
        if nv < 2: continue
        cnt = Counter(als)
        if len(cnt) < 2: continue
        vp = nv * (nv - 1) // 2
        sp = sum(c * (c - 1) // 2 for c in cnt.values())
        tot += (vp - sp) / vp
    return tot / denom

for lbl, seqs, keep_s, s2h0, s2h1, c0, c1, L0, L1 in [
    ("CP", cp_seqs, cp_keep, cp_s2h0, cp_s2h1, cp_0cols, cp_1cols, L_cp0, L_cp1),
    ("MT", mt_seqs, mt_keep, mt_s2h0, mt_s2h1, mt_0cols, mt_1cols, L_mt0, L_mt1),
]:
    dk = dedup_fixed(keep_s)
    print(f"\n  --- {lbl} (corrected dedup) ---")
    print(f"  {'Group':25s} | {'n0':3s} | {'H0':2s} | {'Hd(0%-N)':8s} | {'pi(0%-N)':12s} | {'n1':3s} | {'H1':2s} | {'Hd(1%-N)':8s} | {'pi(1%-N)':12s}")
    for gl in ["All_Ingroup", "Iranian", "Mediterranean_Cultivated", "Mediterranean_Wild"]:
        sub = [s for s in dk if (get_group(meta_map[s]) != "Outgroup_Cuspidata" if gl == "All_Ingroup" else get_group(meta_map[s]) == gl)]
        n0, h0, hd0 = calc_hd(sub, s2h0)
        n1, h1, hd1 = calc_hd(sub, s2h1)
        p0 = calc_pi([seqs[s] for s in sub], c0, L0)
        p1 = calc_pi([seqs[s] for s in sub], c1, L1)
        print(f"  {gl:25s} | {n0:3d} | {h0:2d} | {hd0:8.4f} | {p0:12.6e} | {n1:3d} | {h1:2d} | {hd1:8.4f} | {p1:12.6e}")

# AMOVA با dedup اصلاح‌شده و ذخیره برای pegas
mt_0seq = {s: "".join(mt_seqs[s][j] for j in mt_0cols) for s in mt_keep}
cp_0seq = {s: "".join(cp_seqs[s][j] for j in cp_0cols) for s in cp_keep}
mt_dedup_no141 = [s for s in dedup_fixed(mt_keep) if s != "IC141"]
ing_d  = [s for s in mt_dedup_no141 if get_group(meta_map[s]) != "Outgroup_Cuspidata"]
iran_d = [s for s in mt_dedup_no141 if get_group(meta_map[s]) == "Iranian"]

with (FROZEN / "amova_mt_ingroup_dedup_v2.fasta").open("w") as fh:
    for s in ing_d: fh.write(f">{s}\n{mt_0seq[s]}\n")
with (FROZEN / "amova_mt_ingroup_dedup_v2_groups.tsv").open("w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["Sample_ID", "Major_Group", "Iran_Region", "Locality"])
    for s in ing_d:
        r = meta_map[s]
        loc = r["Sampling_Location"] if r["Sampling_Location"] else r["Province_or_Locality"]
        w.writerow([s, get_group(r), r["Geographic_Region"], loc])

def calc_phist(seqs_sub, labels, n_perm=1000, seed=42, blocks=None):
    n = len(seqs_sub)
    dmat = [[0.0]*n for _ in range(n)]
    for i in range(n):
        si = seqs_sub[i]
        for j in range(i+1, n):
            sj = seqs_sub[j]
            dmat[i][j] = dmat[j][i] = float(sum(1 for a, b in zip(si, sj) if a != b))
    def phi(lbls):
        grps = defaultdict(list)
        for idx, l in enumerate(lbls): grps[l].append(idx)
        k = len(grps)
        if k < 2: return 0.0
        ssd_tot = sum(dmat[i][j] for i in range(n) for j in range(i+1, n)) / n
        ssd_wp = sum_n2 = 0.0
        for idxs in grps.values():
            ni = len(idxs); sum_n2 += ni * ni
            if ni > 1:
                ssd_wp += sum(dmat[a][b] for p, a in enumerate(idxs) for b in idxs[p+1:]) / ni
        df_ap, df_wp = k - 1, n - k
        if df_wp <= 0: return 0.0
        ms_ap, ms_wp = (ssd_tot - ssd_wp) / df_ap, ssd_wp / df_wp
        n0 = (n - sum_n2 / n) / df_ap
        va = (ms_ap - ms_wp) / n0
        return va / (va + ms_wp) if (va + ms_wp) > 0 else 0.0
    obs = phi(labels)
    rng = random.Random(seed)
    ge = 0
    if blocks is None:
        perm_l = list(labels)
        for _ in range(n_perm):
            rng.shuffle(perm_l)
            if phi(perm_l) >= obs - 1e-12: ge += 1
    else:
        # جایگشت در سطح محل (block permutation): کل افراد یک محل با هم برچسب منطقه می‌گیرند
        blk_to_idx = defaultdict(list)
        blk_to_lbl = {}
        for idx, (b, l) in enumerate(zip(blocks, labels)):
            blk_to_idx[b].append(idx)
            blk_to_lbl[b] = l
        bkeys = sorted(blk_to_idx.keys())
        blbls = [blk_to_lbl[b] for b in bkeys]
        for _ in range(n_perm):
            shuf = list(blbls)
            rng.shuffle(shuf)
            perm_l = [None] * n
            for b, nl in zip(bkeys, shuf):
                for idx in blk_to_idx[b]: perm_l[idx] = nl
            if phi(perm_l) >= obs - 1e-12: ge += 1
    return obs, (ge + 1) / (n_perm + 1)

print(f"\n  AMOVA (corrected dedup, excl. IC141, raw SNP count, 1000 perm):")
ph, pv = calc_phist([mt_0seq[s] for s in ing_d], [get_group(meta_map[s]) for s in ing_d])
print(f"    Global (Iran vs Med_C vs Med_W, n={len(ing_d)}): Phi_ST = {ph:.4f} (p = {pv:.4f})")
for g1, g2 in [("Iranian", "Mediterranean_Cultivated"), ("Iranian", "Mediterranean_Wild"), ("Mediterranean_Cultivated", "Mediterranean_Wild")]:
    sub = [s for s in ing_d if get_group(meta_map[s]) in (g1, g2)]
    ph, pv = calc_phist([mt_0seq[s] for s in sub], [get_group(meta_map[s]) for s in sub])
    print(f"    Pairwise {g1:24s} vs {g2:24s} (n={len(sub):3d}): Phi_ST = {ph:.4f} (p = {pv:.4f})")

# Mantel: کل سایت‌ها، 0%-N، و درون E1
def mantel_test(m1, m2, n_perm=1999, seed=42):
    n = len(m1)
    v1 = [m1[i][j] for i in range(n) for j in range(i+1, n)]
    v2 = [m2[i][j] for i in range(n) for j in range(i+1, n)]
    def corr(a, b):
        ma, mb = sum(a)/len(a), sum(b)/len(b)
        num = sum((x-ma)*(y-mb) for x, y in zip(a, b))
        da = math.sqrt(sum((x-ma)**2 for x in a))
        db = math.sqrt(sum((y-mb)**2 for y in b))
        return num / (da * db) if da > 0 and db > 0 else 0.0
    ro = corr(v1, v2)
    rng = random.Random(seed)
    idx = list(range(n)); ge = 0
    for _ in range(n_perm):
        rng.shuffle(idx)
        vp = [m2[idx[i]][idx[j]] for i in range(n) for j in range(i+1, n)]
        if corr(v1, vp) >= ro - 1e-12: ge += 1
    return ro, (ge + 1) / (n_perm + 1)

def pdist_mat(slist, seqs):
    n = len(slist)
    m = [[0.0]*n for _ in range(n)]
    for i in range(n):
        si = seqs[slist[i]]
        for j in range(i+1, n):
            sj = seqs[slist[j]]
            m[i][j] = m[j][i] = float(sum(1 for a, b in zip(si, sj) if a != b and a != "N" and b != "N"))
    return m

both_d   = [s for s in mt_dedup_no141 if s in set(cp_keep)]
both_ing = [s for s in both_d if get_group(meta_map[s]) != "Outgroup_Cuspidata"]
both_e1  = [s for s in both_ing if cp_s2h0.get(s) in ("CP_H01", "CP_H05")]

print(f"\n  Mantel Test (CP vs MT, corrected dedup, excl. IC141, 1999 perm):")
for name, slist, s_cp, s_mt in [
    ("All_Sites (incl. outgroup)", both_d,   cp_seqs, mt_seqs),
    ("All_Sites (ingroup only)  ", both_ing, cp_seqs, mt_seqs),
    ("0%-N_Sites (incl. outgroup)", both_d,   cp_0seq, mt_0seq),
    ("0%-N_Sites (ingroup only) ", both_ing, cp_0seq, mt_0seq),
    ("Within_E1 (all sites)     ", both_e1,  cp_seqs, mt_seqs),
]:
    r, p = mantel_test(pdist_mat(slist, s_cp), pdist_mat(slist, s_mt))
    print(f"    {name} (n={len(slist):3d}): r = {r:.4f} (p = {p:.4f})")

# =====================================================================
# [ITEM 2] بررسی ستون Sampling_Location ایران و AMOVA با جایگشت محل‌ها
# =====================================================================
print("\n" + "="*80)
print("=== [ITEM 2] Iranian Exact Sampling Localities & Locality-Block Permutation AMOVA ===")
ir_locs = defaultdict(Counter)
for s in iran_d:
    r = meta_map[s]
    loc = r["Sampling_Location"].strip() if r["Sampling_Location"].strip() else r["Province_or_Locality"].strip()
    ir_locs[r["Geographic_Region"]][loc] += 1

print(f"  Sampling_Location breakdown across {len(iran_d)} deduplicated Iranian samples (excl. IC141):")
for reg in sorted(ir_locs):
    print(f"    {reg:18s} ({len(ir_locs[reg]):2d} locs, n={sum(ir_locs[reg].values()):2d}): {dict(ir_locs[reg])}")

# اجرای AMOVA با جایگشت تک‌درخت در برابر جایگشت کل محل (block permutation)
regs = sorted(set(meta_map[s]["Geographic_Region"] for s in iran_d))
loc_labels = [meta_map[s]["Sampling_Location"].strip() or meta_map[s]["Province_or_Locality"].strip() for s in iran_d]
reg_labels = [meta_map[s]["Geographic_Region"] for s in iran_d]
ph_ind, pv_ind = calc_phist([mt_0seq[s] for s in iran_d], reg_labels, n_perm=1000, blocks=None)
ph_blk, pv_blk = calc_phist([mt_0seq[s] for s in iran_d], reg_labels, n_perm=1000, blocks=loc_labels)
print(f"\n  Within-Iran Global AMOVA (n={len(iran_d)}, {len(set(loc_labels))} localities):")
print(f"    Tree-level permutation:     Phi_ST = {ph_ind:.4f} (p = {pv_ind:.4f})")
print(f"    Locality-block permutation: Phi_ST = {ph_blk:.4f} (p = {pv_blk:.4f})")

pw_res = []
for i, r1 in enumerate(regs):
    for r2 in regs[i+1:]:
        sub = [s for s in iran_d if meta_map[s]["Geographic_Region"] in (r1, r2)]
        sub_r = [meta_map[s]["Geographic_Region"] for s in sub]
        sub_l = [meta_map[s]["Sampling_Location"].strip() or meta_map[s]["Province_or_Locality"].strip() for s in sub]
        ph_i, pv_i = calc_phist([mt_0seq[s] for s in sub], sub_r, n_perm=1000, blocks=None)
        ph_b, pv_b = calc_phist([mt_0seq[s] for s in sub], sub_r, n_perm=1000, blocks=sub_l)
        pw_res.append((r1, r2, len(sub), len(set(sub_l)), ph_b, pv_i, pv_b))

# تصحیح Holm-Bonferroni روی p-value جایگشت محلی
order = sorted(range(len(pw_res)), key=lambda idx: pw_res[idx][6])
holm = [0.0] * len(pw_res)
mx = 0.0
for rank, idx in enumerate(order):
    adj = min(1.0, pw_res[idx][6] * (len(pw_res) - rank))
    mx = max(mx, adj)
    holm[idx] = mx

print("  Pairwise Within-Iran AMOVA (Tree-level vs Locality-block permutation + Holm adj):")
for idx, (r1, r2, ns, nl, ph, pi, pb) in enumerate(pw_res):
    print(f"    {r1:18s} vs {r2:18s} (n={ns:2d}, locs={nl:2d}): Phi_ST={ph:.4f} | p_tree={pi:.4f} | p_loc={pb:.4f} | p_loc_Holm={holm[idx]:.4f}")

# =====================================================================
# [ITEM 3] شناسایی هر ۳۵ SNP تشخیصی ایران و BLAST هسته‌ای برای ۱۲ SNP جدید (و کل ۳۵ تا)
# =====================================================================
print("\n" + "="*80)
print("=== [ITEM 3] All Iranian Polymorphic/Diagnostic MT SNPs (35) & Nuclear BLAST Check ===")
ir_samps_all = [s for s in mt_keep if get_group(meta_map[s]) == "Iranian"]
diag23_set = {int(r["Pos"]) for r in csv.DictReader((OLD / "iran_mt_diagnostic_snps.tsv").open(), delimiter="\t")}

ir_poly = []
for j, (pos, ref, alt, gts, ads) in enumerate(mt_recs):
    ir_gt = [mt_seqs[s][j] for s in ir_samps_all if mt_seqs[s][j] != "N"]
    if len(set(ir_gt)) >= 2:
        # اجماع هر میتوتایپ ایران
        h_al = {}
        for h in ["MT_H01", "MT_H02", "MT_H03", "MT_H22"]:
            ms = [m for m in mt_h2m0[h] if get_group(meta_map[m]) == "Iranian"]
            als = [mt_seqs[m][j] for m in ms if mt_seqs[m][j] != "N"]
            h_al[h] = Counter(als).most_common(1)[0][0] if als else "N"
        # بررسی پایداری در AD>=95%
        n_miss_206 = sum(1 for s in mt_keep if mt_seqs[s][j] == "N")
        ad95_ok = 0; ad95_tot = 0
        for s in ir_samps_all:
            idx_s = mt_hdr.index(s)
            g = gts[idx_s]; ad = ads[idx_s]
            if g in ("0", "1") and ad != "." and "," in ad:
                vals = [int(x) for x in ad.split(",")[:2]]
                if sum(vals) >= 10:
                    ad95_tot += 1
                    if max(vals) / sum(vals) >= 0.95: ad95_ok += 1
        ir_poly.append((pos, ref, alt, h_al["MT_H01"], h_al["MT_H02"], h_al["MT_H03"], h_al["MT_H22"],
                        pos in diag23_set, n_miss_206, ad95_ok, ad95_tot))

print(f"  Total MT sites polymorphic within Iranian samples (frozen 473 VCF): {len(ir_poly)} (in prev 23: {sum(1 for x in ir_poly if x[7])}, NEW: {sum(1 for x in ir_poly if not x[7])})")

# پیدا کردن دیتابیس هسته‌ای olea9_nuc_db و اجرای BLAST 151bp روی هر ۳۵ جایگاه
nuc_db_candidates = list(BASE.rglob("olea9_nuc_db.nhr"))
if nuc_db_candidates:
    nuc_db = str(nuc_db_candidates[0]).replace(".nhr", "")
    # خواندن توالی MT مرجع
    mt_ref_seq = []
    in_mt = False
    for l in REF_FA.open():
        if l.startswith(">"): in_mt = ("LR743801.1" in l)
        elif in_mt: mt_ref_seq.append(l.strip())
    mt_ref_seq = "".join(mt_ref_seq)

    probes = Path("/tmp/mt_35_probes151.fa")
    with probes.open("w") as out:
        for pos, *_ in ir_poly:
            s0 = max(0, pos - 76); e0 = min(len(mt_ref_seq), pos + 75)
            qmid = pos - s0
            out.write(f">MT_{pos}_{qmid}\n{mt_ref_seq[s0:e0]}\n")

    res = subprocess.run(
        ["blastn", "-task", "megablast", "-query", str(probes), "-db", nuc_db,
         "-evalue", "1e-5", "-max_target_seqs", "5",
         "-outfmt", "6 qseqid sseqid pident length qstart qend qseq sseq bitscore"],
        capture_output=True, text=True, check=True
    )
    best_hit = {}
    for line in res.stdout.splitlines():
        qid, sid, pid, alen, qs, qe, qseq, sseq, bs = line.split("\t")
        _, pos_s, qmid_s = qid.split("_")
        pos, qmid, qs, qe, bs = int(pos_s), int(qmid_s), int(qs), int(qe), float(bs)
        if qs <= qmid <= qe:
            qp = qs; sb = "N"
            for qc, sc in zip(qseq, sseq):
                if qc != "-":
                    if qp == qmid: sb = sc.upper(); break
                    qp += 1
            if pos not in best_hit or bs > best_hit[pos][0]:
                best_hit[pos] = (bs, float(pid), int(alen), sb, sid)

    print(f"\n  Full table of ALL {len(ir_poly)} Iranian diagnostic MT SNPs (highlighting the NEW 12 sites):")
    print(f"  {'MT_Pos':9s} | {'Src':4s} | {'R/A':3s} | {'H01/02/03/22':12s} | {'N_206':5s} | {'AD95%':7s} | {'Nuc_Base':8s} | {'pid%':6s} | {'len':3s} | {'Strict?':7s} | Contig")
    out_35 = []
    n_clean_all = 0; n_clean_new = 0; n_strict_new = 0
    for pos, ref, alt, h1, h2, h3, h22, is23, nm, ok95, tot95 in ir_poly:
        src = "23" if is23 else "NEW"
        if pos in best_hit:
            _, pid, alen, nb, sid = best_hit[pos]
            m_lbl = "REF" if nb == ref else ("ALT" if nb == alt else f"OTH({nb})")
            strict = "YES" if (pid >= 95.0 and alen >= 145) else "NO"
            if not is23 and strict == "YES": n_strict_new += 1
        else:
            pid, alen, nb, sid, m_lbl, strict = 0.0, 0, "NONE", "-", "CLEAN", "NO"
            n_clean_all += 1
            if not is23: n_clean_new += 1
        pct95 = f"{ok95}/{tot95}"
        print(f"  MT_{pos:<6d} | {src:4s} | {ref}/{alt} | {h1}/{h2}/{h3}/{h22:5s}   | {nm:5d} | {pct95:7s} | {m_lbl:8s} | {pid:6.2f} | {alen:3d} | {strict:7s} | {sid}")
        out_35.append([pos, src, ref, alt, h1, h2, h3, h22, nm, ok95, tot95, nb, m_lbl, f"{pid:.2f}", alen, strict, sid])

    print(f"\n  Summary of {len(ir_poly)} sites: Total CLEAN (no nuclear hit) = {n_clean_all} (of which NEW = {n_clean_new}) | NEW strict (>=95% & >=145bp) = {n_strict_new}")
    with (FROZEN / "iran_mt_35_diagnostic_snps_nuclear_check.tsv").open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["MT_Pos", "Set", "REF", "ALT", "MT_H01", "MT_H02", "MT_H03", "MT_H22", "N_in_206", "AD95_Pass", "AD95_Tested", "Nuclear_Base", "Nuclear_Match", "BLAST_pident", "BLAST_len", "Strict_FullRead", "Nuclear_Contig"])
        w.writerows(out_35)
else:
    print("  WARNING: olea9_nuc_db.nhr not found!")

# =====================================================================
# [ITEM 4 & 5] بررسی BioSample خالی (157 نمونه) + وضعیت EU26, EU62, EU63, EU84 در ENA
# =====================================================================
print("\n" + "="*80)
print("=== [ITEM 4 & 5] Missing BioSamples Breakdown & ENA Metadata for EU26, EU62, EU63, EU84 ===")
empty_bs = Counter()
sra_missing = []
for r in meta_all:
    if not r["BioSample_or_Exp"].strip() or r["BioSample_or_Exp"].strip().upper() in ("NA", "NONE", "-"):
        empty_bs[r["Dataset_Source"] + "|" + get_group(r)] += 1
        if r["SRA_Run_Accessions"].strip() and r["SRA_Run_Accessions"].strip().upper() != "NA":
            sra_missing.append((r["Sample_ID"], r["SRA_Run_Accessions"].split(";")[0].strip()))

print(f"  Missing BioSample breakdown (total={sum(empty_bs.values())}): {dict(empty_bs)}")
print(f"  Of these, samples with SRA/ENA Run accessions that can be auto-filled via ENA API: {len(sra_missing)}")

def fetch_ena_meta(run_acc):
    url = f"https://www.ebi.ac.uk/ena/portal/api/filereport?accession={run_acc}&result=read_run&fields=run_accession,sample_accession,secondary_sample_accession,study_accession,scientific_name,sample_alias,sample_title,country,description&format=tsv"
    try:
        txt = urllib.request.urlopen(url, timeout=20).read().decode().strip().splitlines()
        if len(txt) >= 2:
            return dict(zip(txt[0].split("\t"), txt[1].split("\t")))
    except Exception as e:
        return {"error": str(e)}
    return {}

# بازیابی BioSample برای نمونه‌های SRA فاقد BioSample
filled = {}
for s, run in sra_missing:
    d = fetch_ena_meta(run)
    bs = d.get("sample_accession") or d.get("secondary_sample_accession") or ""
    if bs: filled[s] = bs
print(f"  Auto-retrieved BioSamples from ENA API: {len(filled)}/{len(sra_missing)}")
with (FROZEN / "ena_retrieved_biosamples.tsv").open("w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["Sample_ID", "First_Run", "ENA_BioSample"])
    for s, run in sra_missing:
        w.writerow([s, run, filled.get(s, "")])

# بررسی کامل متادیتای ENA برای EU26, EU62, EU63, EU84
print("\n  ENA / BioSample original metadata for EU26 (Dokkar), EU62 (Pechon), EU63 (Cuspidata), EU84 (Olea cuspidata):")
for s in ["EU26", "EU62", "EU63", "EU84"]:
    r = [x for x in meta_all if x["Sample_ID"] == s][0]
    run = r["SRA_Run_Accessions"].split(";")[0].strip()
    d = fetch_ena_meta(run)
    print(f"  -> {s} | Local: Name={r['Cultivar_or_Name']} | Status={r['Status']} | Country={r['Country']} | BioProject={r['BioProject']} | Run={run}")
    print(f"     ENA:   BioSample={d.get('sample_accession','')} | SciName={d.get('scientific_name','')} | Title={d.get('sample_title','')} | Alias={d.get('sample_alias','')} | Country={d.get('country','')}")
PYEOF

echo ""
echo "=== [ITEM 1b] pegas::amova on Corrected Deduplicated Dataset (n=185 -> excl. IC141 n=184) ==="
Rscript -e "
.libPaths(c('$RLIB', .libPaths()))
library(ape); library(pegas)
dna <- read.dna('$FROZEN/amova_mt_ingroup_dedup_v2.fasta', format='fasta')
grp <- read.delim('$FROZEN/amova_mt_ingroup_dedup_v2_groups.tsv', stringsAsFactors=FALSE)
dmat <- dist.dna(dna, model='N', pairwise.deletion=TRUE)
mg <- factor(grp\$Major_Group)
set.seed(42); r1 <- pegas::amova(dmat ~ mg, nperm=1000, is.squared=TRUE)
p1 <- r1\$varcomp['mg','sigma2'] / (r1\$varcomp['mg','sigma2'] + r1\$varcomp['Error','sigma2'])
cat(sprintf('  pegas::amova (is.squared=TRUE) Global (n=%d): Phi_ST = %.4f (p = %.4f)\n', length(mg), p1, r1\$varcomp['mg','P.value']))
"
echo "=== ALL 6 PRE-FINAL FIXES COMPLETED ==="
