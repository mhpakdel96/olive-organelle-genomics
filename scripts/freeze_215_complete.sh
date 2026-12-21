#!/bin/bash
set -euo pipefail
export PATH="/cfs/earth/scratch/xpkk/.conda/envs/olive_cp/bin:/cfs/earth/scratch/xpkk/tools/bin:$PATH"

BASE="/cfs/earth/scratch/xpkk/Olive_Organel"
OUT="$BASE/results/08_remapped_irb/final_call"
OLD_OUT="$BASE/results/07_final_216"
DELIV_OLD="$BASE/results/09_final_deliverables"
FROZEN="$BASE/results/10_frozen_215"
RLIB="$BASE/tools/R_libs"
mkdir -p "$FROZEN/trees" "$FROZEN/itol" "$FROZEN/popart" "$RLIB"

echo "=== STEP 1: Installing pegas (if needed) in $RLIB ==="
Rscript -e "
.libPaths(c('$RLIB', .libPaths()))
if (!requireNamespace('pegas', quietly=TRUE)) {
  install.packages('pegas', lib='$RLIB', repos='https://cloud.r-project.org', quiet=TRUE)
}
cat('pegas version:', as.character(packageVersion('pegas')), '\n')
"

echo ""
echo "=== STEP 2: Freezing 215-sample dataset (excl. EU103), fixed haplotype IDs, stats, Table S1, PopART & iTOL ==="
python3 - << 'PYEOF'
import csv
import gzip
import math
import random
import subprocess
from array import array
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

BASE      = Path("/cfs/earth/scratch/xpkk/Olive_Organel")
OUT       = BASE / "results/08_remapped_irb/final_call"
OLD_OUT   = BASE / "results/07_final_216"
DELIV_OLD = BASE / "results/09_final_deliverables"
FROZEN    = BASE / "results/10_frozen_215"
BAMS_DIR  = BASE / "results/08_remapped_irb/bams"
REF_FAI   = BASE / "reference/irb_masked/OE9_chl-mit_IRbMasked.fa.fai"

# 1. بارگذاری متادیتا و حذف EU103
meta_all  = list(csv.DictReader((OLD_OUT / "olive_216_metadata.tsv").open(), delimiter="\t"))
meta_215  = [r for r in meta_all if r["Sample_ID"] != "EU103"]
meta_map  = {r["Sample_ID"]: r for r in meta_215}
s215      = [r["Sample_ID"] for r in meta_215]
s215_set  = set(s215)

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
    return r["Geographic_Region"] if g == "Iranian" else g

def norm_cult(s):
    return "".join(ch for ch in s.lower() if ch.isalnum())

def dedup_list(slist):
    seen, out = set(), []
    for s in slist:
        c = norm_cult(meta_map[s]["Cultivar_or_Name"])
        if c and not c.startswith("wild") and not c.startswith("ic") and not c.startswith("ct"):
            if c in seen: continue
            seen.add(c)
        out.append(s)
    return out

# 2. فیلتر VCF به 215 نمونه (حذف EU103 و حذف سایت‌های تک‌شکل‌شده + حذف 4 چندآللی MT)
def filter_vcf_215(in_vcf, out_vcf, drop_multiallelic=False):
    raw_lines = []
    hdr_all = []
    pos_cnt = Counter()
    with gzip.open(in_vcf, "rt") as fh:
        for line in fh:
            if line.startswith("#CHROM"):
                hdr_all = line.rstrip("\n").split("\t")
                continue
            if line.startswith("#"):
                raw_lines.append(("HDR", line))
                continue
            p = line.rstrip("\n").split("\t")
            pos_cnt[int(p[1])] += 1
            raw_lines.append(("REC", p))

    samp_all = hdr_all[9:]
    keep_idx = [i for i, s in enumerate(samp_all) if s in s215_set]
    hdr_215  = [samp_all[i] for i in keep_idx]

    recs = []
    dropped_mono = 0
    dropped_multi = 0
    with gzip.open(out_vcf, "wt") as out:
        for tag, payload in raw_lines:
            if tag == "HDR":
                out.write(payload)
            else:
                break
        out.write("\t".join(hdr_all[:9] + hdr_215) + "\n")
        for tag, p in raw_lines:
            if tag != "REC": continue
            pos = int(p[1])
            if drop_multiallelic and pos_cnt[pos] > 1:
                dropped_multi += 1
                continue
            flds = [p[9 + i] for i in keep_idx]
            gts  = [f.split(":")[0] for f in flds]
            # چک چندشکل بودن در 215 نمونه
            if gts.count("0") == 0 or gts.count("1") == 0:
                dropped_mono += 1
                continue
            fmt = p[8].split(":")
            i_ad = fmt.index("AD") if "AD" in fmt else -1
            ads = [f.split(":")[i_ad] if i_ad >= 0 and i_ad < len(f.split(":")) else "." for f in flds]
            recs.append((pos, p[3], p[4], gts, ads))
            out.write("\t".join(p[:9] + flds) + "\n")
    return hdr_215, recs, dropped_mono, dropped_multi

cp_hdr, cp_recs, cp_mono, _       = filter_vcf_215(OUT / "cp_216_irb_ad90_reldp.vcf.gz", FROZEN / "cp_215_frozen.vcf.gz", drop_multiallelic=False)
mt_hdr, mt_recs, mt_mono, mt_mult = filter_vcf_215(OUT / "mt_216_irb_ad90_reldp_L12.vcf.gz", FROZEN / "mt_215_frozen_biallelic.vcf.gz", drop_multiallelic=True)

def recs_to_seqs(hdr, recs):
    seqs = {s: [] for s in hdr}
    for pos, ref, alt, gts, _ in recs:
        for s, g in zip(hdr, gts):
            seqs[s].append(ref if g == "0" else (alt if g == "1" else "N"))
    return {s: "".join(v) for s, v in seqs.items()}

cp_seqs = recs_to_seqs(cp_hdr, cp_recs)
mt_seqs = recs_to_seqs(mt_hdr, mt_recs)

# نوشتن FASTA کامل 215 نمونه (برای IQ-TREE CP و آرشیو)
def write_fa(seqs, order, path):
    with path.open("w") as fh:
        for s in order:
            fh.write(f">{s}\n{seqs[s]}\n")

write_fa(cp_seqs, cp_hdr, FROZEN / "cp_215_frozen.fasta")
write_fa(mt_seqs, mt_hdr, FROZEN / "mt_215_frozen_biallelic.fasta")

def count_parsimony_info(seqs, hdr):
    pi = sing = 0
    L = len(next(iter(seqs.values())))
    for j in range(L):
        cnt = Counter(seqs[s][j] for s in hdr if seqs[s][j] != "N")
        if sum(1 for v in cnt.values() if v >= 2) >= 2: pi += 1
        elif len(cnt) >= 2: sing += 1
    return pi, sing

cp_pi_s, cp_sing = count_parsimony_info(cp_seqs, cp_hdr)
mt_pi_s, mt_sing = count_parsimony_info(mt_seqs, mt_hdr)

print(f"=== [ITEM 1a] Frozen 215-sample SNP & Parsimony-Informative Counts ===")
print(f"  CP: {len(cp_recs)} SNPs (dropped {cp_mono} monomorphic after removing EU103) | Parsimony-informative={cp_pi_s}, Singletons={cp_sing}")
print(f"  MT: {len(mt_recs)} biallelic SNPs (dropped {mt_mult} multiallelic lines + {mt_mono} monomorphic after EU103) | Parsimony-informative={mt_pi_s}, Singletons={mt_sing}")

# 3. نمونه‌های با <=5% N و ستون‌های 0%-N و N<=1%
cp_keep = [s for s in cp_hdr if (cp_seqs[s].count("N") / len(cp_recs)) <= 0.05]
mt_keep = [s for s in mt_hdr if (mt_seqs[s].count("N") / len(mt_recs)) <= 0.05]
cp_keep_set, mt_keep_set = set(cp_keep), set(mt_keep)

cp_0cols = [j for j in range(len(cp_recs)) if all(cp_seqs[s][j] != "N" for s in cp_keep)]
cp_1cols = [j for j in range(len(cp_recs)) if (sum(1 for s in cp_keep if cp_seqs[s][j] == "N") / len(cp_keep)) <= 0.01]
mt_0cols = [j for j in range(len(mt_recs)) if all(mt_seqs[s][j] != "N" for s in mt_keep)]
mt_1cols = [j for j in range(len(mt_recs)) if (sum(1 for s in mt_keep if mt_seqs[s][j] == "N") / len(mt_keep)) <= 0.01]

print(f"  CP kept (<=5% N): {len(cp_keep)}/215 | 0%-N sites={len(cp_0cols)} | N<=1% sites={len(cp_1cols)}")
print(f"  MT kept (<=5% N): {len(mt_keep)}/215 | 0%-N sites={len(mt_0cols)} | N<=1% sites={len(mt_1cols)}")

# 4. حفظ شماره ثابت هاپلوتایپ‌ها با تطبیق روی جداول قبلی 0%-N
def load_old_s2h(path):
    m = {}
    with path.open() as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            for s in r["Samples"].split(","):
                m[s] = r["Haplotype"]
    return m

old_cp_h = load_old_s2h(DELIV_OLD / "cp_216_irb_haplotypes_0pctN.tsv")
old_mt_h = load_old_s2h(DELIV_OLD / "mt_216_irb_haplotypes_0pctN_biallelic.tsv")

def build_fixed_id_haps(org, seqs, keep_s, cols, old_map):
    hgroups = defaultdict(list)
    for s in keep_s:
        hgroups["".join(seqs[s][j] for j in cols)].append(s)
    assigned = {}
    used_ids = set()
    new_idx = 50
    for hseq, mems in sorted(hgroups.items(), key=lambda kv: -len(kv[1])):
        old_votes = Counter(old_map[m] for m in mems if m in old_map)
        if old_votes:
            hid = old_votes.most_common(1)[0][0]
            if hid in used_ids:
                hid = f"{org}_H{new_idx:02d}"; new_idx += 1
        else:
            hid = f"{org}_H{new_idx:02d}"; new_idx += 1
        used_ids.add(hid)
        assigned[hid] = (hseq, mems)
    # مرتب‌سازی بر اساس شماره H
    ordered = sorted(assigned.items(), key=lambda kv: int(kv[0].split("_H")[1]))
    s2h = {m: hid for hid, (_, mems) in ordered for m in mems}
    return ordered, s2h

cp_haps0, cp_s2h0 = build_fixed_id_haps("CP", cp_seqs, cp_keep, cp_0cols, old_cp_h)
mt_haps0, mt_s2h0 = build_fixed_id_haps("MT", mt_seqs, mt_keep, mt_0cols, old_mt_h)

print(f"\n  Frozen 0%-N haplotypes (preserving original IDs): CP={len(cp_haps0)} | MT={len(mt_haps0)} (MT_H21=EU103 removed)")
for org, hlist, out_tsv in [
    ("CP", cp_haps0, FROZEN / "cp_215_haplotypes_0pctN.tsv"),
    ("MT", mt_haps0, FROZEN / "mt_215_haplotypes_0pctN.tsv"),
]:
    grp_names = ["Iranian", "Mediterranean_Cultivated", "Mediterranean_Wild", "Outgroup_Cuspidata"]
    with out_tsv.open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["Haplotype", "Total"] + grp_names + ["Samples"])
        for hid, (_, mems) in hlist:
            cnts = Counter(get_group(meta_map[m]) for m in mems)
            w.writerow([hid, len(mems)] + [cnts[g] for g in grp_names] + [",".join(mems)])

# هاپلوتایپ‌های 1%-N برای Table S1 و Hd
def build_1pct_haps(org, seqs, keep_s, cols):
    full = defaultdict(list)
    part = []
    for s in keep_s:
        sub = "".join(seqs[s][j] for j in cols)
        if "N" not in sub: full[sub].append(s)
        else: part.append((s, sub))
    ambig = []
    for s, sub in part:
        ms = [hs for hs in full if all(a == b or a == "N" for a, b in zip(sub, hs))]
        if len(ms) == 1: full[ms[0]].append(s)
        elif len(ms) == 0: full[sub].append(s)
        else: ambig.append(s)
    ranked = sorted(full.items(), key=lambda kv: -len(kv[1]))
    s2h = {m: f"{org}_1pH{i:02d}" for i, (_, ms) in enumerate(ranked, 1) for m in ms}
    return ranked, s2h, ambig

cp_h1_list, cp_s2h1, cp_amb1 = build_1pct_haps("CP", cp_seqs, cp_keep, cp_1cols)
mt_h1_list, mt_s2h1, mt_amb1 = build_1pct_haps("MT", mt_seqs, mt_keep, mt_1cols)
print(f"  Frozen N<=1% haplotypes: CP={len(cp_h1_list)} (ambig={cp_amb1}) | MT={len(mt_h1_list)} (ambig={mt_amb1})")

# 5. طول قابل فراخوانی دقیق در سطح تک‌جایگاه روی 211 (CP) و 206 (MT) نمونه
ctg_lens = {}
for l in REF_FAI.open():
    sp = l.split("\t")
    if "LR743800.1" in sp[0]: ctg_lens["CP"] = int(sp[1])
    elif "LR743801.1" in sp[0]: ctg_lens["MT"] = int(sp[1])
cp_nonirb_len = 129916
mt_full_len   = ctg_lens["MT"]

mt_masked = bytearray(mt_full_len)
for l in (DELIV_OLD / "mt_mask_L1_L2_plus_farga596k.bed").open():
    sp = l.strip().split("\t")
    if len(sp) >= 3:
        for k in range(int(sp[1]), min(int(sp[2]), mt_full_len)): mt_masked[k] = 1
unmasked_mt_bp = mt_full_len - sum(mt_masked)

depth_rows = {}
with (OUT / "sample_depths_and_callable_216.tsv").open() as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        depth_rows[r["Sample_ID"]] = r

def scan_uncallable(args):
    s, med_cp, med_mt, do_cp, do_mt = args
    bam = BAMS_DIR / f"{s}.irb_masked.bam"
    cp_bad = bytearray(b"\x01") * cp_nonirb_len if do_cp else None
    mt_bad = bytearray(b"\x01") * mt_full_len if do_mt else None
    p = subprocess.Popen(["samtools", "depth", "-Q", "30", str(bam)], stdout=subprocess.PIPE, text=True)
    for line in p.stdout:
        ctg, ps, ds = line.split("\t")
        pos, d = int(ps), int(ds)
        if do_cp and "LR743800.1" in ctg and pos <= cp_nonirb_len:
            exp_m = (2.0 * med_cp) if (86613 <= pos <= 112354) else med_cp
            if d >= 10 and 0.3 * exp_m <= d <= 2.0 * exp_m:
                cp_bad[pos - 1] = 0
        elif do_mt and "LR743801.1" in ctg and pos <= mt_full_len:
            if d >= 10 and 0.3 * med_mt <= d <= 2.0 * med_mt:
                mt_bad[pos - 1] = 0
    p.wait()
    return cp_bad, mt_bad

tasks = [(s, float(depth_rows[s]["CP_LSC_SSC_Med"]), float(depth_rows[s]["MT_Med"]), s in cp_keep_set, s in mt_keep_set)
         for s in s215 if (s in cp_keep_set or s in mt_keep_set)]

cp_miss = array("H", [0]) * cp_nonirb_len
mt_miss = array("H", [0]) * mt_full_len
with ProcessPoolExecutor(max_workers=12) as ex:
    for cp_bad, mt_bad in ex.map(scan_uncallable, tasks):
        if cp_bad is not None:
            for i, b in enumerate(cp_bad):
                if b: cp_miss[i] += 1
        if mt_bad is not None:
            for i, b in enumerate(mt_bad):
                if b: mt_miss[i] += 1

max_cp1 = int(math.floor(0.01 * len(cp_keep)))
max_mt1 = int(math.floor(0.01 * len(mt_keep)))
L_cp0 = sum(1 for c in cp_miss if c == 0)
L_cp1 = sum(1 for c in cp_miss if c <= max_cp1)
L_mt0 = sum(1 for i, c in enumerate(mt_miss) if not mt_masked[i] and c == 0)
L_mt1 = sum(1 for i, c in enumerate(mt_miss) if not mt_masked[i] and c <= max_mt1)

print(f"\n=== [ITEM 1b] Exact Site-Level Callable Lengths (215-sample freeze) ===")
print(f"  CP (n={len(cp_keep)}): 0%-N = {L_cp0:,} bp | N<=1% (<={max_cp1} miss) = {L_cp1:,} bp")
print(f"  MT (n={len(mt_keep)}): 0%-N = {L_mt0:,} bp | N<=1% (<={max_mt1} miss) = {L_mt1:,} bp")

def calc_hd(slist, s2h):
    sub = [s for s in slist if s in s2h]
    n = len(sub)
    if n < 2: return n, len(set(s2h[s] for s in sub)), 0.0
    hc = Counter(s2h[s] for s in sub)
    hd = (n / (n - 1)) * (1.0 - sum((c / n) ** 2 for c in hc.values()))
    return n, len(hc), hd

def calc_pi(sub_seqs, cols, denom_bp):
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
    return tot / denom_bp

print("\n=== [ITEM 1c] Frozen Diversity Stats (deduplicated cultivars, exact callable denominators) ===")
for lbl, seqs, keep_s, s2h0, s2h1, c0, c1, L0, L1 in [
    ("CP", cp_seqs, cp_keep, cp_s2h0, cp_s2h1, cp_0cols, cp_1cols, L_cp0, L_cp1),
    ("MT", mt_seqs, mt_keep, mt_s2h0, mt_s2h1, mt_0cols, mt_1cols, L_mt0, L_mt1),
]:
    dk = dedup_list(keep_s)
    print(f"\n  --- {lbl} ---")
    print(f"  {'Group':25s} | {'n0':3s} | {'H0':2s} | {'Hd(0%-N)':8s} | {'pi(0%-N)':12s} | {'n1':3s} | {'H1':2s} | {'Hd(1%-N)':8s} | {'pi(1%-N)':12s}")
    for gl in ["All_Ingroup", "Iranian", "Mediterranean_Cultivated", "Mediterranean_Wild"]:
        sub = [s for s in dk if (get_group(meta_map[s]) != "Outgroup_Cuspidata" if gl == "All_Ingroup" else get_group(meta_map[s]) == gl)]
        n0, h0, hd0 = calc_hd(sub, s2h0)
        n1, h1, hd1 = calc_hd(sub, s2h1)
        p0 = calc_pi([seqs[s] for s in sub], c0, L0)
        p1 = calc_pi([seqs[s] for s in sub], c1, L1)
        print(f"  {gl:25s} | {n0:3d} | {h0:2d} | {hd0:8.4f} | {p0:12.6e} | {n1:3d} | {h1:2d} | {hd1:8.4f} | {p1:12.6e}")

# 6. AMOVA (Python) و خروجی برای pegas::amova (بدون ارقام تکراری و بدون IC141) + Mantel CP vs MT
mt_0seq = {s: "".join(mt_seqs[s][j] for j in mt_0cols) for s in mt_keep}
mt_dedup_no141 = [s for s in dedup_list(mt_keep) if s != "IC141"]
ing_d  = [s for s in mt_dedup_no141 if get_group(meta_map[s]) != "Outgroup_Cuspidata"]
iran_d = [s for s in mt_dedup_no141 if get_group(meta_map[s]) == "Iranian"]

# ذخیره فایل FASTA و متادیتا برای اجرای مستقیم pegas::amova در R
write_fa(mt_0seq, ing_d, FROZEN / "amova_mt_ingroup_dedup_no141.fasta")
with (FROZEN / "amova_mt_ingroup_dedup_no141_groups.tsv").open("w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["Sample_ID", "Major_Group", "Iran_Region"])
    for s in ing_d:
        w.writerow([s, get_group(meta_map[s]), meta_map[s]["Geographic_Region"]])

def calc_phist(seqs_sub, labels, n_perm=1000, seed=42):
    n = len(seqs_sub)
    dmat = [[0.0]*n for _ in range(n)]
    for i in range(n):
        si = seqs_sub[i]
        for j in range(i+1, n):
            sj = seqs_sub[j]
            d = sum(1 for a, b in zip(si, sj) if a != b)
            dmat[i][j] = dmat[j][i] = float(d)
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
    perm_l = list(labels)
    ge = 0
    for _ in range(n_perm):
        rng.shuffle(perm_l)
        if phi(perm_l) >= obs - 1e-12: ge += 1
    return obs, (ge + 1) / (n_perm + 1)

print("\n=== [ITEM 1d] Frozen AMOVA (Python, 215-freeze, dedup, excl. IC141, 1000 perm) ===")
amova_out = []
ph, pv = calc_phist([mt_0seq[s] for s in ing_d], [get_group(meta_map[s]) for s in ing_d])
print(f"  Global (Iran vs Med_C vs Med_W, n={len(ing_d)}): Phi_ST = {ph:.4f} (p = {pv:.4f})")
amova_out.append(("Global_3Groups", "Iran_vs_MedC_vs_MedW", len(ing_d), f"{ph:.4f}", f"{pv:.4f}"))
for g1, g2 in [("Iranian", "Mediterranean_Cultivated"), ("Iranian", "Mediterranean_Wild"), ("Mediterranean_Cultivated", "Mediterranean_Wild")]:
    sub = [s for s in ing_d if get_group(meta_map[s]) in (g1, g2)]
    ph, pv = calc_phist([mt_0seq[s] for s in sub], [get_group(meta_map[s]) for s in sub])
    print(f"  Pairwise {g1:24s} vs {g2:24s} (n={len(sub):3d}): Phi_ST = {ph:.4f} (p = {pv:.4f})")
    amova_out.append(("Pairwise_Major", f"{g1}_vs_{g2}", len(sub), f"{ph:.4f}", f"{pv:.4f}"))

regs = sorted(set(meta_map[s]["Geographic_Region"] for s in iran_d))
ph, pv = calc_phist([mt_0seq[s] for s in iran_d], [meta_map[s]["Geographic_Region"] for s in iran_d])
print(f"  Within-Iran (4 regions, n={len(iran_d)}): Phi_ST = {ph:.4f} (p = {pv:.4f})")
amova_out.append(("Within_Iran", "4_Iranian_Regions", len(iran_d), f"{ph:.4f}", f"{pv:.4f}"))
for i, r1 in enumerate(regs):
    for r2 in regs[i+1:]:
        sub = [s for s in iran_d if meta_map[s]["Geographic_Region"] in (r1, r2)]
        ph, pv = calc_phist([mt_0seq[s] for s in sub], [meta_map[s]["Geographic_Region"] for s in sub])
        print(f"  Pairwise {r1:18s} vs {r2:18s} (n={len(sub):2d}): Phi_ST = {ph:.4f} (p = {pv:.4f})")
        amova_out.append(("Pairwise_Iran", f"{r1}_vs_{r2}", len(sub), f"{ph:.4f}", f"{pv:.4f}"))

with (FROZEN / "amova_phist_mt_215_dedup_noIC141.tsv").open("w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["Analysis", "Comparison", "N_Samples", "Phi_ST", "P_value_1000perm"])
    w.writerows(amova_out)

# Mantel CP vs MT (215 freeze)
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

both_d   = [s for s in mt_dedup_no141 if s in cp_keep_set]
both_ing = [s for s in both_d if get_group(meta_map[s]) != "Outgroup_Cuspidata"]
r_all, p_all = mantel_test(pdist_mat(both_d, cp_seqs),   pdist_mat(both_d, mt_seqs))
r_ing, p_ing = mantel_test(pdist_mat(both_ing, cp_seqs), pdist_mat(both_ing, mt_seqs))
print(f"\n=== [ITEM 1e] Frozen Mantel Test (CP vs MT, dedup, excl. IC141, 1999 perm) ===")
print(f"  All (incl. outgroup, n={len(both_d)}): r = {r_all:.4f} (p = {p_all:.4f})")
print(f"  Ingroup only        (n={len(both_ing)}): r = {r_ing:.4f} (p = {p_ing:.4f})")

# 7. [ITEM 4] بررسی آیا MT_H08 در حالت N<=1% و AD>=95% هم نزدیک‌ترین خویشاوند میتوتایپ‌های ایران می‌ماند؟
print("\n=== [ITEM 4] Closest Non-Iranian Relative under N<=1% & AD>=95% ===")
# ساخت توالی AD>=95% از روی AD موجود در mt_recs
mt_ad95_seqs = {s: [] for s in mt_hdr}
for pos, ref, alt, gts, ads in mt_recs:
    for s, g, ad in zip(mt_hdr, gts, ads):
        if g not in ("0", "1") or ad == "." or "," not in ad:
            mt_ad95_seqs[s].append("N"); continue
        a0, a1 = map(int, ad.split(",")[:2])
        tot = a0 + a1
        if tot < 10:
            mt_ad95_seqs[s].append("N"); continue
        if g == "0" and (a0 / tot) >= 0.95: mt_ad95_seqs[s].append(ref)
        elif g == "1" and (a1 / tot) >= 0.95: mt_ad95_seqs[s].append(alt)
        else: mt_ad95_seqs[s].append("N")
mt_ad95_seqs = {s: "".join(v) for s, v in mt_ad95_seqs.items()}

# اجماع هر یک از 22 میتوتایپ در حالت N<=1% (با AD90) و در حالت AD>=95% (روی سایت‌های N<=1% در AD95)
mt_ad95_1cols = [j for j in range(len(mt_recs)) if (sum(1 for s in mt_keep if mt_ad95_seqs[s][j] == "N") / len(mt_keep)) <= 0.01]

def hap_consensus(seqs, hlist, cols):
    cons = {}
    for hid, (_, mems) in hlist:
        out = []
        for j in cols:
            als = [seqs[m][j] for m in mems if seqs[m][j] != "N"]
            out.append(Counter(als).most_common(1)[0][0] if als else "N")
        cons[hid] = "".join(out)
    return cons

for mode, sqs, cols in [
    (f"N<=1% & AD>=90% ({len(mt_1cols)} sites)", mt_seqs, mt_1cols),
    (f"N<=1% & AD>=95% ({len(mt_ad95_1cols)} sites)", mt_ad95_seqs, mt_ad95_1cols),
]:
    cons = hap_consensus(sqs, mt_haps0, cols)
    non_ir = [hid for hid, (_, ms) in mt_haps0 if any(get_group(meta_map[m]) != "Iranian" for m in ms)]
    print(f"  Mode: {mode}")
    for ih in ["MT_H02", "MT_H03", "MT_H22"]:
        dists = []
        for nh in non_ir:
            if nh == ih: continue
            d = sum(1 for a, b in zip(cons[ih], cons[nh]) if a != b and a != "N" and b != "N")
            dists.append((d, nh))
        dists.sort()
        top3 = ", ".join(f"{nh}({d})" for d, nh in dists[:4])
        print(f"    {ih} closest non-Iranian: {top3}")

# 8. [ITEM 6] تولید Table S1 (215 نمونه)
print("\n=== [ITEM 6] Generating Table_S1_215_samples.tsv ===")
cp_lin_map = {
    "CP_H01": "E1", "CP_H05": "E1",
    "CP_H02": "E2", "CP_H04": "E2", "CP_H07": "E2", "CP_H09": "E2",
    "CP_H03": "E3", "CP_H06": "E3", "CP_H08": "E3",
    "CP_H10": "guanchica/maroccana-like", "CP_H11": "guanchica/maroccana-like",
    "CP_H12": "cuspidata", "CP_H13": "cuspidata", "CP_H14": "cuspidata",
}
with (FROZEN / "Table_S1_215_samples.tsv").open("w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow([
        "Sample_ID", "Cultivar_or_Name", "Group", "Country", "Geographic_Region",
        "Province_or_Locality", "BioProject", "BioSample_or_Exp", "SRA_Run_Accessions",
        "CP_Median_Depth_LSC_SSC", "CP_IRa_Depth_Ratio", "MT_Median_Depth",
        "CP_Pct_N", "MT_Pct_N", "CP_Haplotype_0pctN", "CP_Lineage",
        "CP_Haplotype_1pctN", "MT_Haplotype_0pctN", "MT_Haplotype_1pctN"
    ])
    for r in meta_215:
        s = r["Sample_ID"]
        dr = depth_rows[s]
        cp_pn = cp_seqs[s].count("N") / len(cp_recs) * 100
        mt_pn = mt_seqs[s].count("N") / len(mt_recs) * 100
        cph0  = cp_s2h0.get(s, "Dropped(>5%N)")
        w.writerow([
            s, r["Cultivar_or_Name"], get_group(r), r["Country"], r["Geographic_Region"],
            r["Province_or_Locality"], r["BioProject"], r["BioSample_or_Exp"], r["SRA_Run_Accessions"],
            dr["CP_LSC_SSC_Med"], dr["IRa_Ratio"], dr["MT_Med"],
            f"{cp_pn:.2f}", f"{mt_pn:.2f}", cph0, cp_lin_map.get(cph0, "NA"),
            cp_s2h1.get(s, "Ambiguous/Dropped"), mt_s2h0.get(s, "Dropped(>5%N)"), mt_s2h1.get(s, "Ambiguous/Dropped")
        ])
print(f"  Wrote {FROZEN / 'Table_S1_215_samples.tsv'} (215 rows)")

# 9. [ITEM 7] ساخت فایل‌های نهایی PopART NEXUS (215 نمونه) + FASTA 22 میتوتایپ + انوتاسیون‌های iTOL
def write_popart(org, hlist, out_nex):
    traits = ["Iran_North", "Iran_West", "Iran_Center_South", "Iran_Southwest",
              "Mediterranean_Cultivated", "Mediterranean_Wild", "Outgroup_Cuspidata"]
    nchar = len(hlist[0][1][0])
    with out_nex.open("w") as fh:
        fh.write("#NEXUS\n\nBEGIN DATA;\n")
        fh.write(f"DIMENSIONS NTAX={len(hlist)} NCHAR={nchar};\n")
        fh.write("FORMAT DATATYPE=DNA MISSING=? GAP=-;\nMATRIX\n")
        for hid, (hseq, _) in hlist:
            fh.write(f"{hid}  {hseq}\n")
        fh.write(";\nEND;\n\nBEGIN TRAITS;\n")
        fh.write(f"Dimensions NTRAITS={len(traits)};\n")
        fh.write("Format labels=yes missing=? separator=Comma;\n")
        fh.write("TraitLabels " + " ".join(traits) + ";\nMatrix\n")
        for hid, (_, mems) in hlist:
            cnts = Counter(get_trait(meta_map[m]) for m in mems)
            fh.write(f"{hid} " + ",".join(str(cnts[t]) for t in traits) + "\n")
        fh.write(";\nEND;\n")

write_popart("CP", cp_haps0, FROZEN / "popart/cp_215_popart.nex")
write_popart("MT", mt_haps0, FROZEN / "popart/mt_215_popart.nex")

# FASTA برای درخت 22 میتوتایپ یکتا
with (FROZEN / "trees/mt_22_haplotypes_0pctN.fasta").open("w") as fh:
    for hid, (hseq, _) in mt_haps0:
        fh.write(f">{hid}\n{hseq}\n")

# فایل‌های رنگ‌بندی iTOL برای درخت CP (215 نمونه: تبار + منطقه) و درخت 22 میتوتایپ MT (تبار + فراوانی منطقه‌ای)
lin_colors = {
    "E1": "#1b9e77",
    "E2": "#d95f02",
    "E3": "#7570b3",
    "guanchica/maroccana-like": "#e7298a",
    "cuspidata": "#666666",
    "NA": "#cccccc",
}
reg_colors = {
    "Iran_North": "#0072B2",
    "Iran_West": "#D55E00",
    "Iran_Center_South": "#E69F00",
    "Iran_Southwest": "#CC79A7",
    "Mediterranean_Cultivated": "#009E73",
    "Mediterranean_Wild": "#56B4E9",
    "Outgroup_Cuspidata": "#444444",
}

# iTOL 1: CP 215-sample Lineage colorstrip
with (FROZEN / "itol/itol_cp215_lineage_strip.txt").open("w") as fh:
    fh.write("DATASET_COLORSTRIP\nSEPARATOR TAB\nDATASET_LABEL\tCP_Lineage\nCOLOR\t#1b9e77\n")
    fh.write("LEGEND_TITLE\tPlastome Lineage\n")
    ks = ["E1", "E2", "E3", "guanchica/maroccana-like", "cuspidata"]
    fh.write("LEGEND_SHAPES\t" + "\t".join(["1"]*len(ks)) + "\n")
    fh.write("LEGEND_COLORS\t" + "\t".join(lin_colors[k] for k in ks) + "\n")
    fh.write("LEGEND_LABELS\t" + "\t".join(ks) + "\nDATA\n")
    for s in s215:
        lin = cp_lin_map.get(cp_s2h0.get(s, ""), "NA")
        fh.write(f"{s}\t{lin_colors[lin]}\t{lin}\n")

# iTOL 2: CP 215-sample Geographic Region colorstrip
with (FROZEN / "itol/itol_cp215_region_strip.txt").open("w") as fh:
    fh.write("DATASET_COLORSTRIP\nSEPARATOR TAB\nDATASET_LABEL\tGeographic_Region\nCOLOR\t#0072B2\n")
    fh.write("LEGEND_TITLE\tGeographic Region\n")
    ks = list(reg_colors.keys())
    fh.write("LEGEND_SHAPES\t" + "\t".join(["1"]*len(ks)) + "\n")
    fh.write("LEGEND_COLORS\t" + "\t".join(reg_colors[k] for k in ks) + "\n")
    fh.write("LEGEND_LABELS\t" + "\t".join(ks) + "\nDATA\n")
    for s in s215:
        tr = get_trait(meta_map[s])
        fh.write(f"{s}\t{reg_colors[tr]}\t{tr}\n")

# iTOL 3: MT 22-mitotype Lineage colorstrip (بر اساس کلروتایپ غالب اعضای هر میتوتایپ)
with (FROZEN / "itol/itol_mt22_lineage_strip.txt").open("w") as fh:
    fh.write("DATASET_COLORSTRIP\nSEPARATOR TAB\nDATASET_LABEL\tAssociated_CP_Lineage\nCOLOR\t#1b9e77\n")
    fh.write("LEGEND_TITLE\tAssociated CP Lineage\n")
    ks = ["E1", "E2", "E3", "guanchica/maroccana-like", "cuspidata"]
    fh.write("LEGEND_SHAPES\t" + "\t".join(["1"]*len(ks)) + "\n")
    fh.write("LEGEND_COLORS\t" + "\t".join(lin_colors[k] for k in ks) + "\n")
    fh.write("LEGEND_LABELS\t" + "\t".join(ks) + "\nDATA\n")
    for hid, (_, mems) in mt_haps0:
        lins = [cp_lin_map[cp_s2h0[m]] for m in mems if m in cp_s2h0]
        dom = Counter(lins).most_common(1)[0][0] if lins else "NA"
        fh.write(f"{hid}\t{lin_colors[dom]}\t{dom}\n")

# iTOL 4: MT 22-mitotype Multibar (توزیع منطقه‌ای تعداد نمونه‌های هر میتوتایپ)
with (FROZEN / "itol/itol_mt22_region_multibar.txt").open("w") as fh:
    ks = list(reg_colors.keys())
    fh.write("DATASET_MULTIBAR\nSEPARATOR TAB\nDATASET_LABEL\tRegional_Sample_Counts\nCOLOR\t#0072B2\n")
    fh.write("FIELD_COLORS\t" + "\t".join(reg_colors[k] for k in ks) + "\n")
    fh.write("FIELD_LABELS\t" + "\t".join(ks) + "\n")
    fh.write("LEGEND_TITLE\tGeographic Region\n")
    fh.write("LEGEND_SHAPES\t" + "\t".join(["1"]*len(ks)) + "\n")
    fh.write("LEGEND_COLORS\t" + "\t".join(reg_colors[k] for k in ks) + "\n")
    fh.write("LEGEND_LABELS\t" + "\t".join(ks) + "\nDATA\n")
    for hid, (_, mems) in mt_haps0:
        cnts = Counter(get_trait(meta_map[m]) for m in mems)
        fh.write(f"{hid}\t" + "\t".join(str(cnts[k]) for k in ks) + "\n")
PYEOF

echo ""
echo "=== STEP 3: [ITEM 2] Cross-checking AMOVA with R pegas::amova ==="
Rscript -e "
.libPaths(c('$RLIB', .libPaths()))
library(ape)
library(pegas)

dna <- read.dna('$FROZEN/amova_mt_ingroup_dedup_no141.fasta', format='fasta')
grp <- read.delim('$FROZEN/amova_mt_ingroup_dedup_no141_groups.tsv', stringsAsFactors=FALSE)
stopifnot(all(rownames(dna) == grp\$Sample_ID))

# فاصله خام (تعداد تفاوت SNP) دقیقاً مطابق Excoffier et al. 1992
dmat <- dist.dna(dna, model='N', pairwise.deletion=TRUE)

# 1. Global AMOVA (Iran vs Med_C vs Med_W)
mg <- factor(grp\$Major_Group)
set.seed(42)
res_g <- pegas::amova(dmat ~ mg, nperm=1000)
va_g <- res_g\$varcomp['mg', 'sigma2']
vb_g <- res_g\$varcomp['Error', 'sigma2']
phi_g <- va_g / (va_g + vb_g)
cat(sprintf('pegas::amova Global (n=%d): Phi_ST = %.4f (p = %.4f)\n', length(mg), phi_g, res_g\$varcomp['mg', 'P.value']))

# 2. Within-Iran AMOVA (4 regions)
idx_ir <- which(grp\$Major_Group == 'Iranian')
d_ir <- as.dist(as.matrix(dmat)[idx_ir, idx_ir])
rg <- factor(grp\$Iran_Region[idx_ir])
set.seed(42)
res_ir <- pegas::amova(d_ir ~ rg, nperm=1000)
va_ir <- res_ir\$varcomp['rg', 'sigma2']
vb_ir <- res_ir\$varcomp['Error', 'sigma2']
phi_ir <- va_ir / (va_ir + vb_ir)
cat(sprintf('pegas::amova Within-Iran (n=%d): Phi_ST = %.4f (p = %.4f)\n', length(rg), phi_ir, res_ir\$varcomp['rg', 'P.value']))
"

echo ""
echo "=== STEP 4: Running Final Frozen IQ-TREE Phylogenies (CP 215 samples & MT 22 unique mitotypes -b 1000) in parallel ==="
iqtree3 -s "$FROZEN/cp_215_frozen.fasta" \
  -pre "$FROZEN/trees/cp_215_frozen" \
  -m MFP+ASC -B 1000 -nm 5000 -alrt 1000 -o IC150b \
  -nt AUTO -ntmax 4 --redo > "$FROZEN/trees/cp_215.stdout" 2>&1 &
PID_CP=$!

iqtree3 -s "$FROZEN/trees/mt_22_haplotypes_0pctN.fasta" \
  -pre "$FROZEN/trees/mt_22_haplotypes_stdboot" \
  -m MFP+ASC -b 1000 -o MT_H23 \
  -nt AUTO -ntmax 4 --redo > "$FROZEN/trees/mt_22.stdout" 2>&1 &
PID_MT=$!

wait $PID_CP
wait $PID_MT

echo ""
echo "=== STEP 5: Final Trees Summary & [ITEM 3] MT_H03 Placement + Bootstrap Support ==="
echo "--- CP 215-sample tree ---"
grep -E "Best-fit model:|Bootstrap correlation|WARNING: bootstrap|TREE SEARCH COMPLETED|BEST SCORE FOUND" "$FROZEN/trees/cp_215_frozen.log" | tail -n 8

echo "--- MT 22-mitotype standard bootstrap tree (-b 1000) ---"
grep -E "Best-fit model:" "$FROZEN/trees/mt_22_haplotypes_stdboot.log" | head -n 2
grep -E "BEST SCORE FOUND" "$FROZEN/trees/mt_22_haplotypes_stdboot.log" | head -n 1
echo "Newick tree (mt_22_haplotypes_stdboot.treefile):"
cat "$FROZEN/trees/mt_22_haplotypes_stdboot.treefile"
echo ""

echo "=== Frozen Deliverables List ($FROZEN) ==="
find "$FROZEN" -maxdepth 2 -type f | sort
echo "=== FREEZE 215 COMPLETE ==="
