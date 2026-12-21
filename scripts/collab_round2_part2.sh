#!/bin/bash
set -euo pipefail
export PATH="/cfs/earth/scratch/xpkk/.conda/envs/olive_cp/bin:$PATH"

BASE="/cfs/earth/scratch/xpkk/Olive_Organel"
OUT="$BASE/results/08_remapped_irb/final_call"
OLD_OUT="$BASE/results/07_final_216"
DELIV="$BASE/results/09_final_deliverables"

echo "=== [ITEM 8b] Remaining fastp settings (process_eu_sample.slurm & any Iran scripts) ==="
sed -n '60,72p' "$BASE/scripts/01_download_mapping/process_eu_sample.slurm" 2>/dev/null || true

python3 - << 'PYEOF'
import csv
import gzip
import json
import math
import random
import re
import subprocess
import time
import urllib.parse
import urllib.request
from array import array
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

BASE     = Path("/cfs/earth/scratch/xpkk/Olive_Organel")
OUT      = BASE / "results/08_remapped_irb/final_call"
OLD_OUT  = BASE / "results/07_final_216"
DELIV    = BASE / "results/09_final_deliverables"
BAMS_DIR = BASE / "results/08_remapped_irb/bams"
REF_FAI  = BASE / "reference/irb_masked/OE9_chl-mit_IRbMasked.fa.fai"
REF_FA   = BASE / "reference/irb_masked/OE9_chl-mit_IRbMasked.fa"

meta_rows = list(csv.DictReader((OLD_OUT / "olive_216_metadata.tsv").open(), delimiter="\t"))
meta_map  = {r["Sample_ID"]: r for r in meta_rows}
samples   = [r["Sample_ID"] for r in meta_rows]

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

def load_vcf(vcf_gz):
    records, hdr = [], []
    with gzip.open(vcf_gz, "rt") as fh:
        for line in fh:
            if line.startswith("#CHROM"):
                hdr = line.rstrip("\n").split("\t")[9:]
                continue
            if line.startswith("#"): continue
            p = line.rstrip("\n").split("\t")
            pos, ref, alt = int(p[1]), p[3], p[4]
            fmt = p[8].split(":")
            i_ad = fmt.index("AD") if "AD" in fmt else -1
            gts, ads = [], []
            for f in p[9:]:
                sp = f.split(":")
                gts.append(sp[0])
                ads.append(sp[i_ad] if i_ad >= 0 and i_ad < len(sp) else ".")
            records.append((pos, ref, alt, gts, ads))
    return hdr, records

def recs_to_seqs(hdr, recs):
    seqs = {s: [] for s in hdr}
    for pos, ref, alt, gts, _ in recs:
        for s, g in zip(hdr, gts):
            seqs[s].append(ref if g == "0" else (alt if g == "1" else "N"))
    return {s: "".join(v) for s, v in seqs.items()}

cp_hdr, cp_recs = load_vcf(OUT / "cp_216_irb_ad90_reldp.vcf.gz")
mt_hdr, mt_recs = load_vcf(OUT / "mt_216_irb_ad90_reldp_L12.vcf.gz")
mt_pos_cnt = Counter(r[0] for r in mt_recs)
mt_recs_bi = [r for r in mt_recs if mt_pos_cnt[r[0]] == 1]

cp_seqs = recs_to_seqs(cp_hdr, cp_recs)
mt_seqs = recs_to_seqs(mt_hdr, mt_recs_bi)

cp_keep = [s for s in cp_hdr if (cp_seqs[s].count("N") / len(cp_recs)) <= 0.05]
mt_keep = [s for s in mt_hdr if (mt_seqs[s].count("N") / len(mt_recs_bi)) <= 0.05]
cp_keep_set, mt_keep_set = set(cp_keep), set(mt_keep)

cp_0cols = [j for j in range(len(cp_recs))    if all(cp_seqs[s][j] != "N" for s in cp_keep)]
cp_1cols = [j for j in range(len(cp_recs))    if (sum(1 for s in cp_keep if cp_seqs[s][j] == "N") / len(cp_keep)) <= 0.01]
mt_0cols = [j for j in range(len(mt_recs_bi)) if all(mt_seqs[s][j] != "N" for s in mt_keep)]
mt_1cols = [j for j in range(len(mt_recs_bi)) if (sum(1 for s in mt_keep if mt_seqs[s][j] == "N") / len(mt_keep)) <= 0.01]

# =====================================================================
# [ITEM 1b] جستجو و دانلود Gué de Constantine 20 (Besnard 2011) و مقایسه با 14 کلروتایپ
# =====================================================================
print("\n" + "="*85)
print("=== [ITEM 1b] Fetching Gue de Constantine 20 (Besnard 2011) & Diffs vs 14 CP Haplotypes ===")
ref_dir = OLD_OUT / "cp_lineage_ref"
q = 'Besnard[Author] AND 2011[PDAT] AND Olea[Organism] AND chloroplast[Title]'
url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=nuccore&retmode=json&retmax=20&term=" + urllib.parse.quote(q)
js = json.loads(urllib.request.urlopen(url, timeout=25).read().decode())
ids = js.get("esearchresult", {}).get("idlist", [])
gue_path = None
if ids:
    surl = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=nuccore&retmode=json&id={','.join(ids)}"
    sjs = json.loads(urllib.request.urlopen(surl, timeout=25).read().decode())
    for uid in ids:
        info = sjs["result"][uid]
        title = info.get("title", "")
        acc   = info.get("accessionversion", uid)
        if "constantine" in title.lower() or "algeria" in title.lower() or "gue" in title.lower():
            print(f"  Found Besnard 2011 E3 ref: {acc} | {title}")
            furl = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id={acc}&rettype=fasta&retmode=text"
            gue_path = ref_dir / f"E3_GueConstantine20_{acc.split('.')[0]}.fa"
            gue_path.write_text(urllib.request.urlopen(furl, timeout=30).read().decode())
            break
    if not gue_path:
        print("  Besnard 2011 chloroplast titles on NCBI:")
        for uid in ids:
            print(f"    {sjs['result'][uid].get('accessionversion')}: {sjs['result'][uid].get('title')}")

if gue_path and gue_path.exists():
    probes_cp = ref_dir / "cp_161_probes_v2.fa"
    res = subprocess.run(
        ["blastn", "-task", "blastn", "-word_size", "11",
         "-query", str(probes_cp), "-subject", str(gue_path),
         "-outfmt", "6 qseqid pident length qstart qend qseq sseq bitscore"],
        capture_output=True, text=True, check=True
    )
    best = {}
    for line in res.stdout.splitlines():
        qid, pid, alen, qs, qe, qseq, sseq, bs = line.split("\t")
        idx_s, pos_s, qmid_s = qid[1:].split("_")
        idx, qmid, qs, qe, bs = int(idx_s), int(qmid_s), int(qs), int(qe), float(bs)
        if qs <= qmid <= qe:
            qp = qs; sb = "N"
            for qc, sc in zip(qseq, sseq):
                if qc != "-":
                    if qp == qmid: sb = sc.upper(); break
                    qp += 1
            if idx not in best or bs > best[idx][0]:
                best[idx] = (bs, sb)
    gue_seq = "".join(best[i][1] if i in best else "N" for i in range(len(cp_0cols)))
    # مقایسه با 14 کلروتایپ
    hgroups = defaultdict(list)
    for s in cp_keep: hgroups["".join(cp_seqs[s][j] for j in cp_0cols)].append(s)
    ranked = sorted(hgroups.items(), key=lambda kv: -len(kv[1]))
    print("  Diffs vs E3_GueConstantine20:")
    for idx, (hseq, mems) in enumerate(ranked, 1):
        d = sum(1 for a, b in zip(hseq, gue_seq) if a != b and a != "N" and b != "N")
        c = sum(1 for a, b in zip(hseq, gue_seq) if a != "N" and b != "N")
        print(f"    CP_H{idx:02d} (n={len(mems):3d}): {d:2d}/{c}")

# =====================================================================
# [ITEM 4] طول قابل فراخوانی دقیق با معیار N<=1% و 0%-N + بازمحاسبه pi + آنالیز 74 سایت MT
# =====================================================================
print("\n" + "="*85)
print("=== [ITEM 4] Exact Site-Level Callable Length (0%-N & N<=1%), pi (N<=1%), & 74 MT Sites (1%<N<=10%) ===")

ctg_lens = {}
for l in REF_FAI.open():
    sp = l.split("\t")
    if "LR743800.1" in sp[0]: ctg_lens["CP"] = int(sp[1])
    elif "LR743801.1" in sp[0]: ctg_lens["MT"] = int(sp[1])
cp_nonirb_len = 129916
mt_full_len   = ctg_lens["MT"]

mt_masked = bytearray(mt_full_len)
for l in (DELIV / "mt_mask_L1_L2_plus_farga596k.bed").open():
    sp = l.strip().split("\t")
    if len(sp) >= 3:
        for k in range(int(sp[1]), min(int(sp[2]), mt_full_len)): mt_masked[k] = 1
unmasked_mt_bp = mt_full_len - sum(mt_masked)

# خواندن خودکار نام ستون‌های فایل عمق
with (OUT / "sample_depths_and_callable_216.tsv").open() as fh:
    rd = csv.DictReader(fh, delimiter="\t")
    fnames = rd.fieldnames
    print(f"  Depth TSV columns: {fnames}")
    col_s  = fnames[0]
    col_cp = [c for c in fnames if "lsc" in c.lower() or ("cp" in c.lower() and "med" in c.lower())][0]
    col_mt = [c for c in fnames if "mt" in c.lower() and "med" in c.lower()][0]
    depth_map = {r[col_s]: (float(r[col_cp]), float(r[col_mt])) for r in rd}

def scan_uncallable(args):
    s, med_cp, med_mt, do_cp, do_mt = args
    bam = BAMS_DIR / f"{s}.irb_masked.bam"
    cp_bad = bytearray(b"\x01") * cp_nonirb_len if do_cp else None
    mt_bad = bytearray(b"\x01") * mt_full_len if do_mt else None
    p = subprocess.Popen(["samtools", "depth", "-Q", "30", str(bam)], stdout=subprocess.PIPE, text=True)
    for line in p.stdout:
        ctg, ps, ds = line.split("\t")
        pos, d = int(ps), int(ds)
        if do_cp and "LR743800.1" in ctg:
            if pos <= cp_nonirb_len:
                exp_m = (2.0 * med_cp) if (86613 <= pos <= 112354) else med_cp
                if d >= 10 and 0.3 * exp_m <= d <= 2.0 * exp_m:
                    cp_bad[pos - 1] = 0
        elif do_mt and "LR743801.1" in ctg:
            if pos <= mt_full_len:
                if d >= 10 and 0.3 * med_mt <= d <= 2.0 * med_mt:
                    mt_bad[pos - 1] = 0
    p.wait()
    return cp_bad, mt_bad

tasks = [(s, depth_map[s][0], depth_map[s][1], s in cp_keep_set, s in mt_keep_set)
         for s in samples if (s in cp_keep_set or s in mt_keep_set)]

cp_miss_cnt = array("H", [0]) * cp_nonirb_len
mt_miss_cnt = array("H", [0]) * mt_full_len

with ProcessPoolExecutor(max_workers=12) as ex:
    for cp_bad, mt_bad in ex.map(scan_uncallable, tasks):
        if cp_bad is not None:
            for i, b in enumerate(cp_bad):
                if b: cp_miss_cnt[i] += 1
        if mt_bad is not None:
            for i, b in enumerate(mt_bad):
                if b: mt_miss_cnt[i] += 1

max_cp_1pct = int(math.floor(0.01 * len(cp_keep)))
max_mt_1pct = int(math.floor(0.01 * len(mt_keep)))

L_cp_0 = sum(1 for c in cp_miss_cnt if c == 0)
L_cp_1 = sum(1 for c in cp_miss_cnt if c <= max_cp_1pct)
L_mt_0 = sum(1 for i, c in enumerate(mt_miss_cnt) if not mt_masked[i] and c == 0)
L_mt_1 = sum(1 for i, c in enumerate(mt_miss_cnt) if not mt_masked[i] and c <= max_mt_1pct)

print(f"\n  Exact site-level callable genome lengths:")
print(f"    CP (of {cp_nonirb_len:,} bp, n={len(cp_keep)}): 0%-N = {L_cp_0:,} bp | N<=1% (<={max_cp_1pct} miss) = {L_cp_1:,} bp")
print(f"    MT (of {unmasked_mt_bp:,} unmasked bp, n={len(mt_keep)}): 0%-N = {L_mt_0:,} bp | N<=1% (<={max_mt_1pct} miss) = {L_mt_1:,} bp")

def calc_pi_exact(sub_seqs, cols, denom_bp):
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

for label, seqs, keep_s, cols0, cols1, L0, L1 in [
    ("CP", cp_seqs, cp_keep, cp_0cols, cp_1cols, L_cp_0, L_cp_1),
    ("MT (biallelic 483)", mt_seqs, mt_keep, mt_0cols, mt_1cols, L_mt_0, L_mt_1),
]:
    dedup_k = dedup_list(keep_s)
    print(f"\n  --- {label}: 0%-N ({len(cols0)} SNPs / {L0:,} bp) | N<=1% ({len(cols1)} SNPs / {L1:,} bp) ---")
    print(f"  {'Group':26s} | {'n':4s} | {'pi (0%-N)':13s} | {'pi (N<=1%)':13s}")
    for gl in ["All_Ingroup", "Iranian", "Mediterranean_Cultivated", "Mediterranean_Wild"]:
        sub = [s for s in dedup_k if (get_group(meta_map[s]) != "Outgroup_Cuspidata" if gl == "All_Ingroup" else get_group(meta_map[s]) == gl)]
        p0 = calc_pi_exact([seqs[s] for s in sub], cols0, L0)
        p1 = calc_pi_exact([seqs[s] for s in sub], cols1, L1)
        print(f"  {gl:26s} | {len(sub):4d} | {p0:13.6e} | {p1:13.6e}")

# آنالیز 74 جایگاه MT با 1% < N <= 10%
mt_1to10_cols = [j for j in range(len(mt_recs_bi)) if j not in set(mt_1cols)]
print(f"\n  Inspection of {len(mt_1to10_cols)} biallelic MT sites with 1% < N <= 10%:")
n_samp_cnt, poly_cat, win_50k = Counter(), Counter(), Counter()
for j in mt_1to10_cols:
    pos, ref, alt, gts, ads = mt_recs_bi[j]
    win_50k[(pos // 50000) * 50] += 1
    ir_al, mc_al, mw_al, og_al = set(), set(), set(), set()
    for s, g in zip(mt_hdr, gts):
        if s not in mt_keep_set: continue
        if g == ".": n_samp_cnt[s] += 1; continue
        grp = get_group(meta_map[s])
        if grp == "Iranian": ir_al.add(g)
        elif grp == "Mediterranean_Cultivated": mc_al.add(g)
        elif grp == "Mediterranean_Wild": mw_al.add(g)
        else: og_al.add(g)
    if len(ir_al) > 1: poly_cat["Polymorphic_in_Iran"] += 1
    elif len(mc_al | mw_al) > 1: poly_cat["Polymorphic_in_Med_only"] += 1
    elif len(og_al) >= 1 and len(ir_al | mc_al | mw_al) == 1: poly_cat["Outgroup_only_diff"] += 1
    else: poly_cat["Other_between_group"] += 1

print(f"    Category breakdown: {dict(poly_cat)}")
print(f"    Top 12 samples contributing N across these {len(mt_1to10_cols)} sites:")
for s, c in n_samp_cnt.most_common(12):
    print(f"      {s:6s} ({get_group(meta_map[s]):24s}, {meta_map[s]['Cultivar_or_Name']}): N at {c}/{len(mt_1to10_cols)} sites")
print(f"    Genomic distribution (50-kb bins): {sorted(win_50k.items())}")

# =====================================================================
# [ITEM 5b] به‌روزرسانی AMOVA، Hd، PopART NEXUS و FASTA درخت ۲۳ میتوتایپ روی 329 سایت بای‌آللی MT
# =====================================================================
print("\n" + "="*85)
print("=== [ITEM 5b] Updated MT Stats, AMOVA (dedup, no IC141), PopART NEXUS & 23-Hap FASTA (329 biallelic 0%-N sites) ===")

mt_0seq = {s: "".join(mt_seqs[s][j] for j in mt_0cols) for s in mt_keep}
hgroups = defaultdict(list)
for s in mt_keep: hgroups[mt_0seq[s]].append(s)
ranked = sorted(hgroups.items(), key=lambda kv: -len(kv[1]))

# ذخیره جدول هاپلوتایپ و PopART NEXUS و FASTA 23 میتوتایپ بای‌آللی
grp_names = ["Iranian", "Mediterranean_Cultivated", "Mediterranean_Wild", "Outgroup_Cuspidata"]
with (DELIV / "mt_216_irb_haplotypes_0pctN_biallelic.tsv").open("w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["Haplotype", "Total"] + grp_names + ["Samples"])
    for idx, (_, mems) in enumerate(ranked, 1):
        cnts = Counter(get_group(meta_map[m]) for m in mems)
        w.writerow([f"MT_H{idx:02d}", len(mems)] + [cnts[g] for g in grp_names] + [",".join(mems)])

traits = ["Iran_North", "Iran_West", "Iran_Center_South", "Iran_Southwest",
          "Mediterranean_Cultivated", "Mediterranean_Wild", "Outgroup_Cuspidata"]
with (DELIV / "mt_216_popart_biallelic.nex").open("w") as fh:
    fh.write("#NEXUS\n\nBEGIN DATA;\n")
    fh.write(f"DIMENSIONS NTAX={len(ranked)} NCHAR={len(mt_0cols)};\n")
    fh.write("FORMAT DATATYPE=DNA MISSING=? GAP=-;\nMATRIX\n")
    for idx, (hseq, _) in enumerate(ranked, 1):
        fh.write(f"MT_H{idx:02d}  {hseq}\n")
    fh.write(";\nEND;\n\nBEGIN TRAITS;\n")
    fh.write(f"Dimensions NTRAITS={len(traits)};\n")
    fh.write("Format labels=yes missing=? separator=Comma;\n")
    fh.write("TraitLabels " + " ".join(traits) + ";\nMatrix\n")
    for idx, (_, mems) in enumerate(ranked, 1):
        cnts = Counter(get_trait(meta_map[m]) for m in mems)
        fh.write(f"MT_H{idx:02d} " + ",".join(str(cnts[t]) for t in traits) + "\n")
    fh.write(";\nEND;\n")

with (DELIV / "mt_23_haplotypes_0pctN_biallelic.fasta").open("w") as fh:
    for idx, (hseq, _) in enumerate(ranked, 1):
        fh.write(f">MT_H{idx:02d}\n{hseq}\n")

# Hd روی 329 سایت بای‌آللی (dedup)
mt_s2h = {m: f"MT_H{idx:02d}" for idx, (_, mems) in enumerate(ranked, 1) for m in mems}
mt_dedup = dedup_list(mt_keep)
print("  Updated MT [0%-N biallelic, 329 sites] Hd (deduplicated):")
for gl in ["All_Ingroup", "Iranian", "Mediterranean_Cultivated", "Mediterranean_Wild"]:
    sub = [s for s in mt_dedup if (get_group(meta_map[s]) != "Outgroup_Cuspidata" if gl == "All_Ingroup" else get_group(meta_map[s]) == gl)]
    hc = Counter(mt_s2h[s] for s in sub)
    nh = len(sub)
    hd = (nh / (nh - 1)) * (1.0 - sum((c / nh) ** 2 for c in hc.values())) if nh > 1 else 0.0
    print(f"    {gl:26s} | n={nh:3d} | Haps={len(hc):2d} | Hd={hd:.4f}")

# AMOVA روی 329 سایت بای‌آللی (dedup, no IC141)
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

mt_dedup_no141 = [s for s in mt_dedup if s != "IC141"]
ing_d  = [s for s in mt_dedup_no141 if get_group(meta_map[s]) != "Outgroup_Cuspidata"]
iran_d = [s for s in mt_dedup_no141 if get_group(meta_map[s]) == "Iranian"]

amova_rows = []
ph, pv = calc_phist([mt_0seq[s] for s in ing_d], [get_group(meta_map[s]) for s in ing_d])
print(f"\n  Updated AMOVA (329 biallelic sites, dedup, no IC141):")
print(f"    Global (Iran vs Med_C vs Med_W, n={len(ing_d)}): Phi_ST = {ph:.4f} (p = {pv:.4f})")
amova_rows.append(("Global_3Groups", "Iran_vs_MedC_vs_MedW", len(ing_d), f"{ph:.4f}", f"{pv:.4f}"))
for g1, g2 in [("Iranian", "Mediterranean_Cultivated"), ("Iranian", "Mediterranean_Wild"), ("Mediterranean_Cultivated", "Mediterranean_Wild")]:
    sub = [s for s in ing_d if get_group(meta_map[s]) in (g1, g2)]
    ph, pv = calc_phist([mt_0seq[s] for s in sub], [get_group(meta_map[s]) for s in sub])
    print(f"    Pairwise {g1:24s} vs {g2:24s} (n={len(sub):3d}): Phi_ST = {ph:.4f} (p = {pv:.4f})")
    amova_rows.append(("Pairwise_Major", f"{g1}_vs_{g2}", len(sub), f"{ph:.4f}", f"{pv:.4f}"))

regs = sorted(set(meta_map[s]["Geographic_Region"] for s in iran_d))
ph, pv = calc_phist([mt_0seq[s] for s in iran_d], [meta_map[s]["Geographic_Region"] for s in iran_d])
print(f"    Within-Iran (4 regions, n={len(iran_d)}): Phi_ST = {ph:.4f} (p = {pv:.4f})")
amova_rows.append(("Within_Iran", "4_Iranian_Regions", len(iran_d), f"{ph:.4f}", f"{pv:.4f}"))
for i, r1 in enumerate(regs):
    for r2 in regs[i+1:]:
        sub = [s for s in iran_d if meta_map[s]["Geographic_Region"] in (r1, r2)]
        ph, pv = calc_phist([mt_0seq[s] for s in sub], [meta_map[s]["Geographic_Region"] for s in sub])
        print(f"    Pairwise {r1:18s} vs {r2:18s} (n={len(sub):2d}): Phi_ST = {ph:.4f} (p = {pv:.4f})")
        amova_rows.append(("Pairwise_Iran", f"{r1}_vs_{r2}", len(sub), f"{ph:.4f}", f"{pv:.4f}"))

with (DELIV / "amova_phist_mt_biallelic_dedup_noIC141.tsv").open("w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["Analysis", "Comparison", "N_Samples", "Phi_ST", "P_value_1000perm"])
    w.writerows(amova_rows)

# =====================================================================
# [ITEM 6] بررسی جایگاه‌های مختلط EU103 (Chrysolia) و هم‌خوانی با cuspidata
# =====================================================================
print("\n" + "="*85)
print("=== [ITEM 6] EU103 (Chrysolia) Mixed Sites & Concordance with O. e. cuspidata ===")
cusp_samps = [s for s in samples if get_group(meta_map[s]) == "Outgroup_Cuspidata"]
ing_samps  = [s for s in samples if get_group(meta_map[s]) != "Outgroup_Cuspidata" and s != "EU103"]

for org, raw_vcf in [("CP", OUT / "cp_216_irb_raw.vcf.gz"), ("MT", OUT / "mt_216_irb_raw.vcf.gz")]:
    mixed = []
    with gzip.open(raw_vcf, "rt") as fh:
        for line in fh:
            if line.startswith("#CHROM"):
                hdr = line.rstrip("\n").split("\t")[9:]
                i_eu103 = hdr.index("EU103")
                i_cusp  = [hdr.index(c) for c in cusp_samps]
                i_ing   = [hdr.index(x) for x in ing_samps]
                continue
            if line.startswith("#"): continue
            p = line.rstrip("\n").split("\t")
            if len(p[3]) != 1 or len(p[4]) != 1: continue
            fmt = p[8].split(":")
            if "AD" not in fmt: continue
            i_ad = fmt.index("AD")
            ad_str = p[9 + i_eu103].split(":")[i_ad]
            if ad_str == "." or "," not in ad_str: continue
            a0, a1 = map(int, ad_str.split(",")[:2])
            dp = a0 + a1
            if dp < 10: continue
            maf = min(a0, a1) / dp
            if maf >= 0.05:
                c_als = [p[9+i].split(":")[0] for i in i_cusp if p[9+i].split(":")[0] in ("0","1")]
                e_als = [p[9+i].split(":")[0] for i in i_ing  if p[9+i].split(":")[0] in ("0","1")]
                c_maj = Counter(c_als).most_common(1)[0][0] if c_als else "."
                e_maj = Counter(e_als).most_common(1)[0][0] if e_als else "."
                minor_gt = "1" if a1 < a0 else "0"
                major_gt = "0" if a1 < a0 else "1"
                cusp_diag = (c_maj in ("0","1") and e_maj in ("0","1") and c_maj != e_maj)
                mixed.append((int(p[1]), p[3], p[4], a0, a1, maf, major_gt, minor_gt, c_maj, e_maj, cusp_diag))
    n_tot = len(mixed)
    n_diag = sum(1 for x in mixed if x[10])
    n_min_cusp = sum(1 for x in mixed if x[10] and x[7] == x[8])
    n_maj_cusp = sum(1 for x in mixed if x[10] and x[6] == x[8])
    print(f"  {org} mixed sites in EU103 (DP>=10, MAF>=5%): total={n_tot} | cuspidata-vs-europaea diagnostic={n_diag} | minor_allele==cuspidata: {n_min_cusp} | major_allele==cuspidata: {n_maj_cusp}")
    for x in mixed[:15]:
        print(f"    pos={x[0]:7d} {x[1]}/{x[2]} | EU103 AD={x[3]:4d},{x[4]:4d} (MAF={x[5]:.3f}) | cusp={x[8]} vs eur={x[9]} | diag={x[10]}")

# =====================================================================
# [ITEM 7] بررسی مختصات جغرافیایی واقعی نمونه‌های ایران
# =====================================================================
print("\n" + "="*85)
print("=== [ITEM 7] Inspection of Latitude/Longitude & Coord_Resolution for Iranian Samples ===")
ir_meta = [r for r in meta_rows if get_group(r) == "Iranian"]
print(f"  Iranian Coord_Resolution counts: {dict(Counter(r['Coord_Resolution'] for r in ir_meta))}")
uniq_c = set((r["Latitude"], r["Longitude"]) for r in ir_meta if r["Latitude"] and r["Longitude"])
print(f"  Unique (Lat, Lon) pairs across {len(ir_meta)} Iranian samples: {len(uniq_c)}")
for r in ir_meta[:8]:
    print(f"    {r['Sample_ID']:6s} | {r['Province_or_Locality']:18s} | {r['Geographic_Region']:17s} | Lat={r['Latitude']} Lon={r['Longitude']} | Res={r['Coord_Resolution']}")
PYEOF
echo "=== PART 2 DONE ==="
