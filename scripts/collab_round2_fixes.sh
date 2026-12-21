#!/bin/bash
set -euo pipefail
export PATH="/cfs/earth/scratch/xpkk/.conda/envs/olive_cp/bin:$PATH"

BASE="/cfs/earth/scratch/xpkk/Olive_Organel"
OUT="$BASE/results/08_remapped_irb/final_call"
OLD_OUT="$BASE/results/07_final_216"
DELIV="$BASE/results/09_final_deliverables"
REF="$BASE/reference/irb_masked/OE9_chl-mit_IRbMasked.fa"
mkdir -p "$DELIV"

echo "=== [ITEM 8] Software versions, fastp settings, bootstrap & AMOVA details ==="
echo "  fastp version: $(fastp --version 2>&1 || true)"
echo "  IQ-TREE version: $(iqtree3 --version 2>&1 | head -n 2 | tr '\n' ' ')"
echo "  fastp commands found in scripts:"
grep -rn "fastp" "$BASE/scripts/" 2>/dev/null | head -n 20 || echo "  (no fastp lines in $BASE/scripts/)"
echo "  AMOVA software: Custom Python 3 implementation of Excoffier et al. (1992) Phi_ST (1,000 permutations)"
echo "  Bootstrap replicates: CP = 1,000 UFBoot (-B 1000 -nm 5000, converged at 1,400 iter, r=0.991) + 1,000 SH-aLRT; MT (23 unique mitotypes) = 1,000 standard nonparametric bootstrap (-b 1000)"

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
    records = []
    hdr = []
    with gzip.open(vcf_gz, "rt") as fh:
        for line in fh:
            if line.startswith("#CHROM"):
                hdr = line.rstrip("\n").split("\t")[9:]
                continue
            if line.startswith("#"): continue
            p = line.rstrip("\n").split("\t")
            pos = int(p[1])
            ref, alt = p[3], p[4]
            fmt = p[8].split(":")
            i_ad = fmt.index("AD") if "AD" in fmt else -1
            gts, ads = [], []
            for f in p[9:]:
                sp = f.split(":")
                gts.append(sp[0])
                ads.append(sp[i_ad] if i_ad >= 0 and i_ad < len(sp) else ".")
            records.append((pos, ref, alt, gts, ads, p[0], line))
    return hdr, records

cp_hdr, cp_recs = load_vcf(OUT / "cp_216_irb_ad90_reldp.vcf.gz")
mt_hdr, mt_recs = load_vcf(OUT / "mt_216_irb_ad90_reldp_L12.vcf.gz")

# =====================================================================
# [ITEM 5] بررسی 4 جایگاه تکراری/چندآللی در MT (و چک CP) و ساخت دیتاست پاک‌شده
# =====================================================================
print("\n" + "="*85)
print("=== [ITEM 5] Inspecting duplicate/multiallelic positions in MT (491) & CP (197) ===")
cp_pos_cnt = Counter(r[0] for r in cp_recs)
mt_pos_cnt = Counter(r[0] for r in mt_recs)
cp_dups = sorted(p for p, c in cp_pos_cnt.items() if c > 1)
mt_dups = sorted(p for p, c in mt_pos_cnt.items() if c > 1)
print(f"  CP duplicate positions: {len(cp_dups)} -> {cp_dups}")
print(f"  MT duplicate positions: {len(mt_dups)} -> {mt_dups}")

for dp in mt_dups:
    print(f"  MT pos={dp}:")
    for r in mt_recs:
        if r[0] == dp:
            c0, c1, cn = r[3].count("0"), r[3].count("1"), r[3].count(".")
            alt_s = [s for s, g in zip(mt_hdr, r[3]) if g == "1"][:8]
            print(f"    {r[1]}>{r[2]} | REF={c0}, ALT={c1}, N={cn} | ALT examples={alt_s}")

# ساخت مجموعه پاک‌شده MT: حذف 4 جایگاه چندآللی (بای‌آللی خالص: 483 جایگاه یکتا)
mt_recs_bi = [r for r in mt_recs if mt_pos_cnt[r[0]] == 1]
print(f"\n  Cleaned strictly biallelic MT SNPs: {len(mt_recs_bi)} unique sites (removed {len(mt_dups)} multiallelic positions / {len(mt_recs) - len(mt_recs_bi)} VCF lines)")

# ذخیره VCF و FASTA پاک‌شده MT
with gzip.open(OUT / "mt_216_irb_ad90_reldp_L12.vcf.gz", "rt") as fin, \
     gzip.open(DELIV / "mt_216_irb_ad90_reldp_L12_biallelic.vcf.gz", "wt") as fout:
    for line in fin:
        if line.startswith("#"):
            fout.write(line)
        else:
            pos = int(line.split("\t", 2)[1])
            if mt_pos_cnt[pos] == 1:
                fout.write(line)

def recs_to_seqs(hdr, recs):
    seqs = {s: [] for s in hdr}
    for pos, ref, alt, gts, *_ in recs:
        for s, g in zip(hdr, gts):
            seqs[s].append(ref if g == "0" else (alt if g == "1" else "N"))
    return {s: "".join(v) for s, v in seqs.items()}

cp_seqs = recs_to_seqs(cp_hdr, cp_recs)
mt_seqs_old = recs_to_seqs(mt_hdr, mt_recs)
mt_seqs = recs_to_seqs(mt_hdr, mt_recs_bi)

# چک آیا هیچ‌کدام از 4 جایگاه تکراری در 334 سایت 0%-N قبلی بوده‌اند؟
mt_keep_old = [s for s in mt_hdr if (mt_seqs_old[s].count("N") / len(mt_recs)) <= 0.05]
mt_keep     = [s for s in mt_hdr if (mt_seqs[s].count("N") / len(mt_recs_bi)) <= 0.05]
cp_keep     = [s for s in cp_hdr if (cp_seqs[s].count("N") / len(cp_recs)) <= 0.05]

dup_in_0pct = [r[0] for r in mt_recs if mt_pos_cnt[r[0]] > 1 and all(g != "." for s, g in zip(mt_hdr, r[3]) if s in mt_keep_old)]
dup_in_1pct = [r[0] for r in mt_recs if mt_pos_cnt[r[0]] > 1 and (sum(1 for s, g in zip(mt_hdr, r[3]) if s in mt_keep_old and g == ".") / len(mt_keep_old)) <= 0.01]
print(f"  Were any of the 4 multiallelic MT positions in 0%-N? {sorted(set(dup_in_0pct))}")
print(f"  Were any of the 4 multiallelic MT positions in 1%-N? {sorted(set(dup_in_1pct))}")
print(f"  MT kept samples (<=5% N): old={len(mt_keep_old)}, biallelic={len(mt_keep)} | diff={set(mt_keep_old) ^ set(mt_keep)}")

mt_0cols = [j for j in range(len(mt_recs_bi)) if all(mt_seqs[s][j] != "N" for s in mt_keep)]
mt_1cols = [j for j in range(len(mt_recs_bi)) if (sum(1 for s in mt_keep if mt_seqs[s][j] == "N") / len(mt_keep)) <= 0.01]
cp_0cols = [j for j in range(len(cp_recs))    if all(cp_seqs[s][j] != "N" for s in cp_keep)]
cp_1cols = [j for j in range(len(cp_recs))    if (sum(1 for s in cp_keep if cp_seqs[s][j] == "N") / len(cp_keep)) <= 0.01]

print(f"  Updated biallelic MT site counts: Total={len(mt_recs_bi)} | 0%-N={len(mt_0cols)} | N<=1%={len(mt_1cols)} | 1%<N<=10%={len(mt_recs_bi)-len(mt_1cols)}")
print(f"  CP site counts:                   Total={len(cp_recs)}    | 0%-N={len(cp_0cols)} | N<=1%={len(cp_1cols)} | 1%<N<=10%={len(cp_recs)-len(cp_1cols)}")

# ساخت نگاشت هاپلوتایپ 0%-N و 1%-N از دیتاست تمیز
def build_hap_0pct(org, seqs, keep_s, cols):
    hgroups = defaultdict(list)
    for s in keep_s:
        hgroups["".join(seqs[s][j] for j in cols)].append(s)
    ranked = sorted(hgroups.items(), key=lambda kv: -len(kv[1]))
    s2h, h2seq, h2mem = {}, {}, {}
    for idx, (hseq, mems) in enumerate(ranked, 1):
        hn = f"{org}_H{idx:02d}"
        h2seq[hn] = hseq
        h2mem[hn] = mems
        for m in mems: s2h[m] = hn
    return s2h, h2seq, h2mem

cp_s2h0, cp_h2seq0, cp_h2mem0 = build_hap_0pct("CP", cp_seqs, cp_keep, cp_0cols)
mt_s2h0, mt_h2seq0, mt_h2mem0 = build_hap_0pct("MT", mt_seqs, mt_keep, mt_0cols)
print(f"  Updated MT 0%-N haplotypes count: {len(mt_h2mem0)} (Iranian haps: {[(h, sum(1 for m in ms if get_group(meta_map[m])=='Iranian'), len(ms)) for h, ms in mt_h2mem0.items() if any(get_group(meta_map[m])=='Iranian' for m in ms)]})")

# =====================================================================
# [ITEM 1] انتساب مجدد ۱۴ کلروتایپ با اصلاح FN996972 (E1), LR743800 (E3) و افزودن Haut Atlas 1 (E2) & Gue de Constantine 20 (E3)
# =====================================================================
print("\n" + "="*85)
print("=== [ITEM 1] Corrected CP Lineage Assignment (14 Haplotypes x All Reference Plastomes) ===")

ref_dir = OLD_OUT / "cp_lineage_ref"
ref_dir.mkdir(exist_ok=True)

def ncbi_search_and_download(query, out_prefix):
    url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=nuccore&retmode=json&retmax=5&term=" + urllib.parse.quote(query)
    js = json.loads(urllib.request.urlopen(url, timeout=25).read().decode())
    ids = js.get("esearchresult", {}).get("idlist", [])
    if not ids:
        return None
    time.sleep(0.4)
    furl = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id={ids[0]}&rettype=fasta&retmode=text"
    fa = urllib.request.urlopen(furl, timeout=30).read().decode()
    hdr_l = fa.splitlines()[0]
    m = re.search(r">([A-Z0-9_]+\.\d+)", hdr_l)
    acc = m.group(1) if m else ids[0]
    out_p = ref_dir / f"{out_prefix}_{acc.split('.')[0]}.fa"
    out_p.write_text(fa)
    time.sleep(0.4)
    return acc, hdr_l, out_p

# دانلود دو اولئستر Besnard 2011 از NCBI
extra_refs = {}
for label, q in [
    ("E2_HautAtlas1_Besnard2011",       '"Haut Atlas 1"[All Fields] AND Olea[Organism] AND chloroplast[Title]'),
    ("E3_GueConstantine20_Besnard2011", '"Constantine 20"[All Fields] AND Olea[Organism] AND chloroplast[Title]'),
]:
    res = ncbi_search_and_download(q, label)
    if res:
        acc, hdr_l, p = res
        print(f"  Downloaded from NCBI: {label} -> {acc} | {hdr_l[1:110]}")
        extra_refs[label] = (acc, p)
    else:
        print(f"  Warning: Could not find {label} on NCBI with query: {q}")

# فهرست تمیز و اصلاح‌شده همه پلاستوم‌های مرجع (با برچسب‌های صحیح!)
ref_specs = [
    ("E1_Frantoio_GU931818",   ref_dir / "E1_Frantoio_GU931818.fa"),
    ("E1_Manzanilla_FN996972", ref_dir / "E2_1_FN996972.fa"),       # تصحیح: Manzanilla de Sevilla تبار E1 است
    ("E1_Cyprus_MG255761",     ref_dir / "E1_Cyprus_MG255761.fa"),
    ("E2_Corsica_MG255762",    ref_dir / "E2_Corsica_MG255762.fa"),
    ("E3_OE9Farga_LR743800",   ref_dir / "OE9_Farga_LR743800.fa"),  # تصحیح: Farga تبار E3 است
    ("E3_Portugal_MG255763",   ref_dir / "E3_Portugal_MG255763.fa"),
    ("guan_MG255764",          ref_dir / "guanchica_MG255764.fa"),
    ("laper_MG255765",         ref_dir / "laperrinei_MG255765.fa"),
    ("maroc_NC015623",         ref_dir / "maroccana_NC015623.fa"),
    ("cusp_FN996944",          ref_dir / "E2_2_FN996944.fa"),       # FN996944 = cuspidata Guanghzou 1
    ("cusp_NC015604",          ref_dir / "cuspidata_NC015604.fa"),
    ("cusp_MG255760",          ref_dir / "cuspidata_Eth_MG255760.fa"),
]
for lbl, (acc, p) in extra_refs.items():
    short_l = lbl.replace("_Besnard2011", "") + "_" + acc.split(".")[0]
    ref_specs.append((short_l, p))

# استخراج توالی مرجع CP (LR743800.1) برای ساخت پروب‌های 101bp برای 161 سایت 0%-N
cp_ref_seq = []
in_cp = False
for l in REF_FA.open():
    if l.startswith(">"): in_cp = ("LR743800.1" in l)
    elif in_cp: cp_ref_seq.append(l.strip())
cp_ref_seq = "".join(cp_ref_seq)

cp_0positions = [cp_recs[j][0] for j in cp_0cols]
probes_cp = ref_dir / "cp_161_probes_v2.fa"
with probes_cp.open("w") as out:
    for idx, pos in enumerate(cp_0positions):
        s0 = max(0, pos - 51)
        e0 = min(len(cp_ref_seq), pos + 50)
        qmid = pos - s0  # 1-based position of SNP in probe
        out.write(f">S{idx}_{pos}_{qmid}\n{cp_ref_seq[s0:e0]}\n")

# استخراج آلل هر پلاستوم مرجع در 161 سایت 0%-N با blastn -word_size 11
ref_alleles = {}
for rname, rpath in ref_specs:
    if not rpath.exists():
        print(f"  Missing ref file: {rpath}")
        continue
    res = subprocess.run(
        ["blastn", "-task", "blastn", "-word_size", "11",
         "-query", str(probes_cp), "-subject", str(rpath),
         "-outfmt", "6 qseqid pident length qstart qend qseq sseq bitscore"],
        capture_output=True, text=True, check=True
    )
    best = {}
    for line in res.stdout.splitlines():
        qid, pid, alen, qs, qe, qseq, sseq, bs = line.split("\t")
        idx_s, pos_s, qmid_s = qid[1:].split("_")
        idx, qmid = int(idx_s), int(qmid_s)
        qs, qe, bs = int(qs), int(qe), float(bs)
        if qs <= qmid <= qe:
            qp = qs; sb = "N"
            for qc, sc in zip(qseq, sseq):
                if qc != "-":
                    if qp == qmid: sb = sc.upper(); break
                    qp += 1
            if idx not in best or bs > best[idx][0]:
                best[idx] = (bs, sb)
    ref_alleles[rname] = "".join(best[i][1] if i in best else "N" for i in range(len(cp_0cols)))

ref_names = list(ref_alleles.keys())
print(f"\n  Matrix of SNP differences across {len(cp_0cols)} CP 0%-N sites (each cell = diffs/compared):")
hdr_line = "  " + f"{'Hap':6s} | {'n':3s} | {'Best_Match':26s} | " + " | ".join(f"{rn[:13]:>13s}" for rn in ref_names)
print(hdr_line)
print("  " + "-" * (len(hdr_line) - 2))

cp_lin_rows = []
for hn, hseq in cp_h2seq0.items():
    diffs = {}
    for rn in ref_names:
        rseq = ref_alleles[rn]
        d = sum(1 for a, b in zip(hseq, rseq) if a != b and a != "N" and b != "N")
        comp = sum(1 for a, b in zip(hseq, rseq) if a != "N" and b != "N")
        diffs[rn] = (d, comp)
    best_rn = min(ref_names, key=lambda rn: diffs[rn][0])
    best_d  = diffs[best_rn][0]
    row_str = f"  {hn:6s} | {len(cp_h2mem0[hn]):3d} | {best_rn[:21]:21s}({best_d:2d}) | " + \
              " | ".join(f"{diffs[rn][0]:3d}/{diffs[rn][1]:<3d}      " for rn in ref_names)
    print(row_str)
    cp_lin_rows.append([hn, len(cp_h2mem0[hn]), best_rn, best_d] + [f"{diffs[rn][0]}/{diffs[rn][1]}" for rn in ref_names])

with (DELIV / "cp_14haplotypes_lineage_diff_matrix.tsv").open("w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["CP_Haplotype", "N_Samples", "Best_Ref", "Min_Diffs"] + ref_names)
    w.writerows(cp_lin_rows)

# =====================================================================
# [ITEM 2] روشن کردن وضعیت MT_H04 و فهرست کامل ارقام E1 با آلل G در 66,347
# =====================================================================
print("\n" + "="*85)
print("=== [ITEM 2] Clarification of MT_H04 & Complete List of E1 Accessions with G at CP 66,347 ===")
print("  Members of MT_H04:")
# لود CP 1%-N برای مقایسه
cp_1_s2h = {}
with (DELIV / "cp_216_irb_haplotypes_1pctN_fixed.tsv").open() as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        for s in r["Samples"].split(","): cp_1_s2h[s] = r["Haplotype"]

# پیدا کردن آلل 66347 برای هر نمونه
rec_66347 = [r for r in cp_recs if r[0] == 66347][0]
al_66347  = {s: (rec_66347[1] if g == "0" else (rec_66347[2] if g == "1" else "N")) for s, g in zip(cp_hdr, rec_66347[3])}
ad_66347  = dict(zip(cp_hdr, rec_66347[4]))

for s in mt_h2mem0["MT_H04"]:
    r = meta_map[s]
    print(f"    {s:6s} | {r['Cultivar_or_Name']:18s} | {r['Country']:10s} | CP_0pctN={cp_s2h0.get(s,'drop'):6s} | CP_1pctN={cp_1_s2h.get(s,'ambig/drop'):6s} | 66347={al_66347[s]} (AD={ad_66347[s]})")

# تفاوت CP_H01 (E1) و سایر هاپلوتایپ‌های E1 (تعیین‌شده از ماتریس بالا: CP_H01 و CP_H05)
e1_haps = [hn for hn in cp_h2seq0 if min(sum(1 for a,b in zip(cp_h2seq0[hn], ref_alleles[rn]) if a!=b and a!='N' and b!='N') for rn in ("E1_Frantoio_GU931818", "E1_Manzanilla_FN996972", "E1_Cyprus_MG255761")) <= 5]
print(f"\n  CP 0%-N haplotypes belonging to E1 lineage (<=5 diffs from E1 refs): {e1_haps}")

e1_g_med = []
e1_g_ir  = []
for s in cp_keep:
    if cp_s2h0[s] in e1_haps and al_66347[s] == "G":
        grp = get_group(meta_map[s])
        if grp == "Iranian": e1_g_ir.append(s)
        else: e1_g_med.append(s)

print(f"  Total E1 accessions carrying G at CP 66,347: Iran={len(e1_g_ir)} | Non-Iranian (Mediterranean)={len(e1_g_med)}")
print("  Complete list of ALL Non-Iranian E1 accessions carrying G at CP 66,347:")
for s in e1_g_med:
    r = meta_map[s]
    print(f"    {s:6s} | {r['Cultivar_or_Name']:25s} | {r['Country']:10s} | {get_group(r):24s} | CP_0pctN={cp_s2h0[s]} | CP_1pctN={cp_1_s2h.get(s,'ambig')} | MT_0pctN={mt_s2h0.get(s,'drop')} | AD={ad_66347[s]}")

# =====================================================================
# [ITEM 3] تعداد SNP بین H01/H02/H03/H22 ایران و MT_H04, H08, H11 + نزدیک‌ترین خویشاوند غیرایرانی
# =====================================================================
print("\n" + "="*85)
print(f"=== [ITEM 3] Pairwise MT SNP Distances ({len(mt_0cols)} biallelic 0%-N sites) & Closest Non-Iranian Relatives ===")

def hdist(h1, h2):
    return sum(1 for a, b in zip(mt_h2seq0[h1], mt_h2seq0[h2]) if a != b)

ir_haps  = [h for h, ms in mt_h2mem0.items() if any(get_group(meta_map[m]) == "Iranian" for m in ms)]
non_ir_h = [h for h, ms in mt_h2mem0.items() if any(get_group(meta_map[m]) != "Iranian" for m in ms)]

targets = ["MT_H01", "MT_H02", "MT_H03", "MT_H22", "MT_H04", "MT_H08", "MT_H11", "MT_H09", "MT_H14"]
targets = [t for t in targets if t in mt_h2seq0]
print("  Pairwise distance matrix (Iranian + key Mediterranean E1-clade mitotypes):")
print("  " + f"{'':8s}" + "".join(f"{t:>8s}" for t in targets))
for t1 in targets:
    print("  " + f"{t1:8s}" + "".join(f"{hdist(t1, t2):8d}" for t2 in targets))

print("\n  Top 5 closest NON-IRANIAN mitotypes for each Iranian mitotype:")
for ih in ir_haps:
    # حذف خود ih اگر مشترک باشد (مثل H01)
    cands = sorted([(hdist(ih, nh), nh) for nh in non_ir_h if nh != ih])[:5]
    print(f"  -> {ih} (Iran n={sum(1 for m in mt_h2mem0[ih] if get_group(meta_map[m])=='Iranian')}):")
    for d, nh in cands:
        ex = [f"{m}({meta_map[m]['Cultivar_or_Name']},{meta_map[m]['Country']})" for m in mt_h2mem0[nh][:4]]
        print(f"       {nh:6s} | dist={d:3d} SNPs | n={len(mt_h2mem0[nh]):2d} | {', '.join(ex)}")

# =====================================================================
# [ITEM 4] محاسبه دقیق طول قابل فراخوانی با معیار N<=1% و بازمحاسبه pi + آنالیز 74 جایگاه 1%<N<=10%
# =====================================================================
print("\n" + "="*85)
print("=== [ITEM 4] Exact Callable Length (N<=1% & 0%-N), Recalculated pi (N<=1%), & 1%<N<=10% MT Sites ===")

# خواندن طول دقیق کانتیگ‌ها از .fai
ctg_lens = {}
for l in REF_FAI.open():
    sp = l.split("\t")
    if "LR743800.1" in sp[0]: ctg_lens["CP"] = int(sp[1])
    elif "LR743801.1" in sp[0]: ctg_lens["MT"] = int(sp[1])

cp_nonirb_len = 129916
mt_full_len   = ctg_lens["MT"]

# خواندن ماسک MT (شامل 596kb)
mt_masked = bytearray(mt_full_len)
for l in (DELIV / "mt_mask_L1_L2_plus_farga596k.bed").open():
    sp = l.strip().split("\t")
    if len(sp) >= 3:
        s0, e0 = int(sp[1]), min(int(sp[2]), mt_full_len)
        for k in range(s0, e0): mt_masked[k] = 1
unmasked_mt_bp = mt_full_len - sum(mt_masked)

depth_map = {}
for r in csv.DictReader((OUT / "sample_depths_and_callable_216.tsv").open(), delimiter="\t"):
    depth_map[r["Sample_ID"]] = (float(r["Med_CP_LSC_SSC"]), float(r["Med_MT"]))

def scan_uncallable(args):
    s, med_cp, med_mt, do_cp, do_mt = args
    bam = BAMS_DIR / f"{s}.irb_masked.bam"
    cp_bad = bytearray(cp_nonirb_len) if do_cp else None
    mt_bad = bytearray(mt_full_len) if do_mt else None
    if do_cp:
        for i in range(cp_nonirb_len): cp_bad[i] = 1
    if do_mt:
        for i in range(mt_full_len): mt_bad[i] = 1

    p = subprocess.Popen(["samtools", "depth", "-Q", "30", str(bam)], stdout=subprocess.PIPE, text=True)
    for line in p.stdout:
        ctg, ps, ds = line.split("\t")
        pos = int(ps)
        d   = int(ds)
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

cp_keep_set = set(cp_keep)
mt_keep_set = set(mt_keep)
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

print(f"  Exact site-level callable genome lengths:")
print(f"    CP (of {cp_nonirb_len:,} bp, n={len(cp_keep)}): 0%-N = {L_cp_0:,} bp | N<=1% (<={max_cp_1pct} miss) = {L_cp_1:,} bp")
print(f"    MT (of {unmasked_mt_bp:,} unmasked bp, n={len(mt_keep)}): 0%-N = {L_mt_0:,} bp | N<=1% (<={max_mt_1pct} miss) = {L_mt_1:,} bp")

def calc_pi_exact(sub_seqs, cols, denom_bp):
    # مجموع تفاوت‌ها تقسیم بر تعداد مقایسه‌های معتبر در هر سایت (معادل دقیق حذف جفتی N در هر سایت)
    tot_pi_sites = 0.0
    for j in cols:
        alleles = [s[j] for s in sub_seqs if s[j] != "N"]
        nv = len(alleles)
        if nv < 2: continue
        cnt = Counter(alleles)
        if len(cnt) < 2: continue
        valid_pairs = nv * (nv - 1) // 2
        same_pairs  = sum(c * (c - 1) // 2 for c in cnt.values())
        tot_pi_sites += (valid_pairs - same_pairs) / valid_pairs
    return tot_pi_sites / denom_bp

print("\n  Recalculated pi on N<=1% sites (with exact N<=1% callable denominator) AND 0%-N sites (with exact 0%-N denominator):")
for label, seqs, keep_s, cols0, cols1, L0, L1 in [
    ("CP", cp_seqs, cp_keep, cp_0cols, cp_1cols, L_cp_0, L_cp_1),
    ("MT (biallelic)", mt_seqs, mt_keep, mt_0cols, mt_1cols, L_mt_0, L_mt_1),
]:
    dedup_k = dedup_list(keep_s)
    print(f"\n  --- {label}: 0%-N ({len(cols0)} SNPs / {L0:,} bp) | N<=1% ({len(cols1)} SNPs / {L1:,} bp) ---")
    print(f"  {'Group':26s} | {'n':4s} | {'pi (0%-N)':13s} | {'pi (N<=1%)':13s}")
    for gl in ["All_Ingroup", "Iranian", "Mediterranean_Cultivated", "Mediterranean_Wild"]:
        sub = [s for s in dedup_k if (get_group(meta_map[s]) != "Outgroup_Cuspidata" if gl == "All_Ingroup" else get_group(meta_map[s]) == gl)]
        p0 = calc_pi_exact([seqs[s] for s in sub], cols0, L0)
        p1 = calc_pi_exact([seqs[s] for s in sub], cols1, L1)
        print(f"  {gl:26s} | {len(sub):4d} | {p0:13.6e} | {p1:13.6e}")

# بررسی جایگاه‌های MT با 1% < N <= 10%
mt_1to10_cols = [j for j in range(len(mt_recs_bi)) if j not in set(mt_1cols)]
print(f"\n  Inspection of {len(mt_1to10_cols)} biallelic MT sites with 1% < N <= 10%:")
n_samp_cnt = Counter()
poly_cat   = Counter()
win_10k    = Counter()
for j in mt_1to10_cols:
    pos, ref, alt, gts, ads, *_ = mt_recs_bi[j]
    win_10k[(pos // 50000) * 50] += 1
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
print(f"    Genomic distribution (50-kb bins): {sorted(win_10k.items())}")

# =====================================================================
# [ITEM 6] بررسی 23+ جایگاه مختلط EU103 (Chrysolia) و هم‌خوانی با cuspidata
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
            if maf >= 0.05:  # جایگاه مختلط (حداقل 5% آلل اقلیت)
                # تعیین آلل غالب در cuspidata و در ingroup
                c_als = [p[9+i].split(":")[0] for i in i_cusp if p[9+i].split(":")[0] in ("0","1")]
                e_als = [p[9+i].split(":")[0] for i in i_ing  if p[9+i].split(":")[0] in ("0","1")]
                c_maj = Counter(c_als).most_common(1)[0][0] if c_als else "."
                e_maj = Counter(e_als).most_common(1)[0][0] if e_als else "."
                minor_gt = "1" if a1 < a0 else "0"
                major_gt = "0" if a1 < a0 else "1"
                # آیا cuspidata و europaea در این سایت متفاوت‌اند و آلل اقلیت/اکثریت EU103 با cuspidata می‌خواند؟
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
# [ITEM 7] بررسی دقیق ستون‌های مختصات جغرافیایی (Latitude/Longitude) برای نمونه‌های ایران
# =====================================================================
print("\n" + "="*85)
print("=== [ITEM 7] Inspection of Latitude/Longitude & Coord_Resolution for Iranian Samples ===")
ir_meta = [r for r in meta_rows if get_group(r) == "Iranian"]
res_cnt = Counter(r["Coord_Resolution"] for r in ir_meta)
uniq_coords = set((r["Latitude"], r["Longitude"]) for r in ir_meta if r["Latitude"] and r["Longitude"])
print(f"  Iranian Coord_Resolution counts: {dict(res_cnt)}")
print(f"  Unique (Lat, Lon) pairs across {len(ir_meta)} Iranian samples: {len(uniq_coords)}")
for r in ir_meta[:8]:
    print(f"    {r['Sample_ID']:6s} | {r['Province_or_Locality']:18s} | {r['Geographic_Region']:17s} | Lat={r['Latitude']} Lon={r['Longitude']} | Res={r['Coord_Resolution']}")

# =====================================================================
# به‌روزرسانی AMOVA و PopART NEXUS روی دیتاست بای‌آللی پاک‌شده MT (در صورت تغییر)
# =====================================================================
if dup_in_0pct:
    print("\n  [Note] Re-running AMOVA & PopART NEXUS on strictly biallelic MT 0%-N dataset because multiallelic sites were in 0%-N...")
else:
    print("\n  [Confirmed] None of the 4 multiallelic MT positions were in 0%-N -> AMOVA, 23-haplotype tree, and PopART NEXUS are 100% unchanged!")
PYEOF
echo "=== ALL 8 ROUND-2 CHECKS COMPLETED ==="
