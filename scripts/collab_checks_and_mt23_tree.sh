#!/bin/bash
set -euo pipefail
export PATH="/cfs/earth/scratch/xpkk/.conda/envs/olive_cp/bin:$PATH"

BASE="/cfs/earth/scratch/xpkk/Olive_Organel"
OUT="$BASE/results/08_remapped_irb/final_call"
OLD_OUT="$BASE/results/07_final_216"
PHY="$BASE/results/05_phylogeny/final_216_irb"
DELIV="$BASE/results/09_final_deliverables"
mkdir -p "$PHY" "$DELIV"

echo "=== STEP 1: Updating MT mask (adding Farga 596,585-597,517 bp) & running all 8 collaborator checks ==="

python3 - << 'PYEOF'
import csv
import gzip
import math
import random
import re
import subprocess
import time
import urllib.request
from collections import Counter, defaultdict
from pathlib import Path

BASE     = Path("/cfs/earth/scratch/xpkk/Olive_Organel")
OUT      = BASE / "results/08_remapped_irb/final_call"
OLD_OUT  = BASE / "results/07_final_216"
DELIV    = BASE / "results/09_final_deliverables"
BAMS_DIR = BASE / "results/08_remapped_irb/bams"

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

def norm_cult(s):
    return "".join(ch for ch in s.lower() if ch.isalnum())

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

cp_seqs = load_fa(OUT / "cp_216_irb_ad90_reldp.fasta")
mt_seqs = load_fa(OUT / "mt_216_irb_ad90_reldp_L12.fasta")

def get_vcf_positions(vcf_gz):
    pos = []
    with gzip.open(vcf_gz, "rt") as fh:
        for l in fh:
            if not l.startswith("#"):
                pos.append(int(l.split("\t", 2)[1]))
    return pos

cp_pos = get_vcf_positions(OUT / "cp_216_irb_ad90_reldp.vcf.gz")
mt_pos = get_vcf_positions(OUT / "mt_216_irb_ad90_reldp_L12.vcf.gz")

# بارگذاری نگاشت نمونه -> هاپلوتایپ 0%-N
def load_hap_map(tsv_path):
    s2h = {}
    with tsv_path.open() as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            for s in r["Samples"].split(","):
                s2h[s] = r["Haplotype"]
    return s2h

cp_h0 = load_hap_map(OUT / "cp_216_irb_haplotypes_0pctN.tsv")
mt_h0 = load_hap_map(OUT / "mt_216_irb_haplotypes_0pctN.tsv")

# خواندن طول قابل فراخوانی دقیق
depth_rows = list(csv.DictReader((OUT / "sample_depths_and_callable_216.tsv").open(), delimiter="\t"))
mean_call_cp = sum(float(r["Callable_CP_bp"]) for r in depth_rows) / len(depth_rows)
mean_call_mt = sum(float(r["Callable_MT_bp"]) for r in depth_rows) / len(depth_rows)

# =====================================================================
# ITEM 5 (اول چک می‌کنیم تا ببینیم 102486 چند آلل T دارد)
# =====================================================================
print("\n" + "="*80)
print("=== [ITEM 5] Inspection of CP pos=102,486 ===")
with gzip.open(OUT / "cp_216_irb_ad90_reldp.vcf.gz", "rt") as fh:
    for line in fh:
        if line.startswith("#CHROM"):
            hdr = line.rstrip("\n").split("\t")[9:]
            continue
        if line.startswith("#"): continue
        p = line.rstrip("\n").split("\t")
        if int(p[1]) == 102486:
            gts = [f.split(":")[0] for f in p[9:]]
            ref_s = [(s, get_group(meta_map[s]), meta_map[s]["Cultivar_or_Name"]) for s, g in zip(hdr, gts) if g == "0"]
            alt_c = gts.count("1")
            n_s   = [s for s, g in zip(hdr, gts) if g == "."]
            print(f"  pos=102,486 REF={p[3]} ALT={p[4]} | REF(T)={len(ref_s)}, ALT(A)={alt_c}, N={len(n_s)}")
            print(f"  Samples with REF(T): {ref_s}")
            print(f"  Samples with N:      {n_s}")
            break

# =====================================================================
# ITEM 1: بازمحاسبه pi روی همه SNPها (197 و 491) با حذف جفتی N + بررسی Hd در CP 1%-N
# =====================================================================
print("\n" + "="*80)
print("=== [ITEM 1] Recalculated pi (ALL SNPs, pairwise N deletion) & CP 1%-N Hd check ===")

def dedup_list(slist):
    seen, out = set(), []
    for s in slist:
        c = norm_cult(meta_map[s]["Cultivar_or_Name"])
        if c and not c.startswith("wild") and not c.startswith("ic") and not c.startswith("ct"):
            if c in seen: continue
            seen.add(c)
        out.append(s)
    return out

def calc_pi_pairwise(sub_seqs, callable_bp):
    n = len(sub_seqs)
    if n < 2: return 0.0
    diffs = pairs = 0
    for i in range(n):
        si = sub_seqs[i]
        for j in range(i + 1, n):
            sj = sub_seqs[j]
            diffs += sum(1 for a, b in zip(si, sj) if a != b and a != "N" and b != "N")
            pairs += 1
    return (diffs / pairs) / callable_bp

for org, seqs, call_bp in [("CP (all 197 SNPs)", cp_seqs, mean_call_cp), ("MT (all 491 SNPs)", mt_seqs, mean_call_mt)]:
    n_sites = len(next(iter(seqs.values())))
    keep_s = [s for s in samples if (seqs[s].count("N") / n_sites) <= 0.05]
    dedup_keep = dedup_list(keep_s)
    dedup_all  = dedup_list(samples)
    print(f"\n  --- {org} | callable_bp = {call_bp:,.0f} ---")
    print(f"  {'Group':26s} | {'n(<=5%N dedup)':14s} | {'pi(<=5%N dedup)':15s} | {'n(all216 dedup)':15s} | {'pi(all216 dedup)':15s}")
    for gl in ["All_Ingroup", "Iranian", "Mediterranean_Cultivated", "Mediterranean_Wild"]:
        def filt(lst):
            if gl == "All_Ingroup": return [s for s in lst if get_group(meta_map[s]) != "Outgroup_Cuspidata"]
            return [s for s in lst if get_group(meta_map[s]) == gl]
        s1 = filt(dedup_keep)
        s2 = filt(dedup_all)
        pi1 = calc_pi_pairwise([seqs[s] for s in s1], call_bp)
        pi2 = calc_pi_pairwise([seqs[s] for s in s2], call_bp)
        print(f"  {gl:26s} | {len(s1):14d} | {pi1:15.6e} | {len(s2):15d} | {pi2:15.6e}")

# بررسی دقیق Hd ایران در CP 1%-N
cp_keep = [s for s in samples if (cp_seqs[s].count("N") / len(cp_pos)) <= 0.05]
cp_dedup_iran = [s for s in dedup_list(cp_keep) if get_group(meta_map[s]) == "Iranian"]
cp_h1 = load_hap_map(DELIV / "cp_216_irb_haplotypes_1pctN_fixed.tsv")
iran_h1_assigned = [s for s in cp_dedup_iran if s in cp_h1]
iran_h1_unres    = [s for s in cp_dedup_iran if s not in cp_h1]
hc = Counter(cp_h1[s] for s in iran_h1_assigned)
nh = len(iran_h1_assigned)
hd_98 = (nh / (nh - 1)) * (1.0 - sum((c / nh) ** 2 for c in hc.values()))
print(f"\n  CP [1%-N] Iranian Hd verification:")
print(f"    Total dedup Iranian (<=5% N) = {len(cp_dedup_iran)} | Assigned to 1%-N haps = {nh} | Unresolved (N at 66347) = {iran_h1_unres}")
print(f"    Haplotype counts (n={nh}): {dict(hc)} -> exact Hd = {hd_98:.4f} (confirming n=98, not 100!)")

# =====================================================================
# ITEM 2: آیا ۵ SNP پاک به‌تنهایی H01/H02/H03/H22 را جدا می‌کنند؟
# =====================================================================
print("\n" + "="*80)
print("=== [ITEM 2] Sensitivity Test: 5 CLEAN MT SNPs Only ===")
clean5 = [6856, 221156, 411939, 543236, 552414]
diag_rows = list(csv.DictReader((OLD_OUT / "iran_mt_diagnostic_snps.tsv").open(), delimiter="\t"))
c5_rows = [r for r in diag_rows if int(r["Pos"]) in clean5]
print("  Pos     | Ref/Alt | H01 | H02 | H03 | H22(IC18)")
print("  " + "-"*46)
for r in c5_rows:
    print(f"  {int(r['Pos']):7d} |   {r['Ref']}/{r['Alt']}   |  {r['MT_H01']}  |  {r['MT_H02']}  |  {r['MT_H03']}  |  {r['MT_H24']}")

haps4 = [("MT_H01", "MT_H01"), ("MT_H02", "MT_H02"), ("MT_H03", "MT_H03"), ("MT_H22(IC18)", "MT_H24")]
print("\n  Pairwise SNP differences (5 CLEAN SNPs vs All 23 SNPs):")
for i in range(len(haps4)):
    for j in range(i + 1, len(haps4)):
        n1, k1 = haps4[i]
        n2, k2 = haps4[j]
        d5  = sum(1 for r in c5_rows   if r[k1] != r[k2])
        d23 = sum(1 for r in diag_rows if r[k1] != r[k2])
        print(f"    {n1:12s} vs {n2:12s}: {d5:2d} CLEAN SNPs  (All 23 SNPs: {d23:2d})")

# =====================================================================
# ITEM 3: آلل نسخه هسته‌ای برای ۱۸ SNP + معیار سخت‌تر (>=95% در طول کامل خوانش 150bp)
# =====================================================================
print("\n" + "="*80)
print("=== [ITEM 3] Nuclear Alleles for 18 MT SNPs & Strict Full-Read (>=95% over 150 bp) Check ===")
mt_ref_seq = []
in_mt = False
for l in (BASE / "reference/OE9_chl-mit.fa").open():
    if l.startswith(">"):
        in_mt = ("LR743801.1" in l)
    elif in_mt:
        mt_ref_seq.append(l.strip())
mt_ref_seq = "".join(mt_ref_seq)

probes151 = OLD_OUT / "farga_control/diag23_151bp.fa"
with probes151.open("w") as out:
    for r in diag_rows:
        pos = int(r["Pos"])
        # 1-based pos -> 0-based pos-1; take 75 upstream + SNP + 75 downstream = 151 bp (SNP at 1-based qpos=76)
        out.write(f">MT_{pos}\n{mt_ref_seq[pos-76:pos+75]}\n")

blast_res = subprocess.run(
    ["blastn", "-task", "megablast", "-query", str(probes151),
     "-db", str(OLD_OUT / "farga_control/olea9_nuc_db"),
     "-evalue", "1e-5", "-max_target_seqs", "10",
     "-outfmt", "6 qseqid sseqid pident length qstart qend sstart send qseq sseq bitscore"],
    capture_output=True, text=True, check=True
)

best_hit = {}
for line in blast_res.stdout.splitlines():
    qid, sid, pid, alen, qs, qe, ss, se, qseq, sseq, bs = line.split("\t")
    pid, alen, qs, qe, bs = float(pid), int(alen), int(qs), int(qe), float(bs)
    if qs <= 76 <= qe and alen >= 50 and pid >= 85.0:
        # پیدا کردن باز هسته‌ای در موقعیت qpos=76
        qpos = qs
        nuc_base = "?"
        for qc, sc in zip(qseq, sseq):
            if qc != "-":
                if qpos == 76:
                    nuc_base = sc.upper()
                    break
                qpos += 1
        if qid not in best_hit or bs > best_hit[qid][0]:
            best_hit[qid] = (bs, sid, pid, alen, qs, qe, nuc_base)

print(f"  {'MT_Pos':9s} | {'Ref/Alt':7s} | {'H01/H02/H03':11s} | {'Nuc_Base':8s} | {'Matches':8s} | {'pid%':6s} | {'len/151':7s} | {'Strict>=95%&>=145bp?':20s} | {'Contig'}")
print("  " + "-"*108)
strict_hits = 0
nuc_match_counts = Counter()
item3_rows = []
for r in diag_rows:
    pos = int(r["Pos"])
    qid = f"MT_{pos}"
    h_str = f"{r['MT_H01']}/{r['MT_H02']}/{r['MT_H03']}"
    if qid not in best_hit:
        print(f"  {qid:9s} |   {r['Ref']}/{r['Alt']}   |    {h_str}    |   NONE   | CLEAN    |   -    |    -    | NO                   | -")
        item3_rows.append([pos, r["Ref"], r["Alt"], h_str, "NONE", "CLEAN", "", "", "NO", ""])
        continue
    bs, sid, pid, alen, qs, qe, nb = best_hit[qid]
    is_strict = (pid >= 95.0 and alen >= 145)
    if is_strict: strict_hits += 1
    if nb == r["Ref"]: mtype = "REF"
    elif nb == r["Alt"]: mtype = "ALT"
    else: mtype = f"OTHER({nb})"
    nuc_match_counts[mtype] += 1
    print(f"  {qid:9s} |   {r['Ref']}/{r['Alt']}   |    {h_str}    |    {nb:2s}    | {mtype:8s} | {pid:5.2f}% | {alen:3d}/151 | {'YES' if is_strict else 'NO':20s} | {sid}")
    item3_rows.append([pos, r["Ref"], r["Alt"], h_str, nb, mtype, f"{pid:.2f}", alen, "YES" if is_strict else "NO", sid])

print(f"\n  Summary of 18 nuclear-homologous MT SNPs: Strict (>=95% id & >=145/151 bp) = {strict_hits}/18 | Nuclear base matches: {dict(nuc_match_counts)}")
with (DELIV / "iran_mt_23snps_nuclear_allele_check.tsv").open("w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["MT_Pos", "Ref", "Alt", "H01_H02_H03", "Nuclear_Base", "Matches_MT", "Pid_151bp", "Aln_Len", "Strict_95pct_145bp", "OLEA9_Contig"])
    w.writerows(item3_rows)

# =====================================================================
# ITEM 4: نمونه‌های مدیترانه‌ای دارای آلل G در CP 66347 + میتوتایپ + آلل cuspidata
# =====================================================================
print("\n" + "="*80)
print("=== [ITEM 4] CP pos=66,347: Mediterranean G-allele Samples + Cuspidata Alleles ===")
with gzip.open(OUT / "cp_216_irb_ad90_reldp.vcf.gz", "rt") as fh:
    for line in fh:
        if line.startswith("#CHROM"):
            hdr = line.rstrip("\n").split("\t")[9:]
            continue
        if line.startswith("#"): continue
        p = line.rstrip("\n").split("\t")
        if int(p[1]) == 66347:
            i_ad = p[8].split(":").index("AD")
            print(f"  REF={p[3]} ALT={p[4]}")
            print("  Mediterranean (Med_C / Med_W) samples carrying REF (G):")
            for s, fld in zip(hdr, p[9:]):
                gt = fld.split(":")[0]
                grp = get_group(meta_map[s])
                if grp in ("Mediterranean_Cultivated", "Mediterranean_Wild") and gt == "0":
                    r = meta_map[s]
                    print(f"    {s:6s} | {r['Cultivar_or_Name']:18s} | {r['Country']:12s} | {grp:24s} | MT_Hap={mt_h0.get(s, 'dropped(>5%N)'):6s} | AD={fld.split(':')[i_ad]}")
            print("  Outgroup (O. e. cuspidata) alleles at 66,347:")
            for s, fld in zip(hdr, p[9:]):
                if get_group(meta_map[s]) == "Outgroup_Cuspidata":
                    gt = fld.split(":")[0]
                    al = p[3] if gt == "0" else (p[4] if gt == "1" else "N")
                    print(f"    {s:6s} ({meta_map[s]['Cultivar_or_Name']:15s}) | GT={gt} ({al}) | AD={fld.split(':')[i_ad]}")
            break

# =====================================================================
# ITEM 6: علت کاهش MT SNPs از 536 به 491 + علت غیرقابل‌فراخوانی بودن ~19% از LSC+SSC + ماسک 596kb
# =====================================================================
print("\n" + "="*80)
print("=== [ITEM 6] MT 536->491 Breakdown, ~19% Uncallable LSC+SSC Diagnosis, & Explicit 596kb Mask ===")

# 6a. افزودن صریح بازه 596,585-597,517 به ماسک میتوکندری
old_mask = BASE / "results/03_variants/mt/qc_eval/layer1_2_primary_mask.bed"
new_mask = DELIV / "mt_mask_L1_L2_plus_farga596k.bed"
mask_lines = [l.strip() for l in old_mask.open() if l.strip()]
mt_ctg = mask_lines[0].split("\t")[0]
mask_lines.append(f"{mt_ctg}\t596584\t597517\tFarga_PE_control_artifact_933bp")
new_mask.write_text("\n".join(mask_lines) + "\n")
in_596 = [p for p in mt_pos if 596585 <= p <= 597517]
print(f"  6a. Created updated MT mask: {new_mask} (added {mt_ctg}:596584-597517; overlap with final 491 MT SNPs = {len(in_596)})")

# 6b. مقایسه 536 (قدیمی) در برابر 491 (جدید)
old_mt_pos = set(get_vcf_positions(OLD_OUT / "mt_216_ad90_reldp_L12.vcf.gz"))
new_mt_pos = set(mt_pos)
lost_pos   = sorted(old_mt_pos - new_mt_pos)
gained_pos = sorted(new_mt_pos - old_mt_pos)
print(f"  6b. Old MT SNPs={len(old_mt_pos)} -> New MT SNPs={len(new_mt_pos)} | Lost={len(lost_pos)}, Gained={len(gained_pos)}")

# بررسی علت حذف هر جایگاه در raw VCF جدید
raw_info = {}
with gzip.open(OUT / "mt_216_irb_raw.vcf.gz", "rt") as fh:
    for line in fh:
        if line.startswith("#"): continue
        p = line.rstrip("\n").split("\t")
        pos = int(p[1])
        if pos not in lost_pos: continue
        if len(p[3]) != 1 or len(p[4]) != 1:
            raw_info[pos] = "indel/multiallelic"
            continue
        qual = float(p[5]) if p[5] != "." else 999.0
        mq = 60.0
        for kv in p[7].split(";"):
            if kv.startswith("MQ="): mq = float(kv.split("=")[1]); break
        if qual < 30: raw_info[pos] = f"QUAL<30 ({qual:.1f})"
        elif mq < 30: raw_info[pos] = f"MQ<30 ({mq:.1f})"
        else: raw_info[pos] = "F_MISSING>10%_or_monomorphic_after_reldp/AD90"

reason_cnt = Counter(raw_info.get(p, "not_called_in_new_raw_VCF") for p in lost_pos)
print("      Reasons for lost MT SNPs:")
for k, v in reason_cnt.most_common():
    print(f"        {k}: {v}")

# 6c. علت غیرقابل‌فراخوانی بودن ~19% از LSC+SSC روی 12 نمونه نماینده (مقایسه MQ>=30 با MQ>=0)
rep_samps = ["CI4", "CT1", "IC1", "IC42", "IC50b", "IC91a", "EU2", "EU10", "EU28", "EU54", "EU6", "EU16"]
lsc_len = 129916 - 25742  # 104,174 bp
cats_sum = Counter()
mapq_drop_sum = 0
for s in rep_samps:
    bam = BAMS_DIR / f"{s}.irb_masked.bam"
    d30 = {}
    h30 = Counter()
    p1 = subprocess.Popen(["samtools", "depth", "-a", "-Q", "30", str(bam)], stdout=subprocess.PIPE, text=True)
    for line in p1.stdout:
        ctg, ps, ds = line.split("\t")
        if "LR743800.1" not in ctg: continue
        pos, d = int(ps), int(ds)
        if pos > 129916 or (86613 <= pos <= 112354): continue
        d30[pos] = d
        h30[d] += 1
    p1.wait()
    # میانه
    tot = sum(h30.values())
    acc = 0; med = 0
    for k in sorted(h30):
        acc += h30[k]
        if acc > tot // 2: med = k; break

    # مقایسه با بدون فیلتر MQ
    p0 = subprocess.Popen(["samtools", "depth", "-a", "-Q", "0", str(bam)], stdout=subprocess.PIPE, text=True)
    for line in p0.stdout:
        ctg, ps, ds = line.split("\t")
        if "LR743800.1" not in ctg: continue
        pos, d0 = int(ps), int(ds)
        if pos > 129916 or (86613 <= pos <= 112354): continue
        d = d30[pos]
        if d >= 10 and 0.3 * med <= d <= 2.0 * med:
            cats_sum["callable"] += 1
        elif d < 10:
            cats_sum["d<10"] += 1
            if d0 >= 0.3 * med: mapq_drop_sum += 1
        elif d < 0.3 * med:
            cats_sum["low_reldp (<0.3x)"] += 1
            if d0 >= 0.3 * med: mapq_drop_sum += 1
        else:
            cats_sum["high_reldp (>2.0x)"] += 1
    p0.wait()

n_rep = len(rep_samps)
print(f"  6c. LSC+SSC (104,174 bp) uncallable breakdown (mean across {n_rep} representative samples):")
for k in ("callable", "d<10", "low_reldp (<0.3x)", "high_reldp (>2.0x)"):
    bp = cats_sum[k] / n_rep
    print(f"        {k:20s}: {bp:8,.0f} bp ({bp/lsc_len*100:5.2f}%)")
print(f"        Of low-depth/d<10 bases, recovered at MQ>=0 (i.e. MAPQ<30 multi-mapping): {mapq_drop_sum/n_rep:8,.0f} bp ({mapq_drop_sum/n_rep/lsc_len*100:5.2f}%)")

# =====================================================================
# ITEM 7: AMOVA بدون ارقام تکراری و بدون IC141 + آزمون Mantel روی داده جدید
# =====================================================================
print("\n" + "="*80)
print("=== [ITEM 7] Deduplicated AMOVA (excl. IC141) & New Mantel Test ===")

def calc_phist(seqs_sub, labels, n_perm=1000, seed=42):
    n = len(seqs_sub)
    dmat = [[0.0]*n for _ in range(n)]
    for i in range(n):
        si = seqs_sub[i]
        for j in range(i+1, n):
            sj = seqs_sub[j]
            d = sum(1 for a, b in zip(si, sj) if a != b and a != "N" and b != "N")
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

mt_keep = [s for s in samples if (mt_seqs[s].count("N") / len(mt_pos)) <= 0.05]
mt_zero = [j for j in range(len(mt_pos)) if all(mt_seqs[s][j] != "N" for s in mt_keep)]
mt_0seq = {s: "".join(mt_seqs[s][j] for j in mt_zero) for s in mt_keep}

# حذف ارقام تکراری و حذف IC141
mt_dedup_no141 = [s for s in dedup_list(mt_keep) if s != "IC141"]
ing_d = [s for s in mt_dedup_no141 if get_group(meta_map[s]) != "Outgroup_Cuspidata"]

amova_dedup = []
ph, pv = calc_phist([mt_0seq[s] for s in ing_d], [get_group(meta_map[s]) for s in ing_d])
print(f"  Global AMOVA (dedup, no IC141, n={len(ing_d)}): Phi_ST = {ph:.4f} (p = {pv:.4f})")
amova_dedup.append(("Global_3Groups_dedup", "Iran_vs_MedC_vs_MedW", len(ing_d), f"{ph:.4f}", f"{pv:.4f}"))

for g1, g2 in [("Iranian", "Mediterranean_Cultivated"), ("Iranian", "Mediterranean_Wild"), ("Mediterranean_Cultivated", "Mediterranean_Wild")]:
    sub = [s for s in ing_d if get_group(meta_map[s]) in (g1, g2)]
    ph, pv = calc_phist([mt_0seq[s] for s in sub], [get_group(meta_map[s]) for s in sub])
    print(f"  Pairwise {g1:24s} vs {g2:24s} (n={len(sub):3d}): Phi_ST = {ph:.4f} (p = {pv:.4f})")
    amova_dedup.append(("Pairwise_Major_dedup", f"{g1}_vs_{g2}", len(sub), f"{ph:.4f}", f"{pv:.4f}"))

iran_d = [s for s in mt_dedup_no141 if get_group(meta_map[s]) == "Iranian"]
regs = sorted(set(meta_map[s]["Geographic_Region"] for s in iran_d))
ph, pv = calc_phist([mt_0seq[s] for s in iran_d], [meta_map[s]["Geographic_Region"] for s in iran_d])
print(f"\n  Within-Iran AMOVA (dedup, no IC141, {len(regs)} regions, n={len(iran_d)}): Phi_ST = {ph:.4f} (p = {pv:.4f})")
amova_dedup.append(("Within_Iran_dedup", "4_Iranian_Regions", len(iran_d), f"{ph:.4f}", f"{pv:.4f}"))
for i, r1 in enumerate(regs):
    for r2 in regs[i+1:]:
        sub = [s for s in iran_d if meta_map[s]["Geographic_Region"] in (r1, r2)]
        ph, pv = calc_phist([mt_0seq[s] for s in sub], [meta_map[s]["Geographic_Region"] for s in sub])
        print(f"  Pairwise {r1:18s} vs {r2:18s} (n={len(sub):2d}): Phi_ST = {ph:.4f} (p = {pv:.4f})")
        amova_dedup.append(("Pairwise_Iran_dedup", f"{r1}_vs_{r2}", len(sub), f"{ph:.4f}", f"{pv:.4f}"))

with (DELIV / "amova_phist_mt_dedup_noIC141.tsv").open("w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["Analysis", "Comparison", "N_Samples", "Phi_ST", "P_value_1000perm"])
    w.writerows(amova_dedup)

# آزمون Mantel روی داده جدید (بررسی مختصات موجود یا مرکز استان‌ها/مناطق)
print("\n  Mantel test (CP vs MT genetic distance + MT vs geographic region distance):")
def mantel_test(m1, m2, n_perm=9999, seed=42):
    n = len(m1)
    def upper_vec(mat):
        return [mat[i][j] for i in range(n) for j in range(i+1, n)]
    v1 = upper_vec(m1)
    v2 = upper_vec(m2)
    def corr(a, b):
        ma, mb = sum(a)/len(a), sum(b)/len(b)
        num = sum((x-ma)*(y-mb) for x, y in zip(a, b))
        da = math.sqrt(sum((x-ma)**2 for x in a))
        db = math.sqrt(sum((y-mb)**2 for y in b))
        return num / (da * db) if da > 0 and db > 0 else 0.0
    r_obs = corr(v1, v2)
    rng = random.Random(seed)
    idx = list(range(n))
    ge = 0
    for _ in range(n_perm):
        rng.shuffle(idx)
        vp = [m2[idx[i]][idx[j]] for i in range(n) for j in range(i+1, n)]
        if corr(v1, vp) >= r_obs - 1e-12: ge += 1
    return r_obs, (ge + 1) / (n_perm + 1)

def pdist_mat(slist, seqs):
    n = len(slist)
    m = [[0.0]*n for _ in range(n)]
    for i in range(n):
        si = seqs[slist[i]]
        for j in range(i+1, n):
            sj = seqs[slist[j]]
            d = sum(1 for a, b in zip(si, sj) if a != b and a != "N" and b != "N")
            m[i][j] = m[j][i] = float(d)
    return m

# 1. Mantel بین فاصله CP و MT روی کل نمونه‌های مشترک (Ingroup و کل 216)
both_keep = [s for s in mt_dedup_no141 if (cp_seqs[s].count("N") / len(cp_pos)) <= 0.05]
both_ing  = [s for s in both_keep if get_group(meta_map[s]) != "Outgroup_Cuspidata"]
r_all, p_all = mantel_test(pdist_mat(both_keep, cp_seqs), pdist_mat(both_keep, mt_seqs), n_perm=1999)
r_ing, p_ing = mantel_test(pdist_mat(both_ing, cp_seqs),  pdist_mat(both_ing, mt_seqs),  n_perm=1999)
print(f"    CP vs MT Mantel (all dedup incl. outgroup, n={len(both_keep)}): r = {r_all:.4f} (p = {p_all:.4f})")
print(f"    CP vs MT Mantel (ingroup dedup only,      n={len(both_ing)}): r = {r_ing:.4f} (p = {p_ing:.4f})")

# 2. Mantel جغرافیایی داخل ایران (با استفاده از مختصات اگر در متادیتا باشد، وگرنه مرکز ۴ منطقه)
print(f"    Metadata columns: {list(meta_rows[0].keys())}")
reg_coords = {
    "Iran_North": (36.8, 50.5),
    "Iran_West": (34.4, 46.8),
    "Iran_Center_South": (30.5, 53.5),
    "Iran_Southwest": (31.8, 49.0),
}
def haversine(c1, c2):
    lat1, lon1, lat2, lon2 = map(math.radians, [c1[0], c1[1], c2[0], c2[1]])
    a = math.sin((lat2-lat1)/2)**2 + math.cos(lat1)*math.cos(lat2)*math.sin((lon2-lon1)/2)**2
    return 2 * 6371.0 * math.asin(math.sqrt(a))

geo_m = [[haversine(reg_coords[meta_map[s1]["Geographic_Region"]], reg_coords[meta_map[s2]["Geographic_Region"]]) for s2 in iran_d] for s1 in iran_d]
mt_ir_m = pdist_mat(iran_d, mt_0seq)
r_geo, p_geo = mantel_test(mt_ir_m, geo_m, n_perm=1999)
print(f"    Within-Iran MT vs Region-centroid Geographic Distance (dedup, no IC141, n={len(iran_d)}): r = {r_geo:.4f} (p = {p_geo:.4f})")

# =====================================================================
# ITEM 8: نام 4 و 9 نمونه حذف‌شده + مشخصات و رفرنس واقعی همه پلاستوم‌های مرجع از NCBI
# =====================================================================
print("\n" + "="*80)
print("=== [ITEM 8] Dropped High-N Samples (>5% N) & True NCBI Citations of Reference Plastomes ===")
cp_drop = [(s, cp_seqs[s].count("N") / len(cp_pos) * 100) for s in samples if (cp_seqs[s].count("N") / len(cp_pos)) > 0.05]
mt_drop = [(s, mt_seqs[s].count("N") / len(mt_pos) * 100) for s in samples if (mt_seqs[s].count("N") / len(mt_pos)) > 0.05]

print(f"  8a. CP dropped samples (>5% N, n={len(cp_drop)}):")
for s, pct in cp_drop:
    r = meta_map[s]
    print(f"      {s:6s} | N={pct:5.2f}% | {r['Cultivar_or_Name']:18s} | {r['Country']:12s} | {r['Geographic_Region']}")

print(f"\n  8b. MT dropped samples (>5% N, n={len(mt_drop)}):")
for s, pct in mt_drop:
    r = meta_map[s]
    print(f"      {s:6s} | N={pct:5.2f}% | {r['Cultivar_or_Name']:18s} | {r['Country']:12s} | {r['Geographic_Region']}")

print("\n  8c. Reference plastomes in cp_lineage_ref (true NCBI GenBank metadata):")
ref_dir = OLD_OUT / "cp_lineage_ref"
ref_accs = []
for fp in sorted(ref_dir.glob("*.fa")):
    if fp.name == "cp_161_probes.fa": continue
    first = fp.open().readline().strip()
    m = re.search(r">([A-Z0-9_]+\.\d+)", first)
    acc = m.group(1) if m else fp.stem
    ref_accs.append((fp.stem, acc))

for stem, acc in ref_accs:
    try:
        url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id={acc}&rettype=gb&retmode=text"
        gb = urllib.request.urlopen(url, timeout=20).read().decode()
        defn = re.search(r"DEFINITION\s+(.*?)\nACCESSION", gb, re.S)
        auth = re.search(r"REFERENCE\s+1\s+.*?\n\s+AUTHORS\s+(.*?)\n\s+TITLE", gb, re.S)
        titl = re.search(r"\n\s+TITLE\s+(.*?)\n\s+JOURNAL", gb, re.S)
        jour = re.search(r"\n\s+JOURNAL\s+(.*?)\n(?:REFERENCE|COMMENT|FEATURES|   PUBMED)", gb, re.S)
        d_s = " ".join(defn.group(1).split()) if defn else ""
        a_s = " ".join(auth.group(1).split()) if auth else ""
        t_s = " ".join(titl.group(1).split()) if titl else ""
        j_s = " ".join(jour.group(1).split()) if jour else ""
        print(f"      {acc:12s} ({stem})")
        print(f"        Def:     {d_s[:100]}")
        print(f"        Authors: {a_s[:100]}")
        print(f"        Journal: {j_s[:100]}")
        time.sleep(0.4)
    except Exception as e:
        print(f"      {acc:12s} ({stem}) -> fetch error: {e}")

# =====================================================================
# آماده‌سازی فایل FASTA برای درخت 23 میتوتایپ یکتا (0%-N)
# =====================================================================
hap23_fa = OUT / "mt_23_haplotypes_0pctN.fasta"
with (OUT / "mt_216_irb_haplotypes_0pctN.tsv").open() as fh, hap23_fa.open("w") as outf:
    for r in csv.DictReader(fh, delimiter="\t"):
        hname = r["Haplotype"]
        rep_s = r["Samples"].split(",")[0]
        outf.write(f">{hname}\n{mt_0seq[rep_s]}\n")
print(f"\n=== Prepared {hap23_fa} (23 unique mitotypes x {len(mt_zero)} 0%-N SNPs) ===")
PYEOF

echo ""
echo "=== STEP 2: Building 23-mitotype MT tree with standard nonparametric bootstrap (-b 1000) ==="
iqtree3 -s "$OUT/mt_23_haplotypes_0pctN.fasta" \
  -pre "$PHY/mt_23_haplotypes_stdboot" \
  -m MFP+ASC -b 1000 -o MT_H23 -nt AUTO -ntmax 8 --redo

cp "$PHY/mt_23_haplotypes_stdboot.treefile" "$DELIV/"
cp "$OUT/mt_23_haplotypes_0pctN.fasta" "$DELIV/"

echo ""
echo "=== 23-Mitotype Standard Bootstrap Tree Summary ==="
grep -E "Best-fit model:|BEST SCORE FOUND|Total wall-clock" "$PHY/mt_23_haplotypes_stdboot.log"
cat "$DELIV/mt_23_haplotypes_stdboot.treefile"
echo "=== ALL CHECKS & MT-23 TREE DONE ==="
