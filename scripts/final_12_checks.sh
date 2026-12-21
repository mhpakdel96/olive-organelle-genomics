#!/bin/bash
set -euo pipefail
export PATH="/cfs/earth/scratch/xpkk/.conda/envs/olive_cp/bin:/cfs/earth/scratch/xpkk/tools/bin:$PATH"

BASE="/cfs/earth/scratch/xpkk/Olive_Organel"
FROZEN="$BASE/results/10_frozen_215"
OUT="$BASE/results/08_remapped_irb/final_call"
OLD="$BASE/results/07_final_216"
REF="$BASE/reference/irb_masked/OE9_chl-mit_IRbMasked.fa"
BAMS="$BASE/results/08_remapped_irb/bams"
RLIB="$BASE/tools/R_libs"
WORK="$BASE/results/08_remapped_irb/fastp_iran_test"
mkdir -p "$WORK"

echo "================================================================================"
echo "=== [ITEM 1a] Search for any Iranian trimming logs/scripts & BAM @PG headers ==="
find "$BASE" -maxdepth 4 \( -iname "*trim*" -o -iname "*fastp*" -o -iname "*clean*" \) 2>/dev/null | grep -viE "eu[0-9]|fastp_chk|fastp_res|fastp_sens|fastp_iran" | head -n 20 || true
for S in IC1 IC50b IC91a CI4; do
  ORIG="$(find "$BASE/results/01_mapping" -maxdepth 3 -name "${S}*.bam" 2>/dev/null | head -n 1 || true)"
  if [[ -n "$ORIG" ]]; then
    echo "  Sample $S original BAM: $ORIG"
    samtools view -H "$ORIG" | grep "^@PG" | head -n 2
  fi
done

echo ""
echo "================================================================================"
echo "=== [ITEM 3] Model & LogL of 14-Chlorotype Tree ==="
grep -E "Best-fit model:|BEST SCORE FOUND|Total wall-clock time for bootstrap" "$FROZEN/trees/cp_14_haplotypes_stdboot.log" | head -n 5

echo ""
echo "================================================================================"
echo "=== [ITEM 4] Exact BLAST Thresholds Used for MTPT vs Intra-MT Repeats ==="
grep -rn "blastn\|layer1_2_primary_mask\|mtpt\|pident" "$BASE/scripts/" 2>/dev/null | grep -v "final_12_checks" | head -n 40 || true

echo ""
echo "================================================================================"
echo "=== [ITEM 5] AMOVA Distance Verification (SNP count vs Squared SNP count in pegas) ==="
Rscript -e "
.libPaths(c('$RLIB', .libPaths()))
library(ape); library(pegas)
dna <- read.dna('$FROZEN/amova_mt_ingroup_dedup_no141.fasta', format='fasta')
grp <- read.delim('$FROZEN/amova_mt_ingroup_dedup_no141_groups.tsv', stringsAsFactors=FALSE)
dmat <- dist.dna(dna, model='N', pairwise.deletion=TRUE)
mg <- factor(grp\$Major_Group)
idx_ir <- which(grp\$Major_Group == 'Iranian')
d_ir <- as.dist(as.matrix(dmat)[idx_ir, idx_ir])
rg <- factor(grp\$Iran_Region[idx_ir])

for (sq in c(TRUE, FALSE)) {
  set.seed(42); r1 <- pegas::amova(dmat ~ mg, nperm=1000, is.squared=sq)
  p1 <- r1\$varcomp['mg','sigma2'] / (r1\$varcomp['mg','sigma2'] + r1\$varcomp['Error','sigma2'])
  set.seed(42); r2 <- pegas::amova(d_ir ~ rg, nperm=1000, is.squared=sq)
  p2 <- r2\$varcomp['rg','sigma2'] / (r2\$varcomp['rg','sigma2'] + r2\$varcomp['Error','sigma2'])
  lbl <- ifelse(sq, 'is.squared=TRUE  (raw SNP count = Hamming, Excoffier 1992)', 'is.squared=FALSE (squared SNP count = d^2)')
  cat(sprintf('  %s:\n    Global Phi_ST = %.4f (p=%.4f) | Within-Iran Phi_ST = %.4f (p=%.4f)\n',
      lbl, p1, r1\$varcomp['mg','P.value'], p2, r2\$varcomp['rg','P.value']))
}
"

echo ""
echo "================================================================================"
echo "=== Running Python Checks for ITEMS 2, 6, 7, 8, 9, 10, 11, 12 ==="
python3 - << 'PYEOF'
import csv
import gzip
import math
import re
import statistics
import subprocess
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

BASE   = Path("/cfs/earth/scratch/xpkk/Olive_Organel")
FROZEN = BASE / "results/10_frozen_215"
OUT    = BASE / "results/08_remapped_irb/final_call"
OLD    = BASE / "results/07_final_216"
BAMS   = BASE / "results/08_remapped_irb/bams"
FAI    = BASE / "reference/irb_masked/OE9_chl-mit_IRbMasked.fa.fai"

meta_215 = [r for r in csv.DictReader((OLD / "olive_216_metadata.tsv").open(), delimiter="\t") if r["Sample_ID"] != "EU103"]
meta_map = {r["Sample_ID"]: r for r in meta_215}
s215     = [r["Sample_ID"] for r in meta_215]

def get_group(r):
    if "cuspidata" in r["Taxon_Subspecies"].lower() or r["Geographic_Region"] == "Outgroup_Cuspidata":
        return "Outgroup_Cuspidata"
    if r["Country"] == "Iran": return "Iranian"
    if "wild" in r["Status"].lower() or "wild" in r["Cultivar_or_Name"].lower() or "oleaster" in r["Status"].lower():
        return "Mediterranean_Wild"
    return "Mediterranean_Cultivated"

def norm_cult(s):
    return "".join(ch for ch in s.lower() if ch.isalnum())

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

def load_hap_tsv(path):
    s2h, h2m = {}, {}
    with path.open() as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            mems = r["Samples"].split(",")
            h2m[r["Haplotype"]] = mems
            for m in mems: s2h[m] = r["Haplotype"]
    return s2h, h2m

cp_s2h0, cp_h2m0 = load_hap_tsv(FROZEN / "cp_215_haplotypes_0pctN.tsv")
mt_s2h0, mt_h2m0 = load_hap_tsv(FROZEN / "mt_215_haplotypes_0pctN.tsv")

# =====================================================================
# [ITEM 2] چند تا از 193 SNP کلروپلاست در IRa هستند؟
# =====================================================================
print("\n=== [ITEM 2] CP 193 SNPs Genomic Compartment Breakdown (LSC / IRa / SSC) ===")
lsc = sum(1 for r in cp_recs if 1 <= r[0] <= 86612)
ira = sum(1 for r in cp_recs if 86613 <= r[0] <= 112354)
ssc = sum(1 for r in cp_recs if 112355 <= r[0] <= 129916)
irb = sum(1 for r in cp_recs if r[0] > 129916)
print(f"  Total CP SNPs = {len(cp_recs)} | LSC (1-86,612) = {lsc} | IRa (86,613-112,354) = {ira} | SSC (112,355-129,916) = {ssc} | >129,916 (IRb) = {irb}")

# =====================================================================
# [ITEM 6] معیار تقسیم 4 منطقه ایران و فهرست استان‌های هر منطقه
# =====================================================================
print("\n=== [ITEM 6] Iranian 4 Geographic Regions & Provinces/Localities per Region (n=106) ===")
reg_prov = defaultdict(Counter)
for r in meta_215:
    if get_group(r) == "Iranian":
        reg_prov[r["Geographic_Region"]][r["Province_or_Locality"]] += 1
for reg in sorted(reg_prov):
    tot = sum(reg_prov[reg].values())
    plist = ", ".join(f"{p} ({c})" for p, c in reg_prov[reg].most_common())
    print(f"  {reg:20s} (n={tot:2d}): {plist}")

# =====================================================================
# [ITEM 7] بررسی H02, H03, H22 در AD>=95% و N<=1% (آیا فقط در ایرانند و همان 70 نمونه؟)
# =====================================================================
print("\n=== [ITEM 7] Strict Verification of MT_H02, H03, H22 under N<=1% and AD>=95% ===")
mt_seqs = {s: "".join(r[1] if g == "0" else (r[2] if g == "1" else "N") for r, g in zip(mt_recs, [rec[3][i] for rec in mt_recs])) for i, s in enumerate(mt_hdr)}
mt_keep = [s for s in mt_hdr if (mt_seqs[s].count("N") / len(mt_recs)) <= 0.05]

# ساخت ماتریس AD>=95%
mt_ad95 = {s: [] for s in mt_hdr}
for pos, ref, alt, gts, ads in mt_recs:
    for s, g, ad in zip(mt_hdr, gts, ads):
        if g not in ("0", "1") or ad == "." or "," not in ad:
            mt_ad95[s].append("N"); continue
        a0, a1 = map(int, ad.split(",")[:2])
        tot = a0 + a1
        if tot < 10: mt_ad95[s].append("N"); continue
        if g == "0" and a0 / tot >= 0.95: mt_ad95[s].append(ref)
        elif g == "1" and a1 / tot >= 0.95: mt_ad95[s].append(alt)
        else: mt_ad95[s].append("N")
mt_ad95 = {s: "".join(v) for s, v in mt_ad95.items()}

mt_1cols_90 = [j for j in range(len(mt_recs)) if (sum(1 for s in mt_keep if mt_seqs[s][j] == "N") / len(mt_keep)) <= 0.01]
mt_1cols_95 = [j for j in range(len(mt_recs)) if (sum(1 for s in mt_keep if mt_ad95[s][j] == "N") / len(mt_keep)) <= 0.01]

def cluster_1pct(seqs, keep_s, cols):
    full = defaultdict(list); part = []
    for s in keep_s:
        sub = "".join(seqs[s][j] for j in cols)
        if "N" not in sub: full[sub].append(s)
        else: part.append((s, sub))
    amb = []
    for s, sub in part:
        ms = [hs for hs in full if all(a == b or a == "N" for a, b in zip(sub, hs))]
        if len(ms) == 1: full[ms[0]].append(s)
        elif len(ms) == 0: full[sub].append(s)
        else: amb.append(s)
    return list(full.values()), amb

for mode, sqs, cols in [
    (f"AD>=90%, N<=1% ({len(mt_1cols_90)} sites)", mt_seqs, mt_1cols_90),
    (f"AD>=95%, N<=1% ({len(mt_1cols_95)} sites)", mt_ad95, mt_1cols_95),
]:
    grps, amb = cluster_1pct(sqs, mt_keep, cols)
    print(f"  Mode: {mode} | Total haplotypes={len(grps)} | Ambiguous={len(amb)} {amb[:5]}")
    for target in ["MT_H02", "MT_H03", "MT_H22"]:
        orig_set = set(mt_h2m0[target])
        matches = [g for g in grps if set(g) & orig_set]
        for idx, g in enumerate(matches, 1):
            ir_n = sum(1 for m in g if get_group(meta_map[m]) == "Iranian")
            non_ir = [m for m in g if get_group(meta_map[m]) != "Iranian"]
            other_h = Counter(mt_s2h0[m] for m in g)
            print(f"    {target} cluster #{idx}: n={len(g)} (Iran={ir_n}, NonIran={non_ir}) | 0%-N composition={dict(other_h)}")

# =====================================================================
# [ITEM 9] تأیید مجدد اعداد کلیدی روی فریز 215
# =====================================================================
print("\n=== [ITEM 9] Re-verification of Key Numbers on Frozen 215 Dataset ===")
diag23_rows = list(csv.DictReader((OLD / "iran_mt_diagnostic_snps.tsv").open(), delimiter="\t"))
diag23_pos  = [int(r["Pos"]) for r in diag23_rows]
clean5_pos  = [6856, 221156, 411939, 543236, 552414]
mt_pos_idx  = {r[0]: j for j, r in enumerate(mt_recs)}

in_frozen = [p for p in diag23_pos if p in mt_pos_idx]
print(f"  9a. 23 diagnostic Iranian MT SNPs present in frozen 473 MT VCF: {len(in_frozen)}/23 (Clean 5 present: {sum(1 for p in clean5_pos if p in mt_pos_idx)}/5)")

# محاسبه اجماع H01/H02/H03/H22 در 23 SNP روی فریز 215
def cons_at(mems, pos_list):
    out = {}
    for p in pos_list:
        j = mt_pos_idx[p]
        als = [mt_seqs[m][j] for m in mems if mt_seqs[m][j] != "N"]
        out[p] = Counter(als).most_common(1)[0][0]
    return out

c_h = {h: cons_at([m for m in mt_h2m0[h] if get_group(meta_map[m]) == "Iranian"], diag23_pos) for h in ["MT_H01", "MT_H02", "MT_H03", "MT_H22"]}
for h1, h2 in [("MT_H01", "MT_H02"), ("MT_H01", "MT_H03"), ("MT_H02", "MT_H03"), ("MT_H02", "MT_H22")]:
    d23 = sum(1 for p in diag23_pos if c_h[h1][p] != c_h[h2][p])
    d5  = sum(1 for p in clean5_pos if c_h[h1][p] != c_h[h2][p])
    print(f"      Pairwise {h1} vs {h2}: {d23} SNPs (of 23) | {d5} CLEAN SNPs (of 5)")

# بررسی 66,347 در فریز 215
rec66 = [r for r in cp_recs if r[0] == 66347][0]
g_by_grp = Counter()
g_e1_med = []
for s, g in zip(cp_hdr, rec66[3]):
    if g == "0":  # REF = G
        grp = get_group(meta_map[s])
        g_by_grp[grp] += 1
        if grp in ("Mediterranean_Cultivated", "Mediterranean_Wild") and cp_s2h0.get(s) in ("CP_H01", "CP_H05"):
            g_e1_med.append(s)
print(f"  9b. CP pos=66,347 G-allele counts (frozen 215): {dict(g_by_grp)} | Mediterranean E1 cultivars with G = {len(g_e1_med)}")

# =====================================================================
# [ITEM 12] فهرست کامل ارقام تکراری و نمونه نگه داشته شده در dedup + بررسی صفر بودن تفاوت جفت‌های تکراری
# =====================================================================
print("\n=== [ITEM 12 & 9c] Complete List of Duplicate Cultivars, Kept vs Excluded in Dedup, & Pairwise Diffs ===")
cult_groups = defaultdict(list)
for r in meta_215:
    s = r["Sample_ID"]
    c = norm_cult(r["Cultivar_or_Name"])
    if c and not c.startswith("wild") and not c.startswith("ic") and not c.startswith("ct"):
        cult_groups[c].append(s)

cp_seqs = {s: "".join(r[1] if g == "0" else (r[2] if g == "1" else "N") for r, g in zip(cp_recs, [rec[3][i] for rec in cp_recs])) for i, s in enumerate(cp_hdr)}
cp_keep_set = {s for s in cp_hdr if (cp_seqs[s].count("N") / len(cp_recs)) <= 0.05}
mt_keep_set = set(mt_keep)

dup_cults = {c: ms for c, ms in sorted(cult_groups.items()) if len(ms) > 1}
print(f"  Total duplicate cultivar groups (normalized name): {len(dup_cults)} (total redundant samples removed in dedup = {sum(len(ms)-1 for ms in dup_cults.values())})")
for c, ms in dup_cults.items():
    kept_cp = next((m for m in ms if m in cp_keep_set), "NONE")
    kept_mt = next((m for m in ms if m in mt_keep_set), "NONE")
    # محاسبه بیشترین تفاوت در CP و MT بین اعضای گروه
    max_cp_d = max((sum(1 for a,b in zip(cp_seqs[ms[i]], cp_seqs[ms[j]]) if a!=b and a!='N' and b!='N')
                    for i in range(len(ms)) for j in range(i+1, len(ms))), default=0)
    max_mt_d = max((sum(1 for a,b in zip(mt_seqs[ms[i]], mt_seqs[ms[j]]) if a!=b and a!='N' and b!='N')
                    for i in range(len(ms)) for j in range(i+1, len(ms))), default=0)
    desc = ", ".join(f"{m}({meta_map[m]['Cultivar_or_Name']}|{meta_map[m]['Country']}|CP:{cp_s2h0.get(m,'drop')}|MT:{mt_s2h0.get(m,'drop')})" for m in ms)
    print(f"  [{c:20s}] Kept_CP={kept_cp:5s} Kept_MT={kept_mt:5s} | maxDiff CP={max_cp_d:2d}, MT={max_mt_d:2d} | {desc}")

# =====================================================================
# [ITEM 10] انتساب IC4b, IC12, IC38, IC87 با 5 SNP پاک
# =====================================================================
print("\n=== [ITEM 10] Assignment of Dropped Iranian Samples (IC4b, IC12, IC38, IC87) Using 5 CLEAN MT SNPs ===")
# خواندن مستقیم از raw VCF تا حتی اگر reldp/AD90 ماسک کرده باشد AD واقعی را ببینیم
raw_c5 = {}
with gzip.open(OUT / "mt_216_irb_raw.vcf.gz", "rt") as fh:
    for l in fh:
        if l.startswith("#CHROM"): rhdr = l.rstrip("\n").split("\t")[9:]; continue
        if l.startswith("#"): continue
        p = l.rstrip("\n").split("\t")
        pos = int(p[1])
        if pos not in clean5_pos: continue
        i_ad = p[8].split(":").index("AD")
        raw_c5[pos] = (p[3], p[4], {s: (f.split(":")[0], f.split(":")[i_ad]) for s, f in zip(rhdr, p[9:])})

print("  Reference 5-CLEAN profiles: H01=C,A,C,G,T | H02/H22=A,C,C,A,G | H03=A,A,A,A,T")
for s in ["IC4b", "IC12", "IC38", "IC87"]:
    als = []
    det = []
    for pos in clean5_pos:
        ref, alt, smap = raw_c5[pos]
        gt, ad = smap[s]
        vals = [int(x) for x in ad.split(",")] if ad != "." else [0, 0]
        dp = sum(vals)
        if dp >= 10 and max(vals)/dp >= 0.90:
            al = ref if vals[0] == max(vals) else alt.split(",")[0]
        else:
            al = "N"
        als.append(al)
        det.append(f"{pos}:{al}({ad})")
    prof = "".join(als)
    # تطبیق با سه پروفایل
    profs = {"MT_H01": "CACGT", "MT_H02/H22": "ACCAG", "MT_H03": "AAAAT"}
    best = [k for k, v in profs.items() if all(a == b or a == "N" for a, b in zip(prof, v))]
    print(f"  {s:5s} ({meta_map[s]['Cultivar_or_Name']:15s}, {meta_map[s]['Geographic_Region']:14s}) -> {prof} => {best} | {' ; '.join(det)}")

# =====================================================================
# [ITEM 8] غربال اختلاط برای هر 215 نمونه (جایگاه‌های تشخیصی E1/E2/E3/cuspidata و 23 SNP ایران)
# =====================================================================
print("\n=== [ITEM 8] Admixture Screen Across ALL 215 Samples (Diagnostic CP Lineage & 23 MT Iranian Sites) ===")
# تعیین جایگاه‌های تشخیصی تبارهای CP از روی 157 سایت 0%-N
cp_0cols = [j for j in range(len(cp_recs)) if all(cp_seqs[s][j] != "N" for s in cp_hdr if s in cp_keep_set)]
cp_diag_pos = set(cp_recs[j][0] for j in cp_0cols)  # همه 157 سایت 0%-N تشخیصی تبارهای E1/E2/E3/cuspidata هستند

def scan_maf_raw(raw_vcf, target_pos_set):
    maf_sum = Counter(); site_cnt = Counter(); n_ge5 = Counter(); n_ge2 = Counter()
    with gzip.open(raw_vcf, "rt") as fh:
        for l in fh:
            if l.startswith("#CHROM"): hdr = l.rstrip("\n").split("\t")[9:]; continue
            if l.startswith("#"): continue
            p = l.rstrip("\n").split("\t")
            pos = int(p[1])
            if pos not in target_pos_set: continue
            fmt = p[8].split(":")
            if "AD" not in fmt: continue
            i_ad = fmt.index("AD")
            for s, f in zip(hdr, p[9:]):
                if s not in meta_map: continue
                ad = f.split(":")[i_ad]
                if ad == "." or "," not in ad: continue
                vals = [int(x) for x in ad.split(",")]
                dp = sum(vals)
                if dp < 10: continue
                maf = (dp - max(vals)) / dp
                maf_sum[s] += maf
                site_cnt[s] += 1
                if maf >= 0.05: n_ge5[s] += 1
                if maf >= 0.02: n_ge2[s] += 1
    return maf_sum, site_cnt, n_ge5, n_ge2

cp_ms, cp_sc, cp_g5, cp_g2 = scan_maf_raw(OUT / "cp_216_irb_raw.vcf.gz", cp_diag_pos)
mt_ms, mt_sc, mt_g5, mt_g2 = scan_maf_raw(OUT / "mt_216_irb_raw.vcf.gz", set(diag23_pos))

admix_rows = []
for s in s215:
    c_mean = (cp_ms[s] / cp_sc[s]) if cp_sc[s] else 0.0
    m_mean = (mt_ms[s] / mt_sc[s]) if mt_sc[s] else 0.0
    admix_rows.append((s, get_group(meta_map[s]), meta_map[s]["Cultivar_or_Name"], c_mean, cp_g5[s], cp_g2[s], cp_sc[s], m_mean, mt_g5[s], mt_g2[s], mt_sc[s]))

with (FROZEN / "admixture_screen_215.tsv").open("w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["Sample_ID", "Group", "Cultivar", "CP_157diag_MeanMAF", "CP_Sites_MAF_ge5pct", "CP_Sites_MAF_ge2pct", "CP_Sites_Tested",
                "MT_23diag_MeanMAF", "MT_Sites_MAF_ge5pct", "MT_Sites_MAF_ge2pct", "MT_Sites_Tested"])
    for r in admix_rows:
        w.writerow([r[0], r[1], r[2], f"{r[3]:.5f}", r[4], r[5], r[6], f"{r[7]:.5f}", r[8], r[9], r[10]])

print(f"  Saved full table: {FROZEN / 'admixture_screen_215.tsv'}")
print(f"  CP (157 lineage-diagnostic sites): median meanMAF={statistics.median(r[3] for r in admix_rows):.5f}, max={max(r[3] for r in admix_rows):.5f}")
print("  Top 10 samples by CP mean MAF:")
for r in sorted(admix_rows, key=lambda x: -x[3])[:10]:
    print(f"    {r[0]:6s} ({r[1]:24s}, {r[2]:18s}) | CP_meanMAF={r[3]*100:5.2f}% (sites>=5%: {r[4]:2d}, >=2%: {r[5]:2d}) | MT23_meanMAF={r[7]*100:5.2f}% (>=5%: {r[8]:2d})")

print(f"\n  MT (23 Iranian diagnostic sites): median meanMAF={statistics.median(r[7] for r in admix_rows):.5f}, max={max(r[7] for r in admix_rows):.5f}")
print("  Top 10 samples by MT-23 mean MAF:")
for r in sorted(admix_rows, key=lambda x: -x[7])[:10]:
    print(f"    {r[0]:6s} ({r[1]:24s}, {r[2]:18s}) | MT23_meanMAF={r[7]*100:5.2f}% (sites>=5%: {r[8]:2d}, >=2%: {r[9]:2d}) | CP_meanMAF={r[3]*100:5.2f}% (>=5%: {r[4]:2d})")

# =====================================================================
# [ITEM 11] عمق نسبی قطعه 14kb (456,000-470,000) برای هر 215 نمونه + خوانش‌های split در دو مرز
# =====================================================================
print("\n=== [ITEM 11] Relative Depth of 14-kb Segment (456,000-470,000 bp) Across 215 Samples & Boundary Split Reads ===")
mt_ctg = [l.split("\t")[0] for l in FAI.open() if "LR743801.1" in l][0]
bed_14k = Path("/tmp/mt_14kb_456_470.bed")
bed_14k.write_text(f"{mt_ctg}\t455999\t470000\n")
bed_bnd = Path("/tmp/mt_14kb_bounds.bed")
bed_bnd.write_text(f"{mt_ctg}\t455500\t456500\n{mt_ctg}\t469500\t470500\n")

depth_rows = {r["Sample_ID"]: float(r["MT_Med"]) for r in csv.DictReader((OUT / "sample_depths_and_callable_216.tsv").open(), delimiter="\t")}

def calc_14k_depth(s):
    bam = BAMS / f"{s}.irb_masked.bam"
    res = subprocess.run(["samtools", "depth", "-a", "-Q", "30", "-b", str(bed_14k), str(bam)],
                         capture_output=True, text=True, check=True)
    ds = [int(l.split("\t")[2]) for l in res.stdout.splitlines()]
    med14 = statistics.median(ds) if ds else 0.0
    mean14 = statistics.mean(ds) if ds else 0.0
    mt_m = depth_rows[s]
    rel = med14 / mt_m if mt_m > 0 else 0.0
    return s, mt_m, med14, mean14, rel

res14 = []
with ProcessPoolExecutor(max_workers=12) as ex:
    for row in ex.map(calc_14k_depth, s215):
        res14.append(row)

with (FROZEN / "mt_14kb_456k_470k_reldepth_215.tsv").open("w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["Sample_ID", "Group", "Cultivar", "MT_Haplotype_0pctN", "MT_Median_Depth", "Seg14kb_Median_Depth", "Seg14kb_Mean_Depth", "Seg14kb_Relative_Depth"])
    for s, mt_m, med14, mean14, rel in res14:
        w.writerow([s, get_group(meta_map[s]), meta_map[s]["Cultivar_or_Name"], mt_s2h0.get(s, "Dropped"), f"{mt_m:.1f}", f"{med14:.1f}", f"{mean14:.1f}", f"{rel:.3f}"])

by_hap = defaultdict(list)
for s, mt_m, med14, mean14, rel in res14:
    by_hap[mt_s2h0.get(s, "Dropped")].append((rel, s))

print(f"  Saved 215-sample 14-kb table: {FROZEN / 'mt_14kb_456k_470k_reldepth_215.tsv'}")
print("  Relative depth (456,000-470,000 / MT_Med) by MT Haplotype:")
for h in sorted(by_hap, key=lambda x: -len(by_hap[x])):
    vals = [v for v, _ in by_hap[h]]
    print(f"    {h:8s} (n={len(vals):2d}): median={statistics.median(vals):.3f} | min={min(vals):.3f} | max={max(vals):.3f}")

# بررسی خوانش‌های split (تگ SA:Z:) و soft-clip در دو مرز 456,000 و 470,000 روی 6 نمونه نماینده (2 تا از H01, H02, H03)
rep_split = []
for h in ["MT_H01", "MT_H02", "MT_H03"]:
    ir_m = [m for m in mt_h2m0[h] if get_group(meta_map[m]) == "Iranian"]
    rep_split.extend([(h, m) for m in ir_m[:2]])

print("\n  Split reads (SA:Z:) & soft-clipped breakpoints near 456,000 and 470,000 bp (representative H01/H02/H03 samples):")
for h, s in rep_split:
    bam = BAMS / f"{s}.irb_masked.bam"
    res = subprocess.run(["samtools", "view", "-q", "30", "-L", str(bed_bnd), str(bam)],
                         capture_output=True, text=True, check=True)
    sa_partners = Counter()
    clip_pos = Counter()
    n_sa = 0
    for l in res.stdout.splitlines():
        sp = l.split("\t")
        pos = int(sp[3]); cig = sp[5]
        # soft-clip positions
        if "S" in cig:
            m = re.match(r"^(\d+)S", cig)
            if m and int(m.group(1)) >= 15: clip_pos[pos] += 1
            m2 = re.search(r"(\d+)S$", cig)
            if m2 and int(m2.group(1)) >= 15:
                ref_span = sum(int(x) for x in re.findall(r"(\d+)[MDN=X]", cig))
                clip_pos[pos + ref_span] += 1
        for tag in sp[11:]:
            if tag.startswith("SA:Z:"):
                n_sa += 1
                for part in tag[5:].rstrip(";").split(";"):
                    ps = part.split(",")
                    if len(ps) >= 3:
                        sa_partners[(ps[0], (int(ps[1]) // 1000) * 1000, ps[2])] += 1
    top_sa = [(f"{c}:{kb}kb({st})", cnt) for (c, kb, st), cnt in sa_partners.most_common(4)]
    top_cl = clip_pos.most_common(4)
    print(f"    {h} {s:6s}: SA_reads={n_sa:3d} | top_SA_partners={top_sa} | top_clip_coords={top_cl}")
PYEOF

echo ""
echo "================================================================================"
echo "=== [ITEM 1b] fastp Sensitivity Test on 4 Iranian Samples (from H01, H02, H03) ==="
# انتخاب خودکار 4 نمونه ایرانی (1 از H01، 2 از H02، 1 از H03)
IR4=$(python3 - << 'PYEOF'
import csv
from pathlib import Path
FROZEN = Path("/cfs/earth/scratch/xpkk/Olive_Organel/results/10_frozen_215")
OLD    = Path("/cfs/earth/scratch/xpkk/Olive_Organel/results/07_final_216")
meta   = {r["Sample_ID"]: r for r in csv.DictReader((OLD / "olive_216_metadata.tsv").open(), delimiter="\t")}
h2m    = {r["Haplotype"]: r["Samples"].split(",") for r in csv.DictReader((FROZEN / "mt_215_haplotypes_0pctN.tsv").open(), delimiter="\t")}
picks  = []
for h, k in [("MT_H01", 1), ("MT_H02", 2), ("MT_H03", 1)]:
    ir = [m for m in h2m[h] if meta[m]["Country"] == "Iran"]
    picks.extend(ir[:k])
print(" ".join(picks))
PYEOF
)
echo "  Selected 4 Iranian samples (H01, H02, H02, H03): $IR4"

for S in $IR4; do
  samtools collate -@ 4 -u -O "$BAMS/${S}.irb_masked.bam" "$WORK/col_${S}" \
    | samtools fastq -@ 4 -1 "$WORK/${S}_r1.fq.gz" -2 "$WORK/${S}_r2.fq.gz" -0 /dev/null -s /dev/null -n 2>/dev/null
  fastp -i "$WORK/${S}_r1.fq.gz" -I "$WORK/${S}_r2.fq.gz" \
        -o "$WORK/${S}_fp_1.fq.gz" -O "$WORK/${S}_fp_2.fq.gz" \
        -w 8 --detect_adapter_for_pe -q 20 -u 30 -l 50 \
        -h "$WORK/${S}_fp.html" -j "$WORK/${S}_fp.json" 2>/dev/null
  bwa-mem2 mem -t 8 -R "@RG\tID:${S}\tSM:${S}\tPL:ILLUMINA" "$REF" \
    "$WORK/${S}_fp_1.fq.gz" "$WORK/${S}_fp_2.fq.gz" 2>/dev/null \
    | samtools fixmate -m -u -@ 2 - - \
    | samtools view -u -G 12 -@ 2 - \
    | samtools sort -@ 4 -m 1G -T "$WORK/tmp_${S}" -o "$WORK/${S}.fastp_strict.bam" -
  samtools index "$WORK/${S}.fastp_strict.bam"
  rm -f "$WORK/${S}_r"*.fq.gz "$WORK/${S}_fp_"*.fq.gz
done

python3 - $IR4 << 'PYEOF'
import gzip, subprocess, sys
from pathlib import Path

BASE   = Path("/cfs/earth/scratch/xpkk/Olive_Organel")
REF    = BASE / "reference/irb_masked/OE9_chl-mit_IRbMasked.fa"
WORK   = BASE / "results/08_remapped_irb/fastp_iran_test"
FROZEN = BASE / "results/10_frozen_215"
samps  = sys.argv[1:]

for org, vcf_gz in [("CP", FROZEN / "cp_215_frozen.vcf.gz"), ("MT", FROZEN / "mt_215_frozen_biallelic.vcf.gz")]:
    sites = []
    with gzip.open(vcf_gz, "rt") as fh:
        for l in fh:
            if l.startswith("#CHROM"): hdr = l.rstrip("\n").split("\t")[9:]; continue
            if l.startswith("#"): continue
            p = l.rstrip("\n").split("\t")
            sites.append((p[0], int(p[1]), p[3], p[4], {s: f.split(":")[0] for s, f in zip(hdr, p[9:])}))
    reg_f = WORK / f"{org}_sites.tsv"
    reg_f.write_text("".join(f"{c}\t{pos}\n" for c, pos, *_ in sites))
    print(f"  --- {org} ({len(sites)} frozen sites) ---")
    for s in samps:
        bam = WORK / f"{s}.fastp_strict.bam"
        cmd = f"bcftools mpileup -f {REF} -q 30 -Q 20 -T {reg_f} -a FORMAT/AD,FORMAT/DP -Ou {bam} | bcftools call -m --ploidy 1 -Ov"
        res = subprocess.run(cmd, shell=True, capture_output=True, text=True, check=True)
        new_gt = {}
        for l in res.stdout.splitlines():
            if l.startswith("#"): continue
            p = l.split("\t")
            pos = int(p[1])
            fmt, fld = p[8].split(":"), p[9].split(":")
            ad = fld[fmt.index("AD")] if "AD" in fmt else "."
            if ad == ".": new_gt[pos] = "."; continue
            vals = [int(x) for x in ad.split(",")]
            dp = sum(vals)
            if dp < 10 or (max(vals) / dp) < 0.90: new_gt[pos] = "."
            else:
                al_list = [p[3]] + ([] if p[4] == "." else p[4].split(","))
                idx = vals.index(max(vals))
                new_gt[pos] = al_list[idx] if idx < len(al_list) else "."
        same = diff = prev_n = newly_n = 0
        dpos = []
        for c, pos, ref, alt, gts in sites:
            og = gts[s]
            o_al = ref if og == "0" else (alt if og == "1" else ".")
            n_al = new_gt.get(pos, ".")
            if o_al == n_al: same += 1
            elif o_al == ".": prev_n += 1
            elif n_al == ".": newly_n += 1
            else: diff += 1; dpos.append((pos, o_al, n_al))
        print(f"  {s:6s} | IDENTICAL={same:3d}/{len(sites)} | DISCORDANT={diff} | prevN->called={prev_n} | called->N={newly_n} | diffs={dpos[:3]}")
PYEOF

echo ""
echo "=== ALL 12 CHECKS COMPLETED ==="
