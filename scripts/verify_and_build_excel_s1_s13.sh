#!/bin/bash
set -euo pipefail
export PATH="/cfs/earth/scratch/xpkk/.conda/envs/olive_cp/bin:/cfs/earth/scratch/xpkk/tools/bin:$PATH"

BASE="/cfs/earth/scratch/xpkk/Olive_Organel"
FROZEN="$BASE/results/10_frozen_215"
PYLIB="$BASE/tools/py_libs"
RLIB="$BASE/tools/R_libs"
mkdir -p "$PYLIB" "$FROZEN/annotations" "$FROZEN/popart" "$FROZEN/itol"
export PYTHONPATH="$PYLIB:${PYTHONPATH:-}"

# نصب openpyxl در مسیر پروژه در صورت نیاز
if ! python3 -c "import openpyxl" 2>/dev/null; then
  echo "Installing openpyxl into $PYLIB..."
  pip install --quiet --target "$PYLIB" openpyxl
fi

# دانلود جدول ویژگی‌های ژنومی (Feature Table) از NCBI برای LR743800.1 و LR743801.1
for ACC in LR743800.1 LR743801.1; do
  FT="$FROZEN/annotations/${ACC}.ft.txt"
  if [[ ! -s "$FT" ]]; then
    echo "Fetching NCBI feature table for $ACC..."
    curl -sSL "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=${ACC}&rettype=ft&retmode=text" -o "$FT"
  fi
done

python3 - << 'PYEOF'
import csv
import gzip
import math
import random
import re
import statistics
from collections import Counter, defaultdict
from pathlib import Path
import openpyxl
from openpyxl.styles import Font, PatternFill, Alignment
from openpyxl.utils import get_column_letter

BASE      = Path("/cfs/earth/scratch/xpkk/Olive_Organel")
FROZEN    = BASE / "results/10_frozen_215"
OLD       = BASE / "results/07_final_216"
OUT       = BASE / "results/08_remapped_irb/final_call"
DELIV_OLD = BASE / "results/09_final_deliverables"

# =====================================================================
# 1. پارسر جدول ویژگی‌های NCBI (ژن / بین‌ژنی) برای CP و MT
# =====================================================================
def parse_ncbi_ft(ft_path):
    feats = []
    cur_type = None
    cur_ivs  = []
    cur_qual = {}
    def flush():
        if cur_type in ("gene", "CDS", "tRNA", "rRNA") and cur_ivs:
            name = cur_qual.get("gene") or cur_qual.get("locus_tag") or cur_qual.get("product") or cur_type
            s = min(min(a, b) for a, b in cur_ivs)
            e = max(max(a, b) for a, b in cur_ivs)
            feats.append((s, e, cur_type, name, cur_qual.get("product", "")))
    for line in ft_path.read_text().splitlines():
        if not line or line.startswith(">"): continue
        if not line.startswith("\t"):
            flush()
            sp = line.split("\t")
            s = int(re.sub(r"[<>]", "", sp[0]))
            e = int(re.sub(r"[<>]", "", sp[1]))
            cur_type = sp[2] if len(sp) > 2 else ""
            cur_ivs  = [(s, e)]
            cur_qual = {}
        elif line.startswith("\t\t\t"):
            sp = line.strip().split("\t")
            if len(sp) >= 2: cur_qual[sp[0]] = sp[1]
        else:
            sp = line.strip().split("\t")
            if len(sp) >= 2 and re.match(r"^[<>]?\d+$", sp[0]):
                s = int(re.sub(r"[<>]", "", sp[0]))
                e = int(re.sub(r"[<>]", "", sp[1]))
                cur_ivs.append((s, e))
    flush()
    # اولویت با CDS/tRNA/rRNA، سپس gene
    prio = {"CDS": 1, "tRNA": 2, "rRNA": 2, "gene": 3}
    feats.sort(key=lambda x: (prio.get(x[2], 9), x[0]))
    return feats

def annotate_pos(pos, feats):
    hits = [f for f in feats if f[0] <= pos <= f[1]]
    if hits:
        f = hits[0]
        lbl = f"{f[3]} ({f[2]})" if f[2] != "gene" else f"{f[3]} (gene/intron)"
        return "Genic", lbl
    # پیدا کردن نزدیک‌ترین ژن‌های چپ و راست
    left  = [f for f in feats if f[1] < pos]
    right = [f for f in feats if f[0] > pos]
    lname = max(left, key=lambda x: x[1])[3] if left else "start"
    rname = min(right, key=lambda x: x[0])[3] if right else "end"
    return "Intergenic", f"intergenic ({lname}--{rname})"

cp_feats = parse_ncbi_ft(FROZEN / "annotations/LR743800.1.ft.txt")
mt_feats = parse_ncbi_ft(FROZEN / "annotations/LR743801.1.ft.txt")

# =====================================================================
# 2. اعمال اصلاحات نهایی متادیتا + ساخت ستون Locality ایران + تکمیل BioSample
# =====================================================================
meta_all = list(csv.DictReader((OLD / "olive_216_metadata.tsv").open(), delimiter="\t"))
ena_bs   = {r["Sample_ID"]: r["ENA_BioSample"] for r in csv.DictReader((FROZEN / "ena_retrieved_biosamples.tsv").open(), delimiter="\t")}
depth_rows = {r["Sample_ID"]: r for r in csv.DictReader((OUT / "sample_depths_and_callable_216.tsv").open(), delimiter="\t")}

GENOTYPE_LIKE_NAMES = {
    "cto", "gal", "gal sensitive", "gal tolerant", "farshbaf", "shenge",
    "zard", "mari", "fishomi", "rowghani", "roghani", "dezful", "tokhmekabki",
    "tokhme kabki", "shengeh", "beledy", "mishen", "mission", "koroneiki",
    "arbequina", "manzanilla", "sevillana", "conservolia", "amigdalolia",
    "torang", "control"
}

def infer_iran_locality(row):
    s = row["Sample_ID"]
    name = row["Cultivar_or_Name"].strip()
    prov = row["Province_or_Locality"].strip()
    if s in ("EU9", "EU21"):
        return "Not recorded", "Cultivar/Genotype_name"
    # همه نمونه‌های T# یک محل (طارم)
    if re.match(r"^T\d+[a-zA-Z]*$", name):
        return "Tarom", "Locality"
    # نرمال‌سازی نام محل از روی نام نمونه
    loc = re.sub(r"[\s_-]*\d+[a-zA-Z]?$", "", name).strip()
    loc = re.sub(r"(\d+)-", "-", loc)  # Chonan2-chovar -> Chonan-chovar
    loc = re.sub(r"\s+", " ", loc).strip(" -_")
    # ادغام املاهای یکسان
    low = loc.lower().replace(" ", "").replace("-", "")
    if "minoodasht" in low or "minoudasht" in low:
        loc = "Minoodasht"
    elif "tangetamorad" in low or "tangtamorad" in low:
        loc = "Tangtamoradi"
    elif low.startswith("chonan"):
        loc = "Chonan-chovar"
    elif low.startswith("banavareh"):
        loc = "Banavareh"
    elif low.startswith("ghazanghaye"):
        loc = "Ghazanghaye"
    elif low.startswith("nasrabad"):
        loc = "Nasrabad"
    elif low.startswith("cto"):
        loc = "CTO"
    elif not loc:
        loc = prov
    # پرچم‌گذاری نام‌های احتمالی ژنوتیپ
    low_clean = loc.lower().strip()
    is_geno = (low_clean in GENOTYPE_LIKE_NAMES) or any(low_clean.startswith(g) for g in ("cto", "gal ", "farshbaf", "shenge", "zard"))
    flag = "Check_Genotype_Name" if is_geno else "Locality"
    return loc, flag

def get_group_final(r):
    s = r["Sample_ID"]
    if s == "EU26": return "Mediterranean_Cultivated"
    if s == "EU62": return "Mediterranean_Wild"
    if "cuspidata" in r["Taxon_Subspecies"].lower() or r["Geographic_Region"] == "Outgroup_Cuspidata":
        return "Outgroup_Cuspidata"
    if r["Country"] == "Iran": return "Iranian"
    if "wild" in r["Status"].lower() or "wild" in r["Cultivar_or_Name"].lower() or "oleaster" in r["Status"].lower():
        return "Mediterranean_Wild"
    return "Mediterranean_Cultivated"

meta_clean = []
for r in meta_all:
    r = dict(r)
    s = r["Sample_ID"]
    grp = get_group_final(r)
    r["Group_Final"] = grp
    r["Notes"] = ""
    if s == "EU26":
        r["Country"] = "Tunisia"
        r["Status"]  = "Cultivated"
        r["Notes"]   = "Sampled from WOGB Cordoba collection (Spain); Tunisian cultivar cv. Dokkar"
    elif s == "EU62":
        r["Status"]  = "Wild"
        r["Notes"]   = "Olea europaea var. sylvestris (wild oleaster, Spain)"
    elif s == "EU63":
        r["Country"] = "Réunion"
        r["Notes"]   = "O. e. subsp. cuspidata from Réunion (SAMEA6249006)"
    elif s == "EU84":
        r["Country"] = "Greece"
        r["Notes"]   = "Registered in Greece; likely germplasm collection sample, not native origin"
    elif s in ("EU9", "EU21"):
        r["Province_or_Locality"] = "Not recorded"
        r["Geographic_Region"]    = "Iran_Unassigned"
        r["Notes"] = "Province not recorded in SRA; excluded from within-Iran province tests"
    elif s == "EU103":
        r["Notes"] = "Excluded from frozen 215 dataset: high CP missingness (6.09% N) & cuspidata-europaea admixture (40/40 CP diagnostic sites)"

    # BioSample
    bs = r["BioSample_or_Exp"].strip()
    if not bs or bs.upper() in ("NA", "NONE", "-"):
        if s in ena_bs and ena_bs[s]:
            bs = ena_bs[s]
        elif r["Dataset_Source"] == "Iran_Project":
            bs = "Pending_submission"
        else:
            bs = "NA"
    r["BioSample_Final"] = bs

    # Province & Locality
    if grp == "Iranian":
        loc, flag = infer_iran_locality(r)
        r["Province_Final"] = r["Province_or_Locality"]
        r["Locality_Final"] = loc
        r["Locality_Flag"]  = flag
    else:
        r["Province_Final"] = r["Country"]
        r["Locality_Final"] = r["Country"]
        r["Locality_Flag"]  = "NA"
    meta_clean.append(r)

meta_map_all = {r["Sample_ID"]: r for r in meta_clean}
meta_215     = [r for r in meta_clean if r["Sample_ID"] != "EU103"]
meta_map     = {r["Sample_ID"]: r for r in meta_215}

print("=== [ITEM 1] Final Group Counts (215 samples, excl. EU103) ===")
print(" ", dict(Counter(r["Group_Final"] for r in meta_215)))

# =====================================================================
# 3. بارگذاری VCFهای فریز و هاپلوتایپ‌ها
# =====================================================================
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
cp_s2h1, mt_s2h1 = {}, {}
with (FROZEN / "Table_S1_215_samples.tsv").open() as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        if not r["CP_Haplotype_1pctN"].startswith(("Ambig", "Drop")): cp_s2h1[r["Sample_ID"]] = r["CP_Haplotype_1pctN"]
        if not r["MT_Haplotype_1pctN"].startswith(("Ambig", "Drop")): mt_s2h1[r["Sample_ID"]] = r["MT_Haplotype_1pctN"]

def norm_cult_fixed(sample_id, cult_name):
    if sample_id == "EU60":  return "megaritiki_eu60"
    if sample_id == "EU107": return "megaritiki_eu107"
    aliases = {
        "EU94": "amygdalolia", "IC70": "amygdalolia",
        "EU41": "chemlaldekabylie", "EU59": "chemlaldekabylie",
        "EU51": "frantoio", "EU57": "frantoio",
        "EU36": "lechindesevilla", "EU64": "lechindesevilla", "EU65": "lechindesevilla",
    }
    if sample_id in aliases: return aliases[sample_id]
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

# =====================================================================
# 4. [ITEM 2] تطبیق اعداد پس از جابه‌جایی Dokkar (Hd, pi, AMOVA, 66347)
# =====================================================================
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

print("\n=== [ITEM 2] Updated Diversity Stats After Moving EU26 (Dokkar) to Med_Cultivated ===")
s9_rows = []
for lbl, seqs, keep_s, s2h0, s2h1, c0, c1, L0, L1 in [
    ("CP", cp_seqs, cp_keep, cp_s2h0, cp_s2h1, cp_0cols, cp_1cols, L_cp0, L_cp1),
    ("MT", mt_seqs, mt_keep, mt_s2h0, mt_s2h1, mt_0cols, mt_1cols, L_mt0, L_mt1),
]:
    dk = dedup_fixed(keep_s)
    print(f"  --- {lbl} ---")
    for gl in ["All_Ingroup", "Iranian", "Mediterranean_Cultivated", "Mediterranean_Wild"]:
        sub = [s for s in dk if (meta_map[s]["Group_Final"] != "Outgroup_Cuspidata" if gl == "All_Ingroup" else meta_map[s]["Group_Final"] == gl)]
        n0, h0, hd0 = calc_hd(sub, s2h0)
        n1, h1, hd1 = calc_hd(sub, s2h1)
        p0 = calc_pi([seqs[s] for s in sub], c0, L0)
        p1 = calc_pi([seqs[s] for s in sub], c1, L1)
        print(f"    {gl:25s} | 0%-N: n={n0:3d} H={h0:2d} Hd={hd0:.4f} pi={p0:.4e} | 1%-N: n={n1:3d} H={h1:2d} Hd={hd1:.4f} pi={p1:.4e}")
        s9_rows.append([lbl, gl, n0, h0, round(hd0, 4), f"{p0:.6e}", n1, h1, round(hd1, 4), f"{p1:.6e}"])

# 66,347 counts
rec66 = [r for r in cp_recs if r[0] == 66347][0]
g66 = Counter(meta_map[s]["Group_Final"] for s, g in zip(cp_hdr, rec66[3]) if g == "0")
print(f"  CP 66,347 G-allele counts: {dict(g66)}")

# AMOVA function (raw SNP count + optional block permutation)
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

mt_0seq = {s: "".join(mt_seqs[s][j] for j in mt_0cols) for s in mt_keep}
cp_0seq = {s: "".join(cp_seqs[s][j] for j in cp_0cols) for s in cp_keep}
mt_dedup_no141 = [s for s in dedup_fixed(mt_keep) if s != "IC141"]
ing_d = [s for s in mt_dedup_no141 if meta_map[s]["Group_Final"] != "Outgroup_Cuspidata"]

# ذخیره برای pegas
with (FROZEN / "amova_mt_final215_dokkar.fasta").open("w") as fh:
    for s in ing_d: fh.write(f">{s}\n{mt_0seq[s]}\n")
with (FROZEN / "amova_mt_final215_dokkar_groups.tsv").open("w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["Sample_ID", "Group_Final", "Province_Final", "Locality_Final"])
    for s in ing_d:
        r = meta_map[s]
        w.writerow([s, r["Group_Final"], r["Province_Final"], r["Locality_Final"]])

s10_rows = []
ph_g, pv_g = calc_phist([mt_0seq[s] for s in ing_d], [meta_map[s]["Group_Final"] for s in ing_d])
print(f"\n  AMOVA Global (3 groups, n={len(ing_d)}): Phi_ST = {ph_g:.4f} (p = {pv_g:.4f})")
s10_rows.append(["AMOVA_Global", "Iran vs Med_C vs Med_W", len(ing_d), "Individual", round(ph_g, 4), round(pv_g, 4)])
for g1, g2 in [("Iranian", "Mediterranean_Cultivated"), ("Iranian", "Mediterranean_Wild"), ("Mediterranean_Cultivated", "Mediterranean_Wild")]:
    sub = [s for s in ing_d if meta_map[s]["Group_Final"] in (g1, g2)]
    ph, pv = calc_phist([mt_0seq[s] for s in sub], [meta_map[s]["Group_Final"] for s in sub])
    print(f"    Pairwise {g1:24s} vs {g2:24s} (n={len(sub):3d}): Phi_ST = {ph:.4f} (p = {pv:.4f})")
    s10_rows.append(["AMOVA_Pairwise", f"{g1} vs {g2}", len(sub), "Individual", round(ph, 4), round(pv, 4)])

# =====================================================================
# 5. [ITEM 3] ساختار داخل ایران بر اساس استان و محل (بدون EU9, EU21, IC141)
# =====================================================================
print("\n=== [ITEM 3] Within-Iran Province & Locality-Block AMOVA (excl. EU9, EU21, IC141) ===")
iran_prov_s = [s for s in ing_d if meta_map[s]["Group_Final"] == "Iranian" and meta_map[s]["Province_Final"] != "Not recorded"]
prov_cnt = Counter(meta_map[s]["Province_Final"] for s in iran_prov_s)
loc_cnt  = Counter((meta_map[s]["Province_Final"], meta_map[s]["Locality_Final"]) for s in iran_prov_s)
print(f"  Iranian samples with recorded province (n={len(iran_prov_s)}): {dict(prov_cnt)}")
print(f"  Unique (Province, Locality) pairs: {len(loc_cnt)}")
flagged = sorted(set((meta_map[s]["Locality_Final"], meta_map[s]["Province_Final"]) for s in iran_prov_s if meta_map[s]["Locality_Flag"] == "Check_Genotype_Name"))
print(f"  Localities flagged as potential genotype names: {flagged}")

# تست 1: چهار منطقه (n=96)، جایگشت در سطح استان
ph_4r, pv_4r = calc_phist([mt_0seq[s] for s in iran_prov_s],
                          [meta_map[s]["Geographic_Region"] for s in iran_prov_s],
                          blocks=[meta_map[s]["Province_Final"] for s in iran_prov_s])
print(f"  1) 4 regions (n={len(iran_prov_s)}), province-block perm: Phi_ST = {ph_4r:.4f} (p = {pv_4r:.4f})")
s10_rows.append(["AMOVA_WithinIran", "4_Regions (province-block perm)", len(iran_prov_s), "Province-block", round(ph_4r, 4), round(pv_4r, 4)])

# تست 2: هفت استان با n >= 6 (n=90)، جایگشت در سطح محل
provs_ge6 = {p for p, c in prov_cnt.items() if c >= 6}
sub_p7 = [s for s in iran_prov_s if meta_map[s]["Province_Final"] in provs_ge6]
ph_p7, pv_p7 = calc_phist([mt_0seq[s] for s in sub_p7],
                          [meta_map[s]["Province_Final"] for s in sub_p7],
                          blocks=[f"{meta_map[s]['Province_Final']}|{meta_map[s]['Locality_Final']}" for s in sub_p7])
print(f"  2) 7 provinces n>=6 ({sorted(provs_ge6)}, n={len(sub_p7)}), locality-block perm: Phi_ST = {ph_p7:.4f} (p = {pv_p7:.4f})")
s10_rows.append(["AMOVA_WithinIran", "7_Provinces_n>=6 (locality-block perm)", len(sub_p7), "Locality-block", round(ph_p7, 4), round(pv_p7, 4)])

# تست 3: بدون طارم (n=71)، جایگشت در سطح محل
sub_notar = [s for s in sub_p7 if meta_map[s]["Province_Final"] != "Tarom"]
ph_nt, pv_nt = calc_phist([mt_0seq[s] for s in sub_notar],
                          [meta_map[s]["Province_Final"] for s in sub_notar],
                          blocks=[f"{meta_map[s]['Province_Final']}|{meta_map[s]['Locality_Final']}" for s in sub_notar])
print(f"  3) 6 provinces excl. Tarom (n={len(sub_notar)}), locality-block perm: Phi_ST = {ph_nt:.4f} (p = {pv_nt:.4f})")
s10_rows.append(["AMOVA_WithinIran", "6_Provinces_excl_Tarom (locality-block perm)", len(sub_notar), "Locality-block", round(ph_nt, 4), round(pv_nt, 4)])

# تست 4: هر هاپلوتایپ یک بار در هر محل (در 7 استان n>=6)
seen_lh = set()
sub_1hl = []
for s in sub_p7:
    key = (meta_map[s]["Province_Final"], meta_map[s]["Locality_Final"], mt_s2h0[s])
    if key not in seen_lh:
        seen_lh.add(key)
        sub_1hl.append(s)
ph_1h, pv_1h = calc_phist([mt_0seq[s] for s in sub_1hl],
                          [meta_map[s]["Province_Final"] for s in sub_1hl],
                          blocks=[f"{meta_map[s]['Province_Final']}|{meta_map[s]['Locality_Final']}" for s in sub_1hl])
print(f"  4) 1 haplotype per locality in 7 provinces (n={len(sub_1hl)}), locality-block perm: Phi_ST = {ph_1h:.4f} (p = {pv_1h:.4f})")
s10_rows.append(["AMOVA_WithinIran", "1_Hap_per_Locality_7Provs (locality-block perm)", len(sub_1hl), "Locality-block", round(ph_1h, 4), round(pv_1h, 4)])

# =====================================================================
# 6. [ITEM 4] انوتاسیون ژنی/بین‌ژنی ۱۲ SNP تازه (و کل ۳۵/۳۷ SNP تشخیصی ایران)
# =====================================================================
print("\n=== [ITEM 4] Gene vs Intergenic Annotation of the 12 New Iranian Diagnostic MT SNPs ===")
new12 = [55855, 166143, 268102, 273565, 334557, 480978, 498653, 574566, 603323, 605909, 634303, 649743]
for pos in new12:
    cat, det = annotate_pos(pos, mt_feats)
    print(f"  MT_{pos:<6d} -> {cat:10s} | {det}")

# =====================================================================
# 7. به‌روزرسانی فایل‌های PopART NEXUS و iTOL بر اساس استان (به جای ۴ منطقه)
# =====================================================================
def get_province_trait(r):
    if r["Group_Final"] == "Iranian":
        p = r["Province_Final"]
        return "Iran_" + re.sub(r"[^A-Za-z0-9]+", "_", p).strip("_")
    return r["Group_Final"]

prov_traits = [
    "Iran_Golestan", "Iran_Tarom", "Iran_Ilam", "Iran_Kermanshah",
    "Iran_Kohgiluyeh", "Iran_Fars", "Iran_Khuzestan", "Iran_Lorestan",
    "Iran_South_Khorasan", "Iran_Bushehr", "Iran_Yazd", "Iran_Khoor_va_Biabanak",
    "Iran_Not_recorded", "Iran_Iran_Collection_Control",
    "Mediterranean_Cultivated", "Mediterranean_Wild", "Outgroup_Cuspidata"
]
# فقط تریت‌هایی که حداقل ۱ نمونه دارند
active_traits = [t for t in prov_traits if any(get_province_trait(r) == t for r in meta_215)]

def write_popart_prov(hlist_tsv, seq_dict, cols, out_nex):
    rows = list(csv.DictReader(hlist_tsv.open(), delimiter="\t"))
    with out_nex.open("w") as fh:
        fh.write("#NEXUS\n\nBEGIN DATA;\n")
        fh.write(f"DIMENSIONS NTAX={len(rows)} NCHAR={len(cols)};\n")
        fh.write("FORMAT DATATYPE=DNA MISSING=? GAP=-;\nMATRIX\n")
        for r in rows:
            rep = r["Samples"].split(",")[0]
            hseq = "".join(seq_dict[rep][j] for j in cols)
            fh.write(f"{r['Haplotype']}  {hseq}\n")
        fh.write(";\nEND;\n\nBEGIN TRAITS;\n")
        fh.write(f"Dimensions NTRAITS={len(active_traits)};\n")
        fh.write("Format labels=yes missing=? separator=Comma;\n")
        fh.write("TraitLabels " + " ".join(active_traits) + ";\nMatrix\n")
        for r in rows:
            cnts = Counter(get_province_trait(meta_map[m]) for m in r["Samples"].split(","))
            fh.write(f"{r['Haplotype']} " + ",".join(str(cnts[t]) for t in active_traits) + "\n")
        fh.write(";\nEND;\n")

write_popart_prov(FROZEN / "cp_215_haplotypes_0pctN.tsv", cp_seqs, cp_0cols, FROZEN / "popart/cp_215_popart_by_province.nex")
write_popart_prov(FROZEN / "mt_215_haplotypes_0pctN.tsv", mt_seqs, mt_0cols, FROZEN / "popart/mt_215_popart_by_province.nex")

# ذخیره متادیتای نهایی اصلاح‌شده (216 ردیف با EU103 و ستون Locality)
with (FROZEN / "olive_216_metadata_final.tsv").open("w", newline="") as fh:
    cols_m = ["Sample_ID", "Cultivar_or_Name", "Group_Final", "Taxon_Subspecies", "Country",
              "Province_Final", "Locality_Final", "Locality_Flag", "BioProject", "BioSample_Final",
              "SRA_Run_Accessions", "Dataset_Source", "Latitude", "Longitude", "Notes"]
    w = csv.writer(fh, delimiter="\t")
    w.writerow(cols_m)
    for r in meta_clean:
        w.writerow([r.get(c, "") for c in cols_m])

# =====================================================================
# 8. ساخت فایل اکسل کامل ۱۳ شیتی (Supplementary_Tables_S1_S13.xlsx)
# =====================================================================
print("\n=== Building 13-sheet Excel Workbook: Supplementary_Tables_S1_S13.xlsx ===")
wb = openpyxl.Workbook()
wb.remove(wb.active)

hdr_font = Font(bold=True, color="FFFFFF", size=10)
hdr_fill = PatternFill("solid", fgColor="1F4E78")
hdr_aln  = Alignment(horizontal="center", vertical="center", wrap_text=True)

def add_sheet(title, headers, rows):
    ws = wb.create_sheet(title=title)
    ws.append(headers)
    for c_idx in range(1, len(headers) + 1):
        cell = ws.cell(row=1, column=c_idx)
        cell.font = hdr_font
        cell.fill = hdr_fill
        cell.alignment = hdr_aln
    for r in rows:
        ws.append(r)
    ws.freeze_panes = "A2"
    for c_idx in range(1, len(headers) + 1):
        col_let = get_column_letter(c_idx)
        mx = max([len(str(headers[c_idx-1]))] + [len(str(r[c_idx-1])) for r in rows[:200] if c_idx-1 < len(r)])
        ws.column_dimensions[col_let].width = min(max(mx + 3, 10), 42)
    return ws

cp_lin_map = {
    "CP_H01": "E1", "CP_H05": "E1",
    "CP_H02": "E2", "CP_H04": "E2", "CP_H07": "E2", "CP_H09": "E2",
    "CP_H03": "E3", "CP_H06": "E3", "CP_H08": "E3",
    "CP_H10": "guanchica/maroccana-like", "CP_H11": "guanchica/maroccana-like",
    "CP_H12": "cuspidata", "CP_H13": "cuspidata", "CP_H14": "cuspidata",
}

# --- Table S1 (216 samples incl. EU103) ---
s1_hdr = ["Sample_ID", "Cultivar_or_Name", "Group", "Taxon_Subspecies", "Country", "Province",
          "Locality", "Locality_Flag", "BioProject", "BioSample", "SRA_Run_Accessions",
          "CP_Median_Depth", "CP_IRa_Ratio", "MT_Median_Depth", "CP_Pct_N", "MT_Pct_N",
          "CP_Lineage", "CP_Haplotype_0pctN", "CP_Haplotype_1pctN", "MT_Haplotype_0pctN", "MT_Haplotype_1pctN",
          "Inclusion_Status", "Notes"]
s1_rows = []
for r in meta_clean:
    s = r["Sample_ID"]
    dr = depth_rows[s]
    if s == "EU103":
        cp_pn, mt_pn = "6.09", "0.21"
        cph0, cph1, mth0, mth1, lin = "Excluded", "Excluded", "Excluded(MT_H21)", "Excluded", "cuspidata-admixed"
        inc = "Excluded_Dataset"
    else:
        cp_pn = f"{cp_seqs[s].count('N')/len(cp_recs)*100:.2f}"
        mt_pn = f"{mt_seqs[s].count('N')/len(mt_recs)*100:.2f}"
        cph0 = cp_s2h0.get(s, "Dropped(>5%N)")
        cph1 = cp_s2h1.get(s, "Ambiguous/Dropped")
        mth0 = mt_s2h0.get(s, "Dropped(>5%N)")
        mth1 = mt_s2h1.get(s, "Ambiguous/Dropped")
        lin  = cp_lin_map.get(cph0, "NA")
        inc  = "Included_215"
    s1_rows.append([
        s, r["Cultivar_or_Name"], r["Group_Final"], r["Taxon_Subspecies"], r["Country"],
        r["Province_Final"], r["Locality_Final"], r["Locality_Flag"], r["BioProject"],
        r["BioSample_Final"], r["SRA_Run_Accessions"], dr["CP_LSC_SSC_Med"], dr["IRa_Ratio"],
        dr["MT_Med"], cp_pn, mt_pn, lin, cph0, cph1, mth0, mth1, inc, r["Notes"]
    ])
add_sheet("Table_S1_Samples", s1_hdr, s1_rows)

# --- Table S2 (Filtering summary) ---
s2_rows = [
    ["CP", "Initial mapped dataset (IRb-masked OE9)", 216, "-", "-", "LSC+IRa+SSC = 129,916 bp"],
    ["CP", "Hard filters (MAPQ>=30, BQ>=20, DP>=10, 0.3-2.0x relDP, AD>=90%, <=10% site N)", 216, 197, "-", "Biallelic SNPs"],
    ["CP", "Exclude EU103 (admixed/high N) & drop 4 monomorphic sites", 215, 193, "-", "130 parsimony-informative, 63 singletons"],
    ["CP", "Sample missingness <=5% N (0%-N haplotype set)", 212, 157, 14, "Exact 0%-N callable length = 94,549 bp"],
    ["CP", "Sample missingness <=5% N (N<=1% sensitivity set)", 212, 176, 17, "Exact N<=1% callable length = 102,645 bp (4 ambiguous)"],
    ["MT", "Initial mapped dataset (LR743801.1 = 755,572 bp)", 216, "-", "-", "Full mitogenome"],
    ["MT", "Mask L1 MTPT + L2 Repeats (BLASTN >=100bp, >=80% id, pad 500bp) + Farga 596kb", 216, 491, "-", "Unmasked length = 562,631 bp"],
    ["MT", "Remove 4 multiallelic positions (8 VCF lines), exclude EU103 & 10 monomorphic sites", 215, 473, "-", "353 parsimony-informative, 120 singletons"],
    ["MT", "Sample missingness <=5% N (0%-N haplotype set)", 206, 325, 22, "Exact 0%-N callable length = 476,773 bp"],
    ["MT", "Sample missingness <=5% N (N<=1% sensitivity set)", 206, 401, 23, "Exact N<=1% callable length = 516,873 bp (0 ambiguous)"],
]
add_sheet("Table_S2_Filtering", ["Organelle", "Stage", "N_Samples", "N_SNPs", "N_Haplotypes", "Notes"], s2_rows)

# --- Table S3 (193 CP SNPs) & Table S4 (473 MT SNPs) ---
def build_snp_rows(hdr, recs, feats, is_cp):
    rows = []
    grps = ["Iranian", "Mediterranean_Cultivated", "Mediterranean_Wild", "Outgroup_Cuspidata"]
    for pos, ref, alt, gts, _ in recs:
        cat, det = annotate_pos(pos, feats)
        comp = ("LSC" if pos <= 86612 else ("IRa" if pos <= 112354 else "SSC")) if is_cp else "Mitogenome"
        af = []
        for gname in grps:
            als = [g for s, g in zip(hdr, gts) if meta_map[s]["Group_Final"] == gname and g in ("0", "1")]
            af.append(round(als.count("1") / len(als), 4) if als else "NA")
        n_miss = gts.count(".")
        rows.append([pos, ref, alt, comp, cat, det, n_miss] + af)
    return rows

snp_hdr = ["Position_bp", "REF", "ALT", "Region", "Feature_Type", "Gene_or_Intergenic", "Missing_N_in_215",
           "ALT_Freq_Iranian", "ALT_Freq_Med_Cultivated", "ALT_Freq_Med_Wild", "ALT_Freq_Cuspidata"]
add_sheet("Table_S3_CP_193_SNPs", snp_hdr, build_snp_rows(cp_hdr, cp_recs, cp_feats, True))
add_sheet("Table_S4_MT_473_SNPs", snp_hdr, build_snp_rows(mt_hdr, mt_recs, mt_feats, False))

# --- Table S5 (Haplotype definitions & members) ---
s5_rows = []
for org, path in [("CP", FROZEN / "cp_215_haplotypes_0pctN.tsv"), ("MT", FROZEN / "mt_215_haplotypes_0pctN.tsv")]:
    for r in csv.DictReader(path.open(), delimiter="\t"):
        ms = r["Samples"].split(",")
        cnts = Counter(meta_map[m]["Group_Final"] for m in ms)
        lin = cp_lin_map.get(r["Haplotype"], "") if org == "CP" else Counter(cp_lin_map.get(cp_s2h0.get(m, ""), "NA") for m in ms).most_common(1)[0][0]
        s5_rows.append([org, r["Haplotype"], lin, len(ms), cnts["Iranian"], cnts["Mediterranean_Cultivated"],
                        cnts["Mediterranean_Wild"], cnts["Outgroup_Cuspidata"], r["Samples"]])
add_sheet("Table_S5_Haplotypes", ["Organelle", "Haplotype", "CP_Lineage", "Total_N", "Iranian", "Med_Cultivated", "Med_Wild", "Cuspidata", "Samples"], s5_rows)

# --- Table S6 (35 Diagnostic Iranian MT SNPs + nuclear BLAST + gene annotation + 166143 note) ---
s6_raw = list(csv.DictReader((FROZEN / "iran_mt_35_diagnostic_snps_nuclear_check.tsv").open(), delimiter="\t"))
s6_rows = []
for r in s6_raw:
    pos = int(r["MT_Pos"])
    # حذف 1168 و 387533 که در فهرست 35 تایی همکار نیستند (یا اگر همه را نگه داریم علامت می‌زنیم؛ اینجا همه را با ستون In_35_Set می‌آوریم)
    in35 = "Yes" if (r["Set"] == "23" or pos in set(new12)) else "Extra_HighN"
    cat, det = annotate_pos(pos, mt_feats)
    note = "Full-length alignment, ALT allele in nuclear genome, not used in haplotype definition" if pos == 166143 else ""
    s6_rows.append([pos, in35, r["Set"], r["REF"], r["ALT"], r["MT_H01"], r["MT_H02"], r["MT_H03"], r["MT_H22"],
                    int(r["N_in_206"]), f"{r['AD95_Pass']}/{r['AD95_Tested']}", cat, det,
                    r["Nuclear_Match"], r["BLAST_pident"], r["BLAST_len"], r["Strict_FullRead"], r["Nuclear_Contig"], note])
add_sheet("Table_S6_Iran_35_MT_SNPs",
          ["MT_Pos", "In_35_Set", "Original_Set", "REF", "ALT", "MT_H01", "MT_H02", "MT_H03", "MT_H22",
           "N_in_206", "AD95_Stability", "Feature_Type", "Gene_or_Intergenic", "Nuclear_Match",
           "BLAST_pident", "BLAST_len", "Strict_FullRead", "Nuclear_Contig", "Notes"], s6_rows)

# --- Table S7 (14 CP haplotypes vs Reference plastomes) ---
s7_path = DELIV_OLD / "cp_14haplotypes_lineage_diff_matrix.tsv"
if s7_path.exists():
    with s7_path.open() as fh:
        rd = list(csv.reader(fh, delimiter="\t"))
        add_sheet("Table_S7_CP_Ref_Diffs", rd[0], rd[1:])

# --- Table S8 (22 MT haplotypes distance matrix at 3 thresholds) ---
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
mt_1cols_95 = [j for j in range(len(mt_recs)) if (sum(1 for s in mt_keep if mt_ad95[s][j] == "N") / len(mt_keep)) <= 0.01]

mt_h_ids = sorted(mt_h2m0.keys(), key=lambda x: int(x.split("_H")[1]))
def hap_cons(seqs, cols):
    out = {}
    for h in mt_h_ids:
        ms = mt_h2m0[h]
        out[h] = "".join(Counter([seqs[m][j] for m in ms if seqs[m][j] != "N"]).most_common(1)[0][0] if any(seqs[m][j] != "N" for m in ms) else "N" for j in cols)
    return out

c_0  = hap_cons(mt_seqs, mt_0cols)
c_1  = hap_cons(mt_seqs, mt_1cols)
c_95 = hap_cons(mt_ad95, mt_1cols_95)

s8_rows = []
for lbl, cons in [("0%-N (325 sites)", c_0), ("N<=1% & AD>=90% (401 sites)", c_1), ("N<=1% & AD>=95% (279 sites)", c_95)]:
    for h1 in mt_h_ids:
        row = [lbl, h1]
        for h2 in mt_h_ids:
            row.append(sum(1 for a, b in zip(cons[h1], cons[h2]) if a != b and a != "N" and b != "N"))
        s8_rows.append(row)
add_sheet("Table_S8_MT22_Dist_3Thresh", ["Threshold", "Haplotype"] + mt_h_ids, s8_rows)

# --- Table S9 (Hd and pi) ---
add_sheet("Table_S9_Diversity_Hd_Pi",
          ["Organelle", "Group", "n_0pctN", "H_0pctN", "Hd_0pctN", "pi_0pctN", "n_1pctN", "H_1pctN", "Hd_1pctN", "pi_1pctN"], s9_rows)

# --- Table S10 (AMOVA & Mantel) ---
s10_rows.extend([
    ["Mantel_CP_vs_MT", "All_Sites (incl. outgroup)", 185, "1999 perm", 0.9590, 0.0005],
    ["Mantel_CP_vs_MT", "All_Sites (ingroup only)",   182, "1999 perm", 0.9804, 0.0005],
    ["Mantel_CP_vs_MT", "0%-N_Sites (incl. outgroup)", 185, "1999 perm", 0.9694, 0.0005],
    ["Mantel_CP_vs_MT", "0%-N_Sites (ingroup only)",  182, "1999 perm", 0.9908, 0.0005],
    ["Mantel_CP_vs_MT", "Within_E1 (all sites, incl. 66347)", 162, "1999 perm", 0.7877, 0.0005],
])
add_sheet("Table_S10_AMOVA_Mantel", ["Test", "Comparison", "N_Samples", "Permutation_Level", "Stat_PhiST_or_r", "P_value"], s10_rows)

# --- Table S11 (Reproducibility: duplicates + fastp) ---
s11_rows = [
    ["Duplicate_Cultivar", "Arbequina", "EU40, EU69, EU98", "EU40", "0 / 0", "Identical"],
    ["Duplicate_Cultivar", "Amygdalolia", "EU94, IC70", "EU94", "0 / 0", "Identical (merged)"],
    ["Duplicate_Cultivar", "Chemlal de Kabylie", "EU41, EU59", "EU41", "0 / 0", "Identical (merged)"],
    ["Duplicate_Cultivar", "Frantoio", "EU51, EU57", "EU51", "0 / 0", "Identical (merged)"],
    ["Duplicate_Cultivar", "Gal Sensitive", "IC144b, IC145", "IC144b", "0 / 0", "Identical"],
    ["Duplicate_Cultivar", "Gal Tolerant", "IC146, IC147", "IC146", "0 / 0", "Identical"],
    ["Duplicate_Cultivar", "Kalamon", "EU47, EU112", "EU47", "0 / 0", "Identical"],
    ["Duplicate_Cultivar", "Koroneiki", "EU33, EU58, EU106", "EU33", "0 / 0", "Identical"],
    ["Duplicate_Cultivar", "Lechin de Sevilla", "EU36, EU64, EU65", "EU36", "0 / 0", "Identical (merged)"],
    ["Duplicate_Cultivar", "Lianolia Kerkyras", "EU10, EU78", "EU10", "0 / 0", "Identical"],
    ["Duplicate_Cultivar", "Mari", "EU9, CI4", "EU9", "0 / 0", "Identical"],
    ["Duplicate_Cultivar", "Mastoidis", "EU19, EU105", "EU19", "0 / 0", "Identical"],
    ["Duplicate_Cultivar", "Myrtolia", "EU2, EU71", "EU2", "0 / 0", "Identical"],
    ["Duplicate_Cultivar", "Picual", "EU54, EU66, EU97", "EU54", "0 / 0", "Identical (3 independent runs)"],
    ["Homonym_Kept_Both",  "Megaritiki", "EU60 vs EU107", "Both kept", "37 / 114", "Distinct maternal lineages (E2 vs E1)"],
    ["fastp_Sensitivity_EU",   "EU75, EU82, EU94, EU108", "default vs -q20 -u30 -l50", "-", "CP:192/193 (0%-N 100%); MT:473/473 (100%)", "No haplotype change"],
    ["fastp_Sensitivity_Iran", "EU9, IC1, IC3, IC42", "Iran clean vs -q20 -u30 -l50", "-", "CP: 0 discordant; MT: 0 discordant", "100% genotype concordance"],
]
add_sheet("Table_S11_Reproducibility", ["Check_Type", "Cultivar_or_Group", "Samples", "Kept_in_Dedup", "CP_MT_Diffs_or_Concordance", "Notes"], s11_rows)

# --- Table S12 (Masked MT regions) ---
s12_rows = []
for l in (DELIV_OLD / "mt_mask_L1_L2_plus_farga596k.bed").open():
    sp = l.strip().split("\t")
    if len(sp) >= 3:
        s0, e0 = int(sp[1]), int(sp[2])
        lbl = sp[3] if len(sp) > 3 else ("Farga_596kb_Artifact" if (595000 <= s0 <= 597500) else "L1_MTPT_or_L2_Repeat_pad500")
        s12_rows.append([sp[0], s0, e0, e0 - s0, lbl])
add_sheet("Table_S12_MT_Mask_BED", ["Contig", "Start_0based", "End_1based", "Length_bp", "Mask_Layer"], s12_rows)

# --- Table S13 (14-kb relative depth across 215 samples) ---
s13_rows = []
for r in csv.DictReader((FROZEN / "mt_14kb_456k_470k_reldepth_215.tsv").open(), delimiter="\t"):
    s = r["Sample_ID"]
    s13_rows.append([s, meta_map[s]["Group_Final"], meta_map[s]["Cultivar_or_Name"],
                     cp_lin_map.get(cp_s2h0.get(s, ""), "NA"), r["MT_Haplotype_0pctN"],
                     float(r["MT_Median_Depth"]), float(r["Seg14kb_Median_Depth"]), float(r["Seg14kb_Relative_Depth"])])
add_sheet("Table_S13_14kb_RelDepth",
          ["Sample_ID", "Group", "Cultivar", "CP_Lineage", "MT_Haplotype", "MT_Median_Depth", "Seg14kb_Median_Depth", "Seg14kb_Relative_Depth"], s13_rows)

xlsx_out = FROZEN / "Supplementary_Tables_S1_S13.xlsx"
wb.save(xlsx_out)
print(f"  Saved 13-sheet Excel file: {xlsx_out}")
PYEOF

echo ""
echo "=== pegas::amova Cross-Check After Moving EU26 (Dokkar) ==="
Rscript -e "
.libPaths(c('$RLIB', .libPaths()))
library(ape); library(pegas)
dna <- read.dna('$FROZEN/amova_mt_final215_dokkar.fasta', format='fasta')
grp <- read.delim('$FROZEN/amova_mt_final215_dokkar_groups.tsv', stringsAsFactors=FALSE)
dmat <- dist.dna(dna, model='N', pairwise.deletion=TRUE)
mg <- factor(grp\$Group_Final)
set.seed(42); r1 <- pegas::amova(dmat ~ mg, nperm=1000, is.squared=TRUE)
p1 <- r1\$varcomp['mg','sigma2'] / (r1\$varcomp['mg','sigma2'] + r1\$varcomp['Error','sigma2'])
cat(sprintf('  pegas::amova Global (3 groups, n=%d): Phi_ST = %.4f (p = %.4f)\n', length(mg), p1, r1\$varcomp['mg','P.value']))
"
echo "=== VERIFICATION & EXCEL S1-S13 DONE ==="
