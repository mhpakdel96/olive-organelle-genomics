#!/bin/bash
set -euo pipefail
export PATH="/cfs/earth/scratch/xpkk/.conda/envs/olive_cp/bin:$PATH"

BASE="/cfs/earth/scratch/xpkk/Olive_Organel"
REF="$BASE/reference/irb_masked/OE9_chl-mit_IRbMasked.fa"
BAMS_DIR="$BASE/results/08_remapped_irb/bams"
OUT="$BASE/results/08_remapped_irb/final_call"
PHY="$BASE/results/05_phylogeny/final_216_irb"
mkdir -p "$OUT" "$PHY"

# 1. ساخت لیست مرتب BAMها و فایل‌های BED (مصون از کاراکتر ':' در نام کانتیگ)
awk -F'\t' -v d="$BAMS_DIR" 'NR>1{print d"/"$1".irb_masked.bam"}' \
  "$BASE/results/07_final_216/olive_216_metadata.tsv" > "$OUT/bams_216.list"

N_BAMS=$(wc -l < "$OUT/bams_216.list")
echo "=== 1. Verified $N_BAMS remapped BAMs ==="

CP_CTG=$(awk '$1 ~ /LR743800.1/{print $1}' "${REF}.fai")
MT_CTG=$(awk '$1 ~ /LR743801.1/{print $1}' "${REF}.fai")
printf "%s\t0\t129916\n" "$CP_CTG" > "$OUT/cp_nonIRb.bed"
printf "%s\t0\t710796\n" "$MT_CTG" > "$OUT/mt_all.bed"

# 2. فراخوانی هم‌زمان واریانت‌های CP (شامل IRa و بدون IRb) و MT با bcftools
echo "=== 2. Running bcftools mpileup + call (CP & MT in parallel) ==="
(
  bcftools mpileup -Ou -f "$REF" -R "$OUT/cp_nonIRb.bed" -b "$OUT/bams_216.list" \
    -q 30 -Q 20 -d 1000 -a FORMAT/DP,FORMAT/AD --threads 6 \
  | bcftools call -mv --ploidy 1 -Ou --threads 6 \
  | bcftools norm -m -any -f "$REF" -Oz --threads 4 -o "$OUT/cp_216_irb_raw.vcf.gz"
  bcftools index "$OUT/cp_216_irb_raw.vcf.gz"
) &
PID_CP=$!

(
  bcftools mpileup -Ou -f "$REF" -R "$OUT/mt_all.bed" -b "$OUT/bams_216.list" \
    -q 30 -Q 20 -d 1000 -a FORMAT/DP,FORMAT/AD --threads 6 \
  | bcftools call -mv --ploidy 1 -Ou --threads 6 \
  | bcftools norm -m -any -f "$REF" -Oz --threads 4 -o "$OUT/mt_216_irb_raw.vcf.gz"
  bcftools index "$OUT/mt_216_irb_raw.vcf.gz"
) &
PID_MT=$!

wait $PID_CP $PID_MT
echo "=== 3. Computing true BAM depths (with 2x IRa scaling), callable lengths, filtering & stats ==="

python3 - << 'PYEOF'
import csv
import gzip
import math
import subprocess
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

BASE = Path("/cfs/earth/scratch/xpkk/Olive_Organel")
OUT  = BASE / "results/08_remapped_irb/final_call"
BAMS_DIR = BASE / "results/08_remapped_irb/bams"
REF_FAI = BASE / "reference/irb_masked/OE9_chl-mit_IRbMasked.fa.fai"

meta_rows = list(csv.DictReader((BASE / "results/07_final_216/olive_216_metadata.tsv").open(), delimiter="\t"))
meta_map = {r["Sample_ID"]: r for r in meta_rows}
samples = [r["Sample_ID"] for r in meta_rows]

# خواندن ماسک لایه ۱ و ۲ میتوکندری
mt_mask_iv = []
for line in (BASE / "results/03_variants/mt/qc_eval/layer1_2_primary_mask.bed").open():
    if line.strip():
        _, s, e = line.strip().split("\t")[:3]
        mt_mask_iv.append((int(s), int(e)))
mt_mask_set = set()
for s, e in mt_mask_iv:
    mt_mask_set.update(range(s + 1, e + 1))  # 1-based masked positions

# استخراج مختصات کاندید SNP از هر دو VCF خام
def get_cand_pos(vcf_gz):
    pos_set = set()
    with gzip.open(vcf_gz, "rt") as fh:
        for line in fh:
            if line.startswith("#"): continue
            p = line.split("\t", 6)
            if len(p[3]) == 1 and len(p[4]) == 1:
                pos_set.add(int(p[1]))
    return pos_set

cp_cand = get_cand_pos(OUT / "cp_216_irb_raw.vcf.gz")
mt_cand = get_cand_pos(OUT / "mt_216_irb_raw.vcf.gz")

def median_from_hist(hist):
    tot = sum(hist.values())
    if tot == 0: return 0.0
    m1, m2 = (tot - 1)//2, tot//2
    acc = 0; v1 = v2 = None
    for k in sorted(hist):
        acc += hist[k]
        if v1 is None and acc > m1: v1 = k
        if acc > m2: v2 = k; break
    return (v1 + v2) / 2.0

def scan_one_bam(sample):
    bam = BAMS_DIR / f"{sample}.irb_masked.bam"
    p = subprocess.Popen(["samtools", "depth", "-a", "-Q", "30", str(bam)], stdout=subprocess.PIPE, text=True)
    lsc_h, ira_h, mt_h = Counter(), Counter(), Counter()
    cp_pos_d, mt_pos_d = {}, {}
    # برای محاسبه دقیق طول قابل فراخوانی (callable bp) پس از یافتن میانه، آرایه عمق هر پایه را نگه می‌داریم
    cp_arr = bytearray()  # از دیکشنری هیستوگرام برای سرعت استفاده می‌کنیم
    lsc_depths, ira_depths, mt_unmasked_depths = Counter(), Counter(), Counter()
    for line in p.stdout:
        ctg, pos_s, d_s = line.split("\t")
        pos, d = int(pos_s), int(d_s)
        if "LR743800.1" in ctg:
            if pos > 129916: continue
            if pos in cp_cand: cp_pos_d[pos] = d
            if 86613 <= pos <= 112354:
                ira_h[d] += 1
            else:
                lsc_h[d] += 1
        elif "LR743801.1" in ctg:
            if pos in mt_cand: mt_pos_d[pos] = d
            mt_h[d] += 1
            if pos not in mt_mask_set:
                mt_unmasked_depths[d] += 1
    p.wait()
    med_lsc = median_from_hist(lsc_h)
    med_ira = median_from_hist(ira_h)
    med_mt  = median_from_hist(mt_h)

    # محاسبه دقیق جایگاه‌های قابل فراخوانی (DP>=10 و در بازه 0.3x-2.0x؛ برای IRa با مبنای 2x med_lsc)
    call_lsc = sum(c for d, c in lsc_h.items() if d >= 10 and 0.3 * med_lsc <= d <= 2.0 * med_lsc)
    call_ira = sum(c for d, c in ira_h.items() if d >= 10 and 0.3 * (2.0 * med_lsc) <= d <= 2.0 * (2.0 * med_lsc))
    call_mt  = sum(c for d, c in mt_unmasked_depths.items() if d >= 10 and 0.3 * med_mt <= d <= 2.0 * med_mt)
    return (sample, med_lsc, med_ira, med_mt, call_lsc, call_ira, call_mt, cp_pos_d, mt_pos_d)

print("  Scanning true MQ>=30 BAM depths across 216 samples (12 workers)...")
med_lsc_m, med_ira_m, med_mt_m = {}, {}, {}
call_cp_list, call_ira_list, call_mt_list = [], [], []
cp_dp_at_pos, mt_dp_at_pos = {}, {}

with ProcessPoolExecutor(max_workers=12) as ex:
    for res in ex.map(scan_one_bam, samples):
        s, ml, mi, mm, cl, ci, cm, cpd, mtd = res
        med_lsc_m[s], med_ira_m[s], med_mt_m[s] = ml, mi, mm
        call_cp_list.append(cl + ci)
        call_ira_list.append(ci)
        call_mt_list.append(cm)
        cp_dp_at_pos[s] = cpd
        mt_dp_at_pos[s] = mtd

mean_call_cp  = sum(call_cp_list) / len(call_cp_list)
mean_call_ira = sum(call_ira_list) / len(call_ira_list)
mean_call_mt  = sum(call_mt_list) / len(call_mt_list)
ira_ratios = [med_ira_m[s] / max(1.0, med_lsc_m[s]) for s in samples]
ira_ratios.sort()
print(f"  IRa / (LSC+SSC) depth ratio median = {ira_ratios[len(ira_ratios)//2]:.2f}x (expected ~2.00x)")
print(f"  Mean callable CP length (LSC+SSC+IRa) = {mean_call_cp:,.0f} bp (of 129,916 bp; IRa callable = {mean_call_ira:,.0f}/25,742 bp)")
print(f"  Mean callable MT length (unmasked)    = {mean_call_mt:,.0f} bp (of 563,564 bp)")

# ذخیره جدول عمق و جایگاه‌های قابل فراخوانی هر نمونه
with (OUT / "sample_depths_and_callable_216.tsv").open("w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["Sample_ID", "CP_LSC_SSC_Med", "CP_IRa_Med", "IRa_Ratio", "MT_Med", "Callable_CP_bp", "Callable_MT_bp"])
    for s, ccp, cmt in zip(samples, call_cp_list, call_mt_list):
        w.writerow([s, f"{med_lsc_m[s]:.1f}", f"{med_ira_m[s]:.1f}", f"{med_ira_m[s]/max(1,med_lsc_m[s]):.2f}", f"{med_mt_m[s]:.1f}", ccp, cmt])

# فیلتر دقیق VCF (AD>=90%, DP_AD>=10, 0.3-2.0x BAM depth با 2x برای IRa, QUAL/MQ>=30, F_MISSING<=10%)
def filter_vcf(raw_vcf, out_prefix, is_cp):
    out_vcf = OUT / f"{out_prefix}.vcf.gz"
    out_fa  = OUT / f"{out_prefix}.fasta"
    seqs = []
    hdr_samples = []
    kept = ira_kept = 0
    with gzip.open(raw_vcf, "rt") as fin, gzip.open(out_vcf, "wt") as fout:
        for line in fin:
            if line.startswith("##"):
                fout.write(line); continue
            if line.startswith("#CHROM"):
                hdr = line.rstrip("\n").split("\t")
                hdr_samples = [Path(x).name.replace(".irb_masked.bam", "") for x in hdr[9:]]
                seqs = [[] for _ in hdr_samples]
                fout.write("\t".join(hdr[:9] + hdr_samples) + "\n")
                continue
            p = line.rstrip("\n").split("\t")
            pos, ref, alt = int(p[1]), p[3], p[4]
            if len(ref) != 1 or len(alt) != 1: continue
            if is_cp and pos > 129916: continue
            if (not is_cp) and (pos in mt_mask_set): continue
            if p[5] != "." and float(p[5]) < 30: continue
            mq = 60.0
            for kv in p[7].split(";"):
                if kv.startswith("MQ="): mq = float(kv.split("=")[1]); break
            if mq < 30: continue

            fmt = p[8].split(":")
            i_ad = fmt.index("AD")
            new_flds, new_gts = [], []
            n_miss = ac0 = ac1 = 0
            for s, fld in zip(hdr_samples, p[9:]):
                sub = fld.split(":")
                ads = [int(x) if x.isdigit() else 0 for x in sub[i_ad].split(",")]
                a0, a1 = (ads[0] if len(ads)>0 else 0), (ads[1] if len(ads)>1 else 0)
                tot = a0 + a1
                if is_cp:
                    d_bam = cp_dp_at_pos[s].get(pos, 0)
                    exp = 2.0 * med_lsc_m[s] if (86613 <= pos <= 112354) else med_lsc_m[s]
                else:
                    d_bam = mt_dp_at_pos[s].get(pos, 0)
                    exp = med_mt_m[s]
                if tot < 10 or not (0.3 * exp <= d_bam <= 2.0 * exp):
                    gt = "."
                elif a0 / tot >= 0.90:
                    gt = "0"
                elif a1 / tot >= 0.90:
                    gt = "1"
                else:
                    gt = "."
                if gt == ".": n_miss += 1
                elif gt == "0": ac0 += 1
                else: ac1 += 1
                sub[0] = gt
                new_flds.append(":".join(sub))
                new_gts.append(gt)

            if (n_miss / len(hdr_samples)) > 0.10 or ac0 == 0 or ac1 == 0:
                continue
            kept += 1
            if is_cp and (86613 <= pos <= 112354):
                ira_kept += 1
            fout.write("\t".join(p[:9] + new_flds) + "\n")
            for i, gt in enumerate(new_gts):
                seqs[i].append(ref if gt == "0" else (alt if gt == "1" else "N"))

    with out_fa.open("w") as outf:
        for s, sq in zip(hdr_samples, seqs):
            outf.write(f">{s}\n{''.join(sq)}\n")
    return {s: "".join(sq) for s, sq in zip(hdr_samples, seqs)}, kept, ira_kept

cp_seqs, cp_kept, cp_ira_kept = filter_vcf(OUT / "cp_216_irb_raw.vcf.gz", "cp_216_irb_ad90_reldp", True)
mt_seqs, mt_kept, _           = filter_vcf(OUT / "mt_216_irb_raw.vcf.gz", "mt_216_irb_ad90_reldp_L12", False)
print(f"\n=== Filtered 216-sample SNPs (IRb-masked remapping) ===")
print(f"  CP total SNPs = {cp_kept} (recovered inside IRa 86,613-112,354: {cp_ira_kept} SNPs!)")
print(f"  MT total SNPs = {mt_kept} (L1+L2 masked)")

# تحلیل هاپلوتایپ و تنوع با هر دو قاعده 0%-N و N<=1% و مخرج واقعی طول قابل فراخوانی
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

def run_stats(org, seqs, callable_bp, max_site_miss):
    tag = "0pctN" if max_site_miss == 0 else "1pctN"
    n_sites = len(next(iter(seqs.values())))
    keep_s = [s for s in seqs if (seqs[s].count("N") / n_sites) <= 0.05]
    cols = [j for j in range(n_sites) if (sum(1 for s in keep_s if seqs[s][j] == "N") / len(keep_s)) <= max_site_miss]

    # ابتدا هاپلوتایپ‌های کامل (بدون N در cols) را می‌سازیم؛ نمونه‌هایی که فقط 1-2 N دارند اگر یکتا به یک هاپلوتایپ بخورند ملحق می‌شوند، وگرنه در گروه Unresolved ثبت می‌شوند
    full_groups = defaultdict(list)
    partial_s = []
    for s in keep_s:
        sub = "".join(seqs[s][j] for j in cols)
        if "N" not in sub:
            full_groups[sub].append(s)
        else:
            partial_s.append((s, sub))

    unresolved = []
    for s, sub in partial_s:
        matches = [hseq for hseq in full_groups if all(a == b or a == "N" for a, b in zip(sub, hseq))]
        if len(matches) == 1:
            full_groups[matches[0]].append(s)
        else:
            unresolved.append((s, len(matches)))

    ranked = sorted(full_groups.items(), key=lambda kv: -len(kv[1]))
    grp_names = ["Iranian", "Mediterranean_Cultivated", "Mediterranean_Wild", "Outgroup_Cuspidata"]
    print(f"\n=== {org} [{tag}] (n={len(keep_s)}/216 <=5% N, {len(cols)}/{n_sites} SNPs -> {len(ranked)} haplotypes, unresolved={len(unresolved)}) ===")
    if unresolved:
        print("  Unresolved partial-N samples: " + ", ".join(f"{s}(matches {m} haps)" for s, m in unresolved))
    print(f"{'Hap':5s} | {'Tot':3s} | {'Iran':4s} | {'Med_C':5s} | {'Med_W':5s} | {'Cusp':4s} | {'Examples'}")
    print("-" * 88)
    iran_h = iran_priv = 0
    with (OUT / f"{org.lower()}_216_irb_haplotypes_{tag}.tsv").open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["Haplotype", "Total"] + grp_names + ["Samples"])
        for idx, (hseq, members) in enumerate(ranked, 1):
            cnts = Counter(get_group(meta_map[m]) for m in members)
            if cnts["Iranian"] > 0:
                iran_h += 1
                if cnts["Iranian"] == len(members): iran_priv += 1
            ex = ", ".join(members[:6]) + ("..." if len(members) > 6 else "")
            print(f"H{idx:02d}   | {len(members):3d} | {cnts['Iranian']:4d} | {cnts['Mediterranean_Cultivated']:5d} | {cnts['Mediterranean_Wild']:5d} | {cnts['Outgroup_Cuspidata']:4d} | {ex}")
            w.writerow([f"{org}_H{idx:02d}", len(members)] + [cnts[g] for g in grp_names] + [",".join(members)])
    print(f"  -> Iranian {org} haplotypes [{tag}]: {iran_h} total ({iran_priv} PRIVATE)")

    # محاسبه Hd و pi با شمارش یک‌باره ارقام تکراری و مخرج واقعی طول قابل فراخوانی
    seen = set()
    dedup = []
    for s in keep_s:
        c = norm_cult(meta_map[s]["Cultivar_or_Name"])
        if c and not c.startswith("wild") and not c.startswith("ic") and not c.startswith("ct"):
            if c in seen: continue
            seen.add(c)
        dedup.append(s)

    # نگاشت نمونه به هاپلوتایپ برای Hd
    s2h = {}
    for idx, (_, members) in enumerate(ranked, 1):
        for m in members: s2h[m] = idx

    print(f"  Diversity [{tag}] (callable denominator = {callable_bp:,.0f} bp, deduplicated cultivars):")
    for gl in ["All_Ingroup (dedup)"] + grp_names[:3]:
        sub = [s for s in dedup if get_group(meta_map[s]) != "Outgroup_Cuspidata"] if gl.startswith("All") else [s for s in dedup if get_group(meta_map[s]) == gl]
        sub_h = [s for s in sub if s in s2h]
        n = len(sub)
        if n < 2: continue
        h_cnts = Counter(s2h[s] for s in sub_h)
        nh = len(sub_h)
        hd = (nh / (nh - 1)) * (1.0 - sum((c / nh) ** 2 for c in h_cnts.values())) if nh >= 2 else 0.0
        # pi (جفت‌به‌جفت با چشم‌پوشی از N)
        diffs = pairs = 0
        sub_seqs = ["".join(seqs[s][j] for j in cols) for s in sub]
        for i in range(n):
            si = sub_seqs[i]
            for j in range(i + 1, n):
                sj = sub_seqs[j]
                diffs += sum(1 for a, b in zip(si, sj) if a != b and a != "N" and b != "N")
                pairs += 1
        pi = (diffs / pairs) / callable_bp
        print(f"    {gl:24s} | n={n:3d} | Haps={len(h_cnts):2d} | Hd={hd:.4f} | pi={pi:.6e}")

run_stats("CP", cp_seqs, mean_call_cp, 0.0)
run_stats("CP", cp_seqs, mean_call_cp, 0.01)
run_stats("MT", mt_seqs, mean_call_mt, 0.0)
run_stats("MT", mt_seqs, mean_call_mt, 0.01)
PYEOF

echo "=== 4. Building final IQ-TREE phylogenies (+ASC, 1000 UFBoot/SH-aLRT) ==="
iqtree3 -s "$OUT/cp_216_irb_ad90_reldp.fasta" -pre "$PHY/cp_216_irb_ad90_reldp" \
  -m MFP+ASC -B 1000 -alrt 1000 -o IC150b -nt AUTO -ntmax 12 --redo
iqtree3 -s "$OUT/mt_216_irb_ad90_reldp_L12.fasta" -pre "$PHY/mt_216_irb_ad90_reldp_L12" \
  -m MFP+ASC -B 1000 -alrt 1000 -o IC150b -nt AUTO -ntmax 12 --redo

echo "=== ALL DONE ==="
