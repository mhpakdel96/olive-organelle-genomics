#!/usr/bin/env python3
import gzip
import re
import shutil
import statistics
import subprocess
from collections import Counter, defaultdict
from pathlib import Path

BASE = Path("/cfs/earth/scratch/xpkk/Olive_Organel")
REF = BASE / "reference" / "OE9_chl-mit.fa"
FAI = BASE / "reference" / "OE9_chl-mit.fa.fai"
OUT = BASE / "results" / "03_variants" / "mt" / "qc_eval"
NORM_VCF = BASE / "results" / "03_variants" / "mt" / "mt_221_norm.vcf.gz"
FILT_VCF = BASE / "results" / "03_variants" / "mt" / "mt_221_filtered_snps.vcf.gz"
OUT.mkdir(parents=True, exist_ok=True)

PAD = 500  # insert-size scale padding (colleague recommendation)

cp_contig, mt_contig, mt_len = None, None, 0
with FAI.open() as fh:
    for line in fh:
        name, length = line.split("\t")[:2]
        if "LR743800.1" in name:
            cp_contig = name
        elif "LR743801.1" in name:
            mt_contig, mt_len = name, int(length)

cp_fa = OUT / "cp_ref.fa"
mt_fa = OUT / "mt_ref.fa"
subprocess.run(["samtools", "faidx", str(REF), cp_contig], stdout=cp_fa.open("w"), check=True)
subprocess.run(["samtools", "faidx", str(REF), mt_contig], stdout=mt_fa.open("w"), check=True)

def merge_intervals(intervals, pad=0):
    if not intervals:
        return []
    padded = sorted((max(0, s - pad), min(mt_len, e + pad)) for s, e in intervals)
    merged = [list(padded[0])]
    for s, e in padded[1:]:
        if s <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], e)
        else:
            merged.append([s, e])
    return [(s, e) for s, e in merged]

def write_bed(intervals, path):
    with path.open("w") as fh:
        for s, e in intervals:
            fh.write(f"{mt_contig}\t{s}\t{e}\n")
    return sum(e - s for s, e in intervals)

def interval_overlap(a_start, a_end, intervals):
    ov = 0
    for s, e in intervals:
        if e <= a_start: continue
        if s >= a_end: break
        ov += min(a_end, e) - max(a_start, s)
    return ov

def in_intervals(pos1, intervals):
    pos0 = pos1 - 1
    for s, e in intervals:
        if s <= pos0 < e:
            return True
        if s > pos0:
            return False
    return False

# --- شناسایی لایه ۱ (MTPT) و لایه ۲ (Self-Repeats) ---
if shutil.which("blastn"):
    METHOD = "BLASTN (length>=100bp, identity>=80%)"
    p1 = subprocess.run(
        ["blastn", "-query", str(cp_fa), "-subject", str(mt_fa),
         "-outfmt", "6 qstart qend sstart send length pident"],
        capture_output=True, text=True, check=True
    )
    mtpt_raw = []
    for line in p1.stdout.splitlines():
        qs, qe, ss, se, alen, pid = line.split("\t")
        if int(alen) >= 100 and float(pid) >= 80.0:
            mtpt_raw.append((min(int(ss), int(se)) - 1, max(int(ss), int(se))))

    p2 = subprocess.run(
        ["blastn", "-query", str(mt_fa), "-subject", str(mt_fa),
         "-outfmt", "6 qstart qend sstart send length pident"],
        capture_output=True, text=True, check=True
    )
    rep_raw = []
    for line in p2.stdout.splitlines():
        qs, qe, ss, se, alen, pid = line.split("\t")
        q1, q2 = min(int(qs), int(qe)) - 1, max(int(qs), int(qe))
        s1, s2 = min(int(ss), int(se)) - 1, max(int(ss), int(se))
        if int(alen) >= 100 and float(pid) >= 80.0 and not (q1 == s1 and q2 == s2):
            rep_raw.append((s1, s2))
            rep_raw.append((q1, q2))
else:
    METHOD = "BWA-MEM 150bp/step50 (aligned_len>=80bp)"
    subprocess.run(["bwa", "index", str(mt_fa)], stderr=subprocess.DEVNULL, check=True)
    def read_seq(p): return "".join(l.strip() for l in p.open() if not l.startswith(">"))
    def make_win(seq, out_p):
        with out_p.open("w") as out:
            for s in range(0, len(seq) - 150 + 1, 50):
                out.write(f">w_{s}\n{seq[s:s+150]}\n")
    def clen(cigar): return sum(int(n) for n, op in re.findall(r"(\d+)([MDN=X])", cigar))

    cp_w, mt_w = OUT / "cp_w.fa", OUT / "mt_w.fa"
    make_win(read_seq(cp_fa), cp_w)
    make_win(read_seq(mt_fa), mt_w)
    mtpt_raw, rep_raw = [], []
    for line in subprocess.run(["bwa", "mem", "-a", "-t", "4", str(mt_fa), str(cp_w)], capture_output=True, text=True, check=True).stdout.splitlines():
        if line.startswith("@"): continue
        c = line.split("\t")
        if int(c[1]) & 4: continue
        rlen = clen(c[5])
        if rlen >= 80:
            mtpt_raw.append((int(c[3]) - 1, int(c[3]) - 1 + rlen))
    for line in subprocess.run(["bwa", "mem", "-a", "-t", "4", str(mt_fa), str(mt_w)], capture_output=True, text=True, check=True).stdout.splitlines():
        if line.startswith("@"): continue
        c = line.split("\t")
        if int(c[1]) & 4: continue
        qs = int(c[0].split("_")[1])
        pos = int(c[3]) - 1
        rlen = clen(c[5])
        if rlen >= 80 and abs(pos - qs) > 250:
            rep_raw.append((pos, pos + rlen))
            rep_raw.append((qs, qs + 150))

iv_mtpt = merge_intervals(mtpt_raw, pad=PAD)
iv_rep  = merge_intervals(rep_raw, pad=PAD)
iv_l12  = merge_intervals(iv_mtpt + iv_rep, pad=0)

bp_mtpt = write_bed(iv_mtpt, OUT / "layer1_mtpt_pad500.bed")
bp_rep  = write_bed(iv_rep,  OUT / "layer2_repeats_pad500.bed")
bp_l12  = write_bed(iv_l12,  OUT / "layer1_2_primary_mask.bed")

# تولید نسخه فیلترشده با آلل غالب >= 90% و F_MISSING <= 0.10 از روی norm VCF
VCF_90 = OUT / "mt_221_ad90_snps.vcf.gz"
cmd_90 = (
    f"bcftools +setGT '{NORM_VCF}' -Ou -- -t q -n . "
    f"-e 'FMT/DP>=10 && ((GT=\"0\" && FMT/AD[*:0]/FMT/DP>=0.90) || (GT=\"1\" && FMT/AD[*:1]/FMT/DP>=0.90))' | "
    f"bcftools view -v snps -m2 -M2 -i 'QUAL>=30 && INFO/MQ>=30 && F_MISSING<=0.10 && AC>0' -Oz -o '{VCF_90}' && "
    f"bcftools index -t '{VCF_90}'"
)
subprocess.run(cmd_90, shell=True, check=True)

# --- تابع ارزیابی مرحله‌ای (بند ۲) ---
def eval_vcf(vcf_path, mask_iv, label):
    samples = []
    seqs = []
    n_snps = 0
    with gzip.open(vcf_path, "rt") as fh:
        for line in fh:
            if line.startswith("##"): continue
            if line.startswith("#CHROM"):
                samples = line.rstrip("\n").split("\t")[9:]
                seqs = [[] for _ in samples]
                continue
            p = line.rstrip("\n").split("\t")
            pos = int(p[1])
            if mask_iv and in_intervals(pos, mask_iv):
                continue
            n_snps += 1
            for i, fld in enumerate(p[9:]):
                gt = fld.split(":")[0]
                seqs[i].append(gt if gt in ("0", "1") else "N")
    smap = {s: "".join(seq) for s, seq in zip(samples, seqs)}
    exact_haps = len(set(smap.values()))
    def rdiff(a, b):
        return sum(1 for x, y in zip(smap[a], smap[b]) if x != y and x != "N" and y != "N")
    d54_55 = rdiff("EU54", "EU55")
    d54_56 = rdiff("EU54", "EU56")
    d55_56 = rdiff("EU55", "EU56")
    masked_bp = sum(e - s for s, e in mask_iv)
    ret_bp = mt_len - masked_bp
    print(f"{label:38s} | {ret_bp:7,d} ({ret_bp/mt_len*100:5.1f}%) | {n_snps:5d} | {exact_haps:3d} | {d54_55:3d}/{d54_56:3d}/{d55_56:3d}")

print(f"\nAligner used for Layer 1 & 2: {METHOD} | Padding = {PAD} bp")
print("\n=== ITEM 2: Step-by-Step Filtering Summary ===")
print(f"{'Step':38s} | {'Retained bp (%)':15s} | {'SNPs':5s} | {'Hap':3s} | {'Picual (54-55/54-56/55-56)'}")
print("-" * 96)
eval_vcf(FILT_VCF, [],      "0. Baseline (AD>=85%, no mask)")
eval_vcf(FILT_VCF, iv_mtpt, "1. + Layer 1 (MTPT, pad=500bp)")
eval_vcf(FILT_VCF, iv_l12,  "2. + Layer 1+2 (MTPT+Repeats)")
eval_vcf(VCF_90,   [],      "3. AD>=90% only (no mask)")
eval_vcf(VCF_90,   iv_l12,  "4. AD>=90% + Layer 1+2 (PRIMARY)")

# --- بند ۱: بررسی دقیق پنجره‌های ۲۵ کیلوبازی پرتراکم ---
print("\n=== ITEM 1: Top Dense 25-kb Windows (Overlap, Allele Balance, Real BAM Relative Depth) ===")
# محاسبه عمق واقعی BAM برای EU54 جهت محاسبه عمق نسبی (DP / median)
bam_eu54 = next((BASE / "results/01_mapping/EU54").glob("*.bam"))
dp_cmd = subprocess.run(["samtools", "depth", "-a", "-r", mt_contig, str(bam_eu54)],
                        capture_output=True, text=True, check=True)
win_dp = defaultdict(list)
all_dp = []
for line in dp_cmd.stdout.splitlines():
    _, pos_s, d_s = line.split("\t")
    pos = int(pos_s)
    d = int(d_s)
    all_dp.append(d)
    win_dp[(pos // 25000) * 25].append(d)
med_dp = statistics.median(all_dp)

# محاسبه میانگین نسبت آلل غالب (Major Allele Fraction) در هر پنجره ۲۵ کیلوبازی از norm VCF
win_snps = Counter()
win_maf_sum = defaultdict(float)
win_maf_n = Counter()
with gzip.open(FILT_VCF, "rt") as fh:
    for line in fh:
        if line.startswith("#"): continue
        p = line.rstrip("\n").split("\t")
        kb = (int(p[1]) // 25000) * 25
        win_snps[kb] += 1
        fmt = p[8].split(":")
        i_ad = fmt.index("AD")
        for fld in p[9:]:
            parts = fld.split(":")
            if parts[0] not in ("0", "1"): continue
            ads = [int(x) for x in parts[i_ad].split(",") if x.isdigit()]
            tot = sum(ads)
            if tot >= 10:
                win_maf_sum[kb] += max(ads) / tot
                win_maf_n[kb] += 1

print(f"(EU54 true MT median depth from BAM = {med_dp:.1f}x)")
print(f"{'Window (kb)':12s} | {'SNPs':4s} | {'MTPT%':6s} | {'Rep%':6s} | {'Mean MajorAF':12s} | {'EU54 RelDepth (win_med/med)'}")
print("-" * 80)
for kb, cnt in win_snps.most_common(10):
    ws, we = kb * 1000, min(mt_len, (kb + 25) * 1000)
    wlen = we - ws
    mtpt_pct = interval_overlap(ws, we, iv_mtpt) / wlen * 100
    rep_pct  = interval_overlap(ws, we, iv_rep) / wlen * 100
    mean_af  = (win_maf_sum[kb] / win_maf_n[kb]) if win_maf_n[kb] else 0.0
    rel_dp   = (statistics.median(win_dp[kb]) / med_dp) if win_dp[kb] else 0.0
    print(f"{kb:3d}-{kb+25:3d} kb  | {cnt:4d} | {mtpt_pct:5.1f}% | {rep_pct:5.1f}% | {mean_af:12.4f} | {rel_dp:6.2f}x")
