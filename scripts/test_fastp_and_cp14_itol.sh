#!/bin/bash
set -euo pipefail
export PATH="/cfs/earth/scratch/xpkk/.conda/envs/olive_cp/bin:$PATH"

BASE="/cfs/earth/scratch/xpkk/Olive_Organel"
REF="$BASE/reference/irb_masked/OE9_chl-mit_IRbMasked.fa"
BAMS="$BASE/results/08_remapped_irb/bams"
WORK="$BASE/results/08_remapped_irb/fastp_sensitivity_test"
FROZEN="$BASE/results/10_frozen_215"
mkdir -p "$WORK"

echo "=== PART 1: Generating iTOL annotations for cp_14_haplotypes_stdboot.treefile ==="
python3 - << 'PYEOF'
import csv
from collections import Counter
from pathlib import Path

BASE   = Path("/cfs/earth/scratch/xpkk/Olive_Organel")
OLD    = BASE / "results/07_final_216"
FROZEN = BASE / "results/10_frozen_215"

meta_map = {r["Sample_ID"]: r for r in csv.DictReader((OLD / "olive_216_metadata.tsv").open(), delimiter="\t")}
def get_trait(r):
    if "cuspidata" in r["Taxon_Subspecies"].lower() or r["Geographic_Region"] == "Outgroup_Cuspidata":
        return "Outgroup_Cuspidata"
    if r["Country"] == "Iran": return r["Geographic_Region"]
    if "wild" in r["Status"].lower() or "wild" in r["Cultivar_or_Name"].lower() or "oleaster" in r["Status"].lower():
        return "Mediterranean_Wild"
    return "Mediterranean_Cultivated"

cp_lin_map = {
    "CP_H01": "E1", "CP_H05": "E1",
    "CP_H02": "E2", "CP_H04": "E2", "CP_H07": "E2", "CP_H09": "E2",
    "CP_H03": "E3", "CP_H06": "E3", "CP_H08": "E3",
    "CP_H10": "guanchica/maroccana-like", "CP_H11": "guanchica/maroccana-like",
    "CP_H12": "cuspidata", "CP_H13": "cuspidata", "CP_H14": "cuspidata",
}
lin_colors = {"E1": "#1b9e77", "E2": "#d95f02", "E3": "#7570b3", "guanchica/maroccana-like": "#e7298a", "cuspidata": "#666666"}
reg_colors = {
    "Iran_North": "#0072B2", "Iran_West": "#D55E00", "Iran_Center_South": "#E69F00", "Iran_Southwest": "#CC79A7",
    "Mediterranean_Cultivated": "#009E73", "Mediterranean_Wild": "#56B4E9", "Outgroup_Cuspidata": "#444444",
}
rows = list(csv.DictReader((FROZEN / "cp_215_haplotypes_0pctN.tsv").open(), delimiter="\t"))

with (FROZEN / "itol/itol_cp14_lineage_strip.txt").open("w") as fh:
    ks = list(lin_colors.keys())
    fh.write("DATASET_COLORSTRIP\nSEPARATOR TAB\nDATASET_LABEL\tCP_Lineage\nCOLOR\t#1b9e77\n")
    fh.write("LEGEND_TITLE\tPlastome Lineage\nLEGEND_SHAPES\t" + "\t".join(["1"]*len(ks)) + "\n")
    fh.write("LEGEND_COLORS\t" + "\t".join(lin_colors[k] for k in ks) + "\n")
    fh.write("LEGEND_LABELS\t" + "\t".join(ks) + "\nDATA\n")
    for r in rows:
        lin = cp_lin_map[r["Haplotype"]]
        fh.write(f"{r['Haplotype']}\t{lin_colors[lin]}\t{lin}\n")

with (FROZEN / "itol/itol_cp14_region_multibar.txt").open("w") as fh:
    ks = list(reg_colors.keys())
    fh.write("DATASET_MULTIBAR\nSEPARATOR TAB\nDATASET_LABEL\tRegional_Sample_Counts\nCOLOR\t#0072B2\n")
    fh.write("FIELD_COLORS\t" + "\t".join(reg_colors[k] for k in ks) + "\n")
    fh.write("FIELD_LABELS\t" + "\t".join(ks) + "\nLEGEND_TITLE\tGeographic Region\n")
    fh.write("LEGEND_SHAPES\t" + "\t".join(["1"]*len(ks)) + "\n")
    fh.write("LEGEND_COLORS\t" + "\t".join(reg_colors[k] for k in ks) + "\n")
    fh.write("LEGEND_LABELS\t" + "\t".join(ks) + "\nDATA\n")
    for r in rows:
        cnts = Counter(get_trait(meta_map[m]) for m in r["Samples"].split(","))
        fh.write(f"{r['Haplotype']}\t" + "\t".join(str(cnts[k]) for k in ks) + "\n")
print("  Wrote itol_cp14_lineage_strip.txt & itol_cp14_region_multibar.txt")
PYEOF

echo ""
echo "=== PART 2: Local fastp test (applying EU57-69 strict -q 20 -u 30 -l 50 to 4 EU70-114 samples) ==="
for S in EU75 EU82 EU94 EU108; do
  samtools collate -@ 4 -u -O "$BAMS/${S}.irb_masked.bam" "$WORK/col_${S}" \
    | samtools fastq -@ 4 -1 "$WORK/${S}_r1.fq.gz" -2 "$WORK/${S}_r2.fq.gz" -0 /dev/null -s /dev/null -n 2>/dev/null

  fastp -i "$WORK/${S}_r1.fq.gz" -I "$WORK/${S}_r2.fq.gz" \
        -o "$WORK/${S}_strict_1.fq.gz" -O "$WORK/${S}_strict_2.fq.gz" \
        -w 8 --detect_adapter_for_pe -q 20 -u 30 -l 50 \
        -h "$WORK/${S}_strict.html" -j "$WORK/${S}_strict.json" 2>/dev/null

  bwa-mem2 mem -t 8 -R "@RG\tID:${S}\tSM:${S}\tPL:ILLUMINA" "$REF" \
    "$WORK/${S}_strict_1.fq.gz" "$WORK/${S}_strict_2.fq.gz" 2>/dev/null \
    | samtools fixmate -m -u -@ 4 - - \
    | samtools view -u -G 12 -@ 4 - \
    | samtools sort -@ 4 -m 2G -o "$WORK/${S}.strict_fastp.bam" -
  samtools index "$WORK/${S}.strict_fastp.bam"
  rm -f "$WORK/${S}_r"*.fq.gz "$WORK/${S}_strict_"*.fq.gz
done

echo ""
echo "=== PART 3: Direct ENA re-download of EU57 & EU59 (HTTPS + resume/retry) with default fastp ==="
for PAIR in "EU57:ERR3698231" "EU59:ERR3698229"; do
  S="${PAIR%%:*}"
  ACC="${PAIR##*:}"
  SUB="${ACC:0:6}"
  LAST="00${ACC: -1}"
  URL1="https://ftp.sra.ebi.ac.uk/vol1/fastq/${SUB}/${LAST}/${ACC}/${ACC}_1.fastq.gz"
  URL2="https://ftp.sra.ebi.ac.uk/vol1/fastq/${SUB}/${LAST}/${ACC}/${ACC}_2.fastq.gz"

  echo "  Downloading $S ($ACC) via HTTPS with resume..."
  curl -fSL -C - --retry 15 --retry-delay 10 -o "$WORK/${S}_raw_1.fq.gz" "$URL1"
  curl -fSL -C - --retry 15 --retry-delay 10 -o "$WORK/${S}_raw_2.fq.gz" "$URL2"

  fastp -i "$WORK/${S}_raw_1.fq.gz" -I "$WORK/${S}_raw_2.fq.gz" \
        -o "$WORK/${S}_trim_1.fq.gz" -O "$WORK/${S}_trim_2.fq.gz" \
        --detect_adapter_for_pe --thread 8 \
        --html "$WORK/${S}_def.html" --json "$WORK/${S}_def.json" 2>/dev/null

  bwa-mem2 mem -t 8 -R "@RG\tID:${S}\tSM:${S}\tPL:ILLUMINA" "$REF" \
    "$WORK/${S}_trim_1.fq.gz" "$WORK/${S}_trim_2.fq.gz" 2>/dev/null \
    | samtools fixmate -m -u -@ 4 - - \
    | samtools view -u -G 12 -@ 4 - \
    | samtools sort -@ 4 -m 2G -o "$WORK/${S}.default_fastp.bam" -
  samtools index "$WORK/${S}.default_fastp.bam"
  rm -f "$WORK/${S}_raw_"*.fq.gz "$WORK/${S}_trim_"*.fq.gz
done

echo ""
echo "=== PART 4: Genotype Concordance Summary (All 193 CP & 473 MT Frozen Sites) ==="
python3 - << 'PYEOF'
import gzip, subprocess
from pathlib import Path

BASE   = Path("/cfs/earth/scratch/xpkk/Olive_Organel")
REF    = BASE / "reference/irb_masked/OE9_chl-mit_IRbMasked.fa"
WORK   = BASE / "results/08_remapped_irb/fastp_sensitivity_test"
FROZEN = BASE / "results/10_frozen_215"

tests = [
    ("EU75",  "strict_fastp",  "default -> strict(-q20 -u30 -l50)"),
    ("EU82",  "strict_fastp",  "default -> strict(-q20 -u30 -l50)"),
    ("EU94",  "strict_fastp",  "default -> strict(-q20 -u30 -l50)"),
    ("EU108", "strict_fastp",  "default -> strict(-q20 -u30 -l50)"),
    ("EU57",  "default_fastp", "strict -> default"),
    ("EU59",  "default_fastp", "strict -> default"),
]

for org, vcf_gz in [("CP", FROZEN / "cp_215_frozen.vcf.gz"), ("MT", FROZEN / "mt_215_frozen_biallelic.vcf.gz")]:
    sites = []
    with gzip.open(vcf_gz, "rt") as fh:
        for l in fh:
            if l.startswith("#CHROM"): hdr = l.rstrip("\n").split("\t")[9:]; continue
            if l.startswith("#"): continue
            p = l.rstrip("\n").split("\t")
            sites.append((p[0], int(p[1]), p[3], p[4], {s: f.split(":")[0] for s, f in zip(hdr, p[9:])}))
    reg_f = WORK / f"{org}_sites_215.tsv"
    reg_f.write_text("".join(f"{c}\t{pos}\n" for c, pos, *_ in sites))

    print(f"\n  --- {org} ({len(sites)} frozen sites) ---")
    for s, tag, desc in tests:
        bam = WORK / f"{s}.{tag}.bam"
        if not bam.exists():
            print(f"  {s:6s} ({desc}): BAM missing"); continue
        cmd = f"bcftools mpileup -f {REF} -q 30 -Q 20 -T {reg_f} -a FORMAT/AD,FORMAT/DP -Ou {bam} | bcftools call -m --ploidy 1 -Ov"
        res = subprocess.run(cmd, shell=True, capture_output=True, text=True, check=True)
        new_gt = {}
        for l in res.stdout.splitlines():
            if l.startswith("#"): continue
            p = l.split("\t")
            pos = int(p[1])
            fmt, fld = p[8].split(":"), p[9].split(":")
            ad = fld[fmt.index("AD")] if "AD" in fmt else "."
            if ad == "." or "," not in ad: new_gt[pos] = "."; continue
            vals = list(map(int, ad.split(",")))
            dp = sum(vals)
            if dp < 10 or (max(vals) / dp) < 0.90: new_gt[pos] = "."
            else:
                al_list = [p[3]] + p[4].split(",")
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
        print(f"  {s:6s} [{desc:33s}] | IDENTICAL={same:3d}/{len(sites)} | DISCORDANT={diff} | prevN->called={prev_n} | called->N={newly_n} | diffs={dpos[:3]}")
PYEOF
echo "=== ALL DONE ==="
