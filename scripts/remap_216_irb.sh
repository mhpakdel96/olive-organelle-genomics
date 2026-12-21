#!/bin/bash
set -euo pipefail
export PATH="/cfs/earth/scratch/xpkk/.conda/envs/olive_cp/bin:$PATH"

BASE="/cfs/earth/scratch/xpkk/Olive_Organel"
REF="$BASE/reference/irb_masked/OE9_chl-mit_IRbMasked.fa"
LIST="$BASE/results/08_remapped_irb/samples_216.list"
OUT_DIR="$BASE/results/08_remapped_irb/bams"

SAMPLE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$LIST")
IN_BAM=$(ls "$BASE/results/01_mapping/${SAMPLE}/"*.bam | head -n 1)
OUT_BAM="$OUT_DIR/${SAMPLE}.irb_masked.bam"
TMP="$BASE/results/08_remapped_irb/tmp_${SAMPLE}"
mkdir -p "$TMP"

# استخراج خوانش‌های اندامکی از BAM قبلی (حذف secondary/supplementary)
samtools collate -@ 4 -u -O "$IN_BAM" "$TMP/coll" \
  | samtools fastq -@ 4 -F 0x900 \
      -1 "$TMP/R1.fq" -2 "$TMP/R2.fq" -s "$TMP/SE.fq" -0 /dev/null -

# نگاشت روی مرجع CP(IRb-masked) + MT
bwa-mem2 mem -t 4 -R "@RG\tID:${SAMPLE}\tSM:${SAMPLE}\tPL:ILLUMINA" \
  "$REF" "$TMP/R1.fq" "$TMP/R2.fq" \
  | samtools sort -@ 4 -o "$TMP/pe.bam" -

if [[ -s "$TMP/SE.fq" ]]; then
  bwa-mem2 mem -t 4 -R "@RG\tID:${SAMPLE}\tSM:${SAMPLE}\tPL:ILLUMINA" \
    "$REF" "$TMP/SE.fq" \
    | samtools sort -@ 4 -o "$TMP/se.bam" -
  samtools merge -@ 4 -f "$OUT_BAM" "$TMP/pe.bam" "$TMP/se.bam"
else
  mv "$TMP/pe.bam" "$OUT_BAM"
fi

samtools index -@ 4 "$OUT_BAM"
rm -rf "$TMP"
