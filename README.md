# Olive Organelle Genomics (Frozen 215-Accession Dataset)

Complete frozen dataset, supplementary tables (S1–S13), publication-ready figures (Figures 1–5 and S1–S7), phylogenetic trees, PopART NEXUS files, iTOL annotation files, reference/mask files, and analysis scripts for the 215-accession *Olea europaea* chloroplast and mitochondrial genome study.

## Directory Structure
- `data/`: Frozen biallelic VCFs (`cp_215_frozen.vcf.gz`, `mt_215_frozen_biallelic.vcf.gz`), haplotype tables, and final metadata (`olive_216_metadata_final.tsv`).
- `reference/`: IRb-masked OE9 organelle reference (`OE9_chl-mit_IRbMasked.fa`) and mitochondrial mask (`mt_mask_L1_L2_plus_farga596k.bed`).
- `trees/`: Haplotype FASTAs and ML trees (`cp_14_haplotypes_stdboot.treefile`, `mt_22_haplotypes_stdboot.treefile`, and 215-sample SH-aLRT trees).
- `popart/`: NEXUS files for PopART Median-Joining networks (`cp_215_popart_by_province.nex`, `mt_215_popart_by_province.nex`).
- `itol/`: Colorstrip and multibar annotation files for iTOL.
- `tables/`: `Supplementary_Tables_S1_S13.xlsx` (all 13 supplementary tables).
- `figures_main/`: Figures 1–5 (PDF & 600 dpi PNG).
- `figures_supp/`: Figures S1–S7 (PDF & 600 dpi PNG).
- `scripts/`: Analysis, verification, and plotting scripts.
