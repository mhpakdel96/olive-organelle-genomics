<div align="center">

# Comparative Organelle Genomics of 215 Iranian and Mediterranean Olive Accessions

**Dual Maternal Phylogenomics, Diagnostic Iranian Alleles, and Mitochondrial Structural Variation in *Olea europaea* L.**

<p>
  <img src="https://img.shields.io/badge/Species-Olea%20europaea%20L.-6B8E4E?style=flat-square" alt="Species" />
  <img src="https://img.shields.io/badge/Cohort-215%20Frozen%20Accessions-3D6E85?style=flat-square" alt="Cohort" />
  <img src="https://img.shields.io/badge/Organelles-Plastome%20%2B%20Mitogenome-C05640?style=flat-square" alt="Organelles" />
  <img src="https://img.shields.io/badge/Data-Open%20Science-D99B38?style=flat-square" alt="Open Science" />
  <a href="LICENSE"><img src="https://img.shields.io/badge/License-MIT-5E6469?style=flat-square" alt="License" /></a>
  <!-- پس از گرفتن DOI از Zenodo، خط زیر را از حالت کامنت خارج و کد DOI را جایگزین کنید -->
  <!-- <a href="https://doi.org/10.5281/zenodo.XXXXXXX"><img src="https://zenodo.org/badge/DOI/10.5281/zenodo.XXXXXXX.svg" alt="DOI" /></a> -->
</p>

<p>
  <a href="#overview">Overview</a> •
  <a href="#key-findings">Key Findings</a> •
  <a href="#main-figures">Main Figures</a> •
  <a href="#repository-structure">Repository Structure</a> •
  <a href="#reproducibility">Reproducibility</a> •
  <a href="#citation">Citation</a>
</p>

<br />

<img src="graphical_abstract.png" alt="Graphical Abstract: Comparative Organelle Genomics of 215 Olive Accessions" width="100%" />

</div>

---

## Overview

This repository provides the complete frozen dataset, curated metadata, supplementary tables (**S1–S13**), publication-ready main and supplementary figures (**Figures 1–5** and **S1–S7**), phylogenetic trees, haplotype network inputs, iTOL annotations, reference/mask coordinates, and bioinformatic scripts accompanying our comparative chloroplast (**CP**) and mitochondrial (**MT**) genomic study of **215 *Olea europaea* accessions** (106 Iranian, 95 Mediterranean cultivated, 11 Mediterranean wild, and 3 *O. e. subsp. cuspidata* outgroups; excluding mixed accession `EU103`).

---

## Key Findings

| Metric / Analysis | Chloroplast (Plastome) | Mitochondrion (Mitogenome) |
| :--- | :--- | :--- |
| **Reference (IRb-masked Farga)** | `LR743800.1` (129,916 bp unmasked) | `LR743801.1` (755,572 bp; 562,631 bp unmasked) |
| **Frozen Biallelic SNPs (n = 215)** | 193 SNPs (130 PI, 63 singletons) | 473 SNPs (353 PI, 120 singletons) |
| **0%-N Core Haplotype Set** | 157 SNPs / 94,549 bp → **14 chlorotypes** (n = 212) | 325 SNPs / 476,773 bp → **22 mitotypes** (n = 206) |
| **N ≤ 1% Sensitivity Set** | 176 SNPs / 102,645 bp → **17 chlorotypes** | 401 SNPs / 516,873 bp → **23 mitotypes** |
| **CP–MT Co-inheritance (Mantel)** | Ingroup 0%-N: **$r = 0.9908$** ($P = 0.0005$) | Within-E1 (all sites): **$r = 0.7877$** ($P = 0.0005$) |
| **Global AMOVA (3 Groups)** | — | $\Phi_{ST} = 0.3142$ ($P = 0.001$; `pegas::amova` verified) |
| **Iranian Diagnostic MT Markers** | — | **35 SNPs** (6 nuclear-CLEAN, 25 REF-match, 4 ALT-match; 7 `MT_H03`-private alleles) |
| **Lineage-Specific Structural Variant** | — | **14-kb segment (456–470 kb)** present in **E3** (~1.05× depth), absent in E1/E2/*cuspidata* |

---

## Main Figures

Click below to preview the main publication figures directly (high-resolution 600 dpi PNG & vector PDF files are in [`figures_main/`](figures_main/)):

<details>
<summary><b>Figure 1</b> — Geographic distribution of 215 accessions and Iranian provincial mitotype composition</summary>
<br />
<p align="center"><img src="figures_main/Figure_1_Maps.png" width="95%" alt="Figure 1 Maps" /></p>
</details>

<details>
<summary><b>Figure 2</b> — Chloroplast (14 chlorotypes) and mitochondrial (22 mitotypes) minimum spanning networks</summary>
<br />
<p align="center"><img src="figures_main/Figure_2_Haplotype_Networks.png" width="95%" alt="Figure 2 Haplotype Networks" /></p>
</details>

<details>
<summary><b>Figure 3</b> — Mirrored maximum-likelihood phylogenies (CP vs. MT) showing maternal co-inheritance and 14-kb SV</summary>
<br />
<p align="center"><img src="figures_main/Figure_3_Mirrored_Trees.png" width="95%" alt="Figure 3 Mirrored Trees" /></p>
</details>

<details>
<summary><b>Figure 4</b> — Allelic matrix of the 35 Iranian diagnostic mitochondrial SNPs and chloroplast site CP_66347</summary>
<br />
<p align="center"><img src="figures_main/Figure_4_Allelic_Matrix_35SNPs.png" width="95%" alt="Figure 4 Allelic Matrix" /></p>
</details>

<details>
<summary><b>Figure 5</b> — Normalized read-depth profiles, breakpoint structure, and lineage distribution of the 14-kb MT segment</summary>
<br />
<p align="center"><img src="figures_main/Figure_5_14kb_Segment.png" width="95%" alt="Figure 5 14-kb Segment" /></p>
</details>

---

## Repository Structure

| Folder / File | Description |
| :--- | :--- |
| [`assets/`](assets/) | Graphical abstract used in this repository overview. |
| [`data/`](data/) | Frozen biallelic VCFs (`cp_215_frozen.vcf.gz`, `mt_215_frozen_biallelic.vcf.gz`), 0%-N haplotype tables, and curated metadata (`olive_216_metadata_final.tsv`). |
| [`reference/`](reference/) | IRb-masked Farga organelle reference (`OE9_chl-mit_IRbMasked.fa`) and mitochondrial repeat/MTPT/Farga-596kb mask (`mt_mask_L1_L2_plus_farga596k.bed`). |
| [`trees/`](trees/) | Haplotype FASTA alignments, IQ-TREE ML trees (1,000 standard bootstrap), and full 215-sample SH-aLRT trees. |
| [`popart/`](popart/) | NEXUS files with geographic/provincial trait matrices for haplotype network analysis. |
| [`itol/`](itol/) | Colorstrip and multibar annotation datasets ready for iTOL visualization. |
| [`tables/`](tables/) | Complete 13-sheet workbook [`Supplementary_Tables_S1_S13.xlsx`](tables/Supplementary_Tables_S1_S13.xlsx). |
| [`figures_main/`](figures_main/) | Publication-ready **Figures 1–5** (vector PDF & 600 dpi PNG). |
| [`figures_supp/`](figures_supp/) | Publication-ready **Figures S1–S7** (vector PDF & 600 dpi PNG). |
| [`scripts/`](scripts/) | Mapping, filtering, verification, AMOVA/Mantel, and figure-generation scripts. |
| [`SOFTWARE_VERSIONS.txt`](SOFTWARE_VERSIONS.txt) | Exact versions of all bioinformatic tools and libraries used in the frozen pipeline. |

---

## Reproducibility

Core tools used to generate the frozen dataset include `fastp` (v1.4.0), `bwa-mem2` (v2.2.1), `samtools` (v1.21/1.25), `bcftools`, `BLAST+`, `IQ-TREE` (v3.1.4, `K3Pu+ASC`), `R` (`ape`, `pegas` v1.4), and `Python 3` (`matplotlib`, `numpy`, `scipy`, `networkx`, `openpyxl`). See [`SOFTWARE_VERSIONS.txt`](SOFTWARE_VERSIONS.txt) and [`scripts/`](scripts/) for full parameters and filtering thresholds.

---

## Data Availability & Citation

* **Raw Sequencing Reads (NCBI SRA / ENA):**
  * Newly generated panel (100 Iranian IOGBM accessions + 2 Greek comparators, `Manaki` and `Amigdalolia`; *n* = 102): BioProject **[`PRJNA1542630`](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1542630)**
  * Four commercial Iranian cultivars (`Mari`, `Shenge`, `Zard`, `Dezful`): BioProject **[`PRJNA1542632`](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1542632)**
  * Public Mediterranean and *O. e. subsp. cuspidata* comparative cohorts: BioProjects **[`PRJNA556567`](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA556567)**, **[`PRJEB35540`](https://www.ebi.ac.uk/ena/browser/view/PRJEB35540)**, and **[`PRJNA782823`](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA782823)** (individual Run and BioSample accessions in Supplementary Table S1).
* **Organelle Reference (`Farga` OE9):** Chloroplast [`LR743800.1`](https://www.ncbi.nlm.nih.gov/nuccore/LR743800.1) and mitogenome [`LR743801.1`](https://www.ncbi.nlm.nih.gov/nuccore/LR743801.1).
* **License:** Code and scripts are released under the [MIT License](LICENSE).

If you use these data or scripts in your work, please cite:

```bibtex
@article{Pakdel2026OliveOrganelle,
  title   = {Comparative Organelle Genomics of Iranian and Mediterranean Olive Accessions},
  author  = {Pakdel, Mohammad Hossein and Shariati, Vahid and Asadi, AliAkbar and Abbasi, Shahsanam and Karamatlou, Issa and Zeng, Yanfei and Tavakol, Elahe and Jianguo, Zhang and Hosseini Mazinani, Mehdi},
  journal = {Manuscript in preparation},
  year    = {2026},
  url     = {[https://github.com/mhpakdel96/olive-organelle-genomics](https://github.com/mhpakdel96/olive-organelle-genomics)}
}EOF
