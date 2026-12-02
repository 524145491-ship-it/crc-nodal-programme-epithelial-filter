# crc-nodal-programme-epithelial-filter

Analysis code, derived summary tables, and Supplementary Tables S1–S16 accompanying the manuscript:

> **Single-Cell Epithelial Filtering Disentangles Stromal Confounding and Uncovers Subtype-Specific Nodal Metastasis Programmes Uncoupled from Survival in Stage I–III Colorectal Cancer**
>
> Zhaochen Sun, Yixin Wang, Shengnan Ding, Yaping Wang, Qin Tan, Lilei Gu, Yuqi Zhou*

## Overview

This repository provides the locked reproducible R analytical pipeline (Phase 1 discovery/validation/deconvolution and Phase 2 dual-atlas single-cell cellular-origin dissection & in silico epithelial filtering), along with derived summary outputs (`results/`) and Supplementary Tables S1–S16 (`supplementary_tables/`).

All quantitative signatures—the original 100-gene bulk nodal score (`Original bulk 100-gene`), single-cell compartment sub-scores (`sc-Stromal/Vascular`, `sc-Immune/Myeloid`, `sc-NonTME`), and discovery-locked epithelial-filtered scores (`sc-Filtered Epithelial 100`, `sc-Strict Malignant 100`)—are computed via `GSVA::ssgseaParam()` and z-standardized strictly within each post-QC cohort arm separately (GSE39582 discovery `n = 365` and internal validation `n = 107` evaluated independently with zero cross-arm pooling).

## Public Data Sources

No raw patient-level or primary expression matrices are redistributed here. All datasets are publicly available without restriction:

| Dataset | Archive / Source | Platform / Type | Post-QC Cohort Role |
|---|---|---|---|
| **GSE39582** | NCBI GEO | Affymetrix HG-U133 Plus 2.0 (GPL570) | Discovery (`n = 365`) and internal validation (`n = 107`) |
| **TCGA COAD+READ** | GDC & cBioPortal PanCanAtlas 2018 (TCGA-CDR) | RNA-seq log2(TPM + 1) | External replication (`n = 501`; 79 GDC OS / 95 PanCanAtlas PFS events) |
| **GSE41258** | NCBI GEO | Affymetrix HG-U133A (GPL96) | External replication with T stage & MSI (`n = 125`) |
| **GSE14333** | NCBI GEO | Affymetrix HG-U133 Plus 2.0 (GPL570) | Directional consistency via Dukes C vs A/B (`n = 226`) |
| **GSE17536** | NCBI GEO | Affymetrix HG-U133 Plus 2.0 (GPL570) | Directional consistency via stage III vs I/II (`n = 136`) |
| **CRC_GSE166555** | TISCH2 | scRNA-seq curated tables (`CellMetainfo_table.tsv`, `AllDiffGenes_table.tsv`, `CCI_LR.tsv`) | Tumour + adjacent normal atlas 1 (66,050 cells, 12 patients) |
| **CRC_EMTAB8107** | TISCH2 | scRNA-seq curated tables | Tumour + adjacent normal atlas 2 (34,284 cells, 7 paired patients) |

## Requirements & Reproducibility

- **R version:** `R 4.6.1` (full package versions captured in `sessionInfo.txt`)
- **Random seed:** `20261121` (set in `scripts/00_setup.R`)
- **Key CRAN/Bioconductor packages:** `data.table`, `limma`, `CMScaller` (v2.0.1), `EPIC` (v1.1.7), `xCell` (v1.1.0), `GSVA` (v2.6.15), `fgsea` (v1.38.0), `msigdbr` (v26.1.1), `logistf` (v1.26.1), `survival` (v3.8.6), `ggplot2` (v4.0.3), `patchwork` (v1.3.2), `flextable` (v0.9.12), `officer` (v0.7.5)

## Pipeline Execution Order

Run scripts from the repository root after placing downloaded GEO/TCGA/TISCH2 inputs in the paths configured by `scripts/00_setup.R` (`data/`):

1. **Core Phase 1 & sensitivity pipeline:**
   `00_setup.R` → `01_data_prep.R` → `02_qc_estimate.R` → `03_program.R` → `04_independence.R` → `05_prognosis_external.R` → `06_robustness.R` → `07_figures.R` → `08_tables.R` → `09_audit_checks.R` → `10_full_table.R` → `11_review_fixes.R` → `12_prognosis_lrt.R` → `13_external_cox_guard.R` → `14_external_cox_finalize.R`
2. **CMS/CRIS harmonization, deconvolution, Hallmark GSEA & Phase 2 single-cell extension:**
   `15_cms_cris_tcga_pan.R` → `16_tme_deconvolution.R` → `17_pathway_gsea.R` → `18_single_cell_dissection.R` → `20_upgrade_tables.R` → `21_export_table1_csv.R` → `22_sc_summary_table3.R` → `23_reorder_supplementary_tables.R`
   *(Note: No separate script is numbered `19`; standalone helper calls such as `mc_checkpoint()` / `mc_save()` used during original execution can be no-op stubbed or replaced with `ggplot2::ggsave()` in independent environments.)*
3. **Publication figure scripts:**
   `fig1_cohorts.R`, `fig2_program.R`, `fig3_independence.R`, `fig4_prognosis.R`, `fig5_external.R`, `fig6_robustness.R`, `fig7_tme_pathways.R`, `fig8_single_cell.R`, `figS1_qc.R`

## Repository Contents

- `scripts/` — 32 R analysis and figure generation scripts (`00_setup.R`–`23_reorder_supplementary_tables.R`, `fig1_cohorts.R`–`figS1_qc.R`)
- `results/` — 74 derived summary CSV tables backing all main results, figures, and sensitivity audits
- `supplementary_tables/` — Supplementary Tables S1–S16 (`tableS1_cit_cms_concordance.csv` through `tableS16_sc_strict_malignant_deep_tcga.csv`)
- `sessionInfo.txt` — Captured R `sessionInfo()` output from the analytical environment
- `LICENSE` — MIT License

## License

Released under the [MIT License](LICENSE).
