# crc-nodal-programme-epithelial-filter

Analysis code and derived summary tables for the study:

**Single-cell epithelial filtering disentangles stromal confounding and uncovers subtype-specific nodal metastasis programs uncoupled from survival in stage I–III colorectal cancer**

The repository contains the R scripts used to assemble the bulk transcriptomic cohorts, derive and test the nodal programme score, perform microenvironment deconvolution and pathway analysis, and carry out the dual-atlas single-cell origin dissection and in silico epithelial filtering. Derived summary tables (the values behind the manuscript's tables and figures) are provided in `results/`; the supplementary tables are provided in `supplementary_tables/`.

## Data sources

Raw data are **not** redistributed here. All datasets are publicly available and should be downloaded from their original repositories.

| Dataset | Source | Use in this study |
|---|---|---|
| GSE39582 | NCBI GEO (GPL570) | Discovery and internal validation cohort |
| GSE41258 | NCBI GEO (GPL96) | External replication |
| GSE14333 | NCBI GEO (GPL570) | Directional consistency |
| GSE17536 | NCBI GEO (GPL570) | Directional consistency |
| TCGA COAD+READ | GDC / PanCanAtlas 2018 (cBioPortal) | External replication and survival endpoints |
| CRC_GSE166555 | TISCH2 | Single-cell atlas 1 |
| CRC_EMTAB8107 | TISCH2 | Single-cell atlas 2 |

Place downloaded files under a local `data/` directory (excluded from version control; see `.gitignore`).

## Requirements

- R (see `sessionInfo.txt` for the version and package versions used)
- Key packages: `CMScaller`, `EPIC`, `xCell`, `limma`, `GSVA`, `fgsea`, `msigdbr`, `survival`, `ggplot2`, `patchwork`, `flextable`, `officer`
- Random seed: `20261121`

## Run order

```
scripts/00_setup.R
scripts/01_data_prep.R
scripts/02_qc_estimate.R
scripts/03_program.R
scripts/04_independence.R
scripts/05_prognosis_external.R
scripts/06_robustness.R
scripts/07_figures.R
scripts/08_tables.R
scripts/09_audit_checks.R
scripts/10_full_table.R
scripts/11_review_fixes.R
scripts/12_prognosis_lrt.R
scripts/13_external_cox_guard.R
scripts/14_external_cox_finalize.R
scripts/15_cms_cris_tcga_pan.R
scripts/16_tme_deconvolution.R
scripts/17_pathway_gsea.R
scripts/18_single_cell_dissection.R
scripts/20_upgrade_tables.R
scripts/21_export_table1_csv.R
scripts/22_sc_summary_table3.R
scripts/23_reorder_supplementary_tables.R
```

Figure scripts are self-contained per figure: `fig1_cohorts.R` … `fig8_single_cell.R`, `figS1_qc.R`.

## Outputs

| Directory | Contents |
|---|---|
| `results/` | Derived summary tables (cohort sizes, differential expression summaries, regression models, survival models, robustness and permutation outputs, deconvolution correlations, GSEA attenuation, single-cell enrichment and replication) |
| `supplementary_tables/` | Supplementary Tables S1–S16 as CSV |

## Notes

- Scripts assume the working directory is the repository root, with input data in `data/` and outputs written to `results/` and `figures/`.
- Expression matrices, probe annotation tables and clinical outcome tables are not included; see the data sources above.
- No individual-level or identifiable data are contained in this repository.

## License

MIT License (see `LICENSE`).
