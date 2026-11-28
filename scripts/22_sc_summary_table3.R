# ============================================================
# 22_sc_summary_table3.R — Export reproducible single-cell atlas
# summary CSV (backing cell/patient counts in manuscript) and
# harmonize Table 3 footnote TISCH2 accession IDs (CRC_GSE166555,
# CRC_EMTAB8107) without altering any statistical results
# ============================================================
source("scripts/00_setup.R")
source("scripts/mc_trace.R")
set.seed(SEED)

suppressPackageStartupMessages({
  library(data.table)
  library(flextable)
  library(officer)
})

# ---- 1. Export reproducible single-cell atlas summary CSV ----
m1 <- fread("data/archives/tisch/CRC_GSE166555/current/CRC_GSE166555_CellMetainfo_table.tsv")
m2 <- fread("data/archives/tisch/CRC_EMTAB8107/current/CRC_EMTAB8107_CellMetainfo_table.tsv")
m1 <- as.data.table(mc_checkpoint(as.data.frame(m1), "纳入：单细胞图谱1 CRC_GSE166555 细胞注释总表", id = "Cell", side = TRUE))
m2 <- as.data.table(mc_checkpoint(as.data.frame(m2), "纳入：单细胞图谱2 CRC_EMTAB8107 细胞注释总表", id = "Cell", side = TRUE))

count_paired_patients <- function(dt) {
  stopifnot("Tissue" %in% names(dt), "Patient" %in% names(dt))
  pt_tis <- unique(dt[, .(Patient, Tissue)])
  sum(pt_tis[, .N, by = Patient]$N >= 2)
}

sc_atlas_summary <- data.table(
  atlas = c("CRC_GSE166555", "CRC_EMTAB8107"),
  n_cells = c(nrow(m1), nrow(m2)),
  n_tumor_cells = c(sum(m1$Tissue == "Tumor"), sum(m2$Tissue == "Tumor")),
  n_normal_cells = c(sum(m1$Tissue == "Normal"), sum(m2$Tissue == "Normal")),
  pct_normal_cells = round(100 * c(mean(m1$Tissue == "Normal"), mean(m2$Tissue == "Normal")), 1),
  n_patients = c(uniqueN(m1$Patient), uniqueN(m2$Patient)),
  n_paired_patients = c(count_paired_patients(m1), count_paired_patients(m2))
)
fwrite(sc_atlas_summary, file.path(PATH$results, "sc_atlas_summary.csv"))
print(sc_atlas_summary)

# ---- 2. Rebuild Table 3 with harmonized TISCH2 accession IDs ----
style_three_line <- function(df, caption_text, footnote_text, target_docx) {
  ft <- flextable(df)
  ft <- fontsize(ft, size = 8, part = "all")
  ft <- font(ft, fontname = "Arial", part = "all")
  ft <- bold(ft, part = "header")
  ft <- border_remove(ft)
  ft <- hline_top(ft, border = fp_border(width = 1.2), part = "header")
  ft <- hline_bottom(ft, border = fp_border(width = 1.2), part = "header")
  ft <- hline_bottom(ft, border = fp_border(width = 1.2), part = "body")
  ft <- align(ft, align = "left", part = "all")
  ft <- autofit(ft)
  ft <- set_caption(ft, caption_text)
  doc <- read_docx()
  doc <- body_add_flextable(doc, ft)
  doc <- body_add_par(doc, footnote_text, style = "Normal")
  print(doc, target = target_docx)
}

sc_rep <- fread(file.path(PATH$results, "sc_subscores_replication.csv"))
t3_raw <- sc_rep[cohort %in% c("GSE39582 discovery", "GSE39582 validation", "TCGA COAD+READ", "GSE41258") &
                 score_type %in% c("Original bulk 100-gene", "sc-Stromal/Vascular sub", "sc-Immune/Myeloid sub",
                                   "sc-Filtered Epithelial 100", "sc-Strict Malignant 100")]
t3 <- data.frame(
  Cohort = t3_raw$cohort,
  `Score definition` = t3_raw$score_type,
  `r (Stroma)` = sprintf("%.2f", t3_raw$r_stromal),
  `r (EPIC CAFs)` = sprintf("%.2f", t3_raw$r_epic_caf),
  `Adjusted OR (95% CI)` = sprintf("%.2f (%.2f–%.2f)", t3_raw$OR_adj_subtype, t3_raw$lower_adj, t3_raw$upper_adj),
  `P (N+)` = ifelse(t3_raw$P_adj < 0.001, "<0.001", sprintf("%.3f", t3_raw$P_adj)),
  `Adjusted HR (95% CI)` = ifelse(is.na(t3_raw$HR_surv_adj), "—",
                                  sprintf("%.2f (%.2f–%.2f)", t3_raw$HR_surv_adj, t3_raw$lower_surv_adj, t3_raw$upper_surv_adj)),
  `P (Survival)` = ifelse(is.na(t3_raw$P_surv_adj), "—", ifelse(t3_raw$P_surv_adj < 0.001, "<0.001", sprintf("%.3f", t3_raw$P_surv_adj))),
  check.names = FALSE, stringsAsFactors = FALSE
)
sc_epi_disc <- fread(file.path(PATH$results, "sc_epithelial_filtered_discovery.csv"))
n_strict_univ <- sc_epi_disc[grepl("Strict Malignant", universe)]$n_genes_tested[1]
tc_pfs_full <- fread(file.path(PATH$results, "tcga_pfs_dss_cox.csv"))[grepl("PFS.*full", endpoint)][1]
g39_rfs_full <- fread(file.path(PATH$results, "prognosis.csv"))[2]
tc_str_row <- sc_rep[cohort == "TCGA COAD+READ" & score_type == "sc-Stromal/Vascular sub"][1]

style_three_line(
  t3,
  "Table 3. Single-cell cellular-origin sub-scores and in silico epithelial-filtered nodal discovery across cohorts.",
  sprintf("Adjusted N+ models control for T + MMR + CMS (GSE39582 discovery), T + MMR (GSE39582 validation), T + age + sex + anatomical site + MSI + CMS (TCGA, harmonized identically with Table 2 and Supplementary Table S16), and T + MSI + CMS (GSE41258). The Original bulk 100-gene benchmark retains the Phase 1 post-QC cohort-standardized scaling matching Table 2; all newly derived single-cell sub-scores and epithelial-filtered scores were computed and z-standardized strictly within each post-QC cohort arm separately. Primary survival HR reflects collinearity-free Cox models for discovery RFS (n = %d, %d events) and TCGA PFS (n = %d, %d events) controlling for stage, MMR/MSI and CMS (and age/sex in TCGA) without collinear ESTIMATE stroma; adding collinear ESTIMATE stroma (r = %.2f with sc-Stromal/Vascular sub) induces suppression inflation of the sc-Stromal/Vascular TCGA PFS HR from %.2f (P = %.3f) to %.2f (P = %.3f). sc-Strict Malignant 100 was derived strictly within the %d single-cell-verified malignant-marker gene universe excluding stromal and immune markers from curated TISCH2 tumour-plus-adjacent-normal atlases CRC_GSE166555 and CRC_EMTAB8107.",
          g39_rfs_full$n, g39_rfs_full$events, tc_pfs_full$n, tc_pfs_full$events,
          tc_str_row$r_stromal, tc_str_row$HR_surv_adj, tc_str_row$P_surv_adj,
          tc_str_row$HR_surv_with_stroma, tc_str_row$P_surv_with_stroma, n_strict_univ),
  file.path(ROOT, "manuscript", "tables", "table3_single_cell.docx")
)
cat("22_sc_summary_table3.R complete.\n")
