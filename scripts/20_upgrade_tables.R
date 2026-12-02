# ============================================================
# 20_upgrade_tables.R — U6: Publication-grade three-line Word
# tables (Tables 1-3) and upgraded supplementary tables (S10-S14)
# Plan: plan/upgrade_analysis_plan.md (U6)
# ============================================================
source("scripts/00_setup.R")
source("scripts/mc_trace.R")
set.seed(SEED)
suppressPackageStartupMessages({
  library(data.table)
  library(flextable)
  library(officer)
})

co <- readRDS(file.path(PATH$processed, "scored_upgraded.rds"))
master_df <- rbindlist(lapply(names(co), function(nm) {
  d <- as.data.table(co[[nm]]$pheno)[!is.na(qc_outlier) & qc_outlier == FALSE, .(sample)]
  d[, cohort := nm]
  d
}))
master_df <- mc_checkpoint(as.data.frame(master_df), "纳入：读入全5队列质控后统一分型总表", id = "sample")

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

pct <- function(x, denom) ifelse(is.na(x) | denom == 0, "NA", sprintf("%.1f", 100 * x / denom))
med <- function(x) ifelse(all(is.na(x)), "NA", sprintf("%.1f", median(x, na.rm = TRUE)))
cms_str <- function(x) {
  n <- length(x)
  sprintf("%.1f / %.1f / %.1f / %.1f",
          100 * sum(x == "CMS1", na.rm = TRUE) / n,
          100 * sum(x == "CMS2", na.rm = TRUE) / n,
          100 * sum(x == "CMS3", na.rm = TRUE) / n,
          100 * sum(x == "CMS4", na.rm = TRUE) / n)
}

g39 <- co$gse39582$pheno[!is.na(co$gse39582$pheno$qc_outlier) & !co$gse39582$pheno$qc_outlier, ]
dis <- g39[g39$dataset == "discovery", ]
val <- g39[g39$dataset == "validation", ]
tc  <- co$tcga$pheno[!is.na(co$tcga$pheno$qc_outlier) & !co$tcga$pheno$qc_outlier, ]
p41 <- co$gse41258$pheno[!is.na(co$gse41258$pheno$qc_outlier) & !co$gse41258$pheno$qc_outlier, ]
p14 <- co$gse14333$pheno[!is.na(co$gse14333$pheno$qc_outlier) & !co$gse14333$pheno$qc_outlier, ]
p17 <- co$gse17536$pheno[!is.na(co$gse17536$pheno$qc_outlier) & !co$gse17536$pheno$qc_outlier, ]

# ---- Table 1: Cohorts with unified CMS & TCGA PanCanAtlas MSI/PFS ----
t1 <- data.frame(
  Cohort = c("GSE39582 discovery", "GSE39582 validation", "TCGA COAD+READ", "GSE41258", "GSE14333", "GSE17536"),
  Platform = c("GPL570", "GPL570", "RNA-seq", "GPL96", "GPL570", "GPL570"),
  `Analysed, n` = c(nrow(dis), nrow(val), nrow(tc), nrow(p41), nrow(p14), nrow(p17)),
  `N0 / N+` = c(
    sprintf("%d / %d", sum(dis$n_status == "N0"), sum(dis$n_status == "N+")),
    sprintf("%d / %d", sum(val$n_status == "N0"), sum(val$n_status == "N+")),
    sprintf("%d / %d", sum(tc$n_status == "N0"), sum(tc$n_status == "N+")),
    sprintf("%d / %d", sum(p41$n_status == "N0"), sum(p41$n_status == "N+")),
    sprintf("%d / %d*", sum(p14$dukes != "C"), sum(p14$dukes == "C")),
    sprintf("%d / %d*", sum(p17$stage != "3"), sum(p17$stage == "3"))
  ),
  `dMMR / MSI, %` = c(
    pct(sum(dis$mmr_bin == "dMMR", na.rm = TRUE), sum(!is.na(dis$mmr_bin))),
    pct(sum(val$mmr_bin == "dMMR", na.rm = TRUE), sum(!is.na(val$mmr_bin))),
    pct(sum(tc$msi_official == "MSI", na.rm = TRUE), sum(!is.na(tc$msi_official))),
    pct(sum(p41$msi_bin == "MSI-H", na.rm = TRUE), sum(!is.na(p41$msi_bin))),
    "NA", "NA"
  ),
  `CMS1 / 2 / 3 / 4, %` = c(
    cms_str(dis$cms_call), cms_str(val$cms_call), cms_str(tc$cms_call),
    cms_str(p41$cms_call), cms_str(p14$cms_call), cms_str(p17$cms_call)
  ),
  `Events, n (endpoint)` = c(
    sprintf("%d (RFS)", sum(dis$rfs_event == 1, na.rm = TRUE)),
    sprintf("%d (RFS)", sum(val$rfs_event == 1, na.rm = TRUE)),
    sprintf("%d (PFS) / %d (OS)", sum(tc$pfs_event == 1, na.rm = TRUE), sum(tc$os_event == 1, na.rm = TRUE)),
    sprintf("%d (Recurrence)", sum(p41$recur_event == 1, na.rm = TRUE)),
    sprintf("%d (DFS)", sum(p14$dfs_event == 1, na.rm = TRUE)),
    sprintf("%d (DFS)", sum(p17$dfs_event == 1, na.rm = TRUE))
  ),
  `Median observed time (months)` = c(
    med(dis$rfs_time), med(val$rfs_time), med(tc$pfs_months),
    med(p41$fup_time), med(p14$dfs_time), med(p17$dfs_time)
  ),
  check.names = FALSE, stringsAsFactors = FALSE
)
n_tc_msi <- sum(!is.na(tc$msi_official))
n_tc_pfs <- sum(!is.na(tc$pfs_months))
n_41_msi <- sum(!is.na(p41$msi_bin))
style_three_line(
  t1,
  "Table 1. Characteristics of the analysed stage I–III colorectal cancer cohorts after quality control.",
  sprintf("CMS1–CMS4 were assigned uniformly across all cohorts with CMScaller v2.0.1 (remaining percentage unclassified at FDR >= 0.05). *In GSE14333 and GSE17536, Dukes C and stage III serve as directional proxies for node positivity. dMMR/MSI percentages are computed among non-missing cases (TCGA official PanCanAtlas MSI available for %d/%d tumours; GSE41258 MSI available for %d/%d). For TCGA COAD+READ, 79 OS events reflect all 501 post-QC GDC tumours, whereas among the 479 PanCanAtlas-matched tumours there were 95 PFS and 76 OS events. Median observed time is the median of the raw recorded follow-up/survival time field (TCGA reflects PFS_MONTHS among %d matched PanCanAtlas cases), not a Kaplan–Meier estimate.",
          n_tc_msi, nrow(tc), n_41_msi, nrow(p41), n_tc_pfs),
  file.path(ROOT, "manuscript", "tables", "table1_cohorts.docx")
)

# ---- Table 2: Stepwise & unified CMS/CRIS/EPIC N+ association across cohorts ----
ind0 <- fread(file.path(PATH$results, "independence.csv"))
indu <- fread(file.path(PATH$results, "independence_cms_cris.csv"))
epim <- fread(file.path(PATH$results, "epic_adjusted_models.csv"))

t2_raw <- rbindlist(list(
  ind0[set == "discovery" & model %in% c("1 unadjusted", "3 +T+MMR", "4 +T+MMR+CIT", "5 +T+MMR+CIT+stromal+immune"),
       .(Cohort = "GSE39582 discovery", Model = sub("^[0-9] ", "", model), n, n0, n_pos, OR, lower, upper, P, mcFadden)],
  indu[cohort == "GSE39582 discovery" & model %in% c("+T+MMR+CMS", "+T+MMR+CMS+CRIS"),
       .(Cohort = cohort, Model = model, n, n0, n_pos, OR, lower, upper, P, mcFadden)],
  epim[cohort == "GSE39582 discovery" & model == "+T+MMR+CMS+CRIS+EPIC all",
       .(Cohort = cohort, Model = model, n, n0, n_pos, OR, lower, upper, P, mcFadden)],
  ind0[set == "validation" & model %in% c("1 unadjusted", "3 +T+MMR"),
       .(Cohort = "GSE39582 validation", Model = sub("^[0-9] ", "", model), n, n0, n_pos, OR, lower, upper, P, mcFadden)],
  indu[cohort == "GSE39582 validation" & model %in% c("+T+MMR+CMS", "+T+MMR+CMS+CRIS"),
       .(Cohort = cohort, Model = model, n, n0, n_pos, OR, lower, upper, P, mcFadden)],
  indu[cohort == "TCGA COAD+READ" & model %in% c("Unadjusted", "+Clinical", "+Clinical+MSI+CMS", "+Clinical+MSI+CMS+CRIS", "+Clinical+MSI+CMS+stromal+immune"),
       .(Cohort = cohort, Model = model, n, n0, n_pos, OR, lower, upper, P, mcFadden)],
  epim[cohort == "TCGA COAD+READ" & model == "+Clin+MSI+CMS+CRIS+EPIC all",
       .(Cohort = cohort, Model = model, n, n0, n_pos, OR, lower, upper, P, mcFadden)],
  indu[cohort == "GSE41258" & model %in% c("Unadjusted", "+T+MSI+CMS", "+T+MSI+CMS+CRIS", "+T+MSI+CMS+stromal+immune"),
       .(Cohort = cohort, Model = model, n, n0, n_pos, OR, lower, upper, P, mcFadden)]
))
t2 <- data.frame(
  Cohort = t2_raw$Cohort,
  Model = t2_raw$Model,
  n = t2_raw$n,
  `N0 / N+` = sprintf("%d / %d", t2_raw$n0, t2_raw$n_pos),
  `OR per SD (95% CI)` = sprintf("%.2f (%.2f–%.2f)", t2_raw$OR, t2_raw$lower, t2_raw$upper),
  P = ifelse(t2_raw$P < 0.001, "<0.001", sprintf("%.3f", t2_raw$P)),
  `McFadden R2` = sprintf("%.3f", t2_raw$mcFadden),
  check.names = FALSE, stringsAsFactors = FALSE
)
sc_rep_tmp <- fread(file.path(PATH$results, "sc_subscores_replication.csv"))
r_orig <- sc_rep_tmp[score_type == "Original bulk 100-gene" & cohort %in% c("GSE39582 discovery", "GSE39582 validation", "TCGA COAD+READ", "GSE41258")]$r_stromal
style_three_line(
  t2,
  "Table 2. Association between the bulk nodal programme score and lymph node positivity across adjustment tiers and molecular subtyping frameworks.",
  sprintf("OR, odds ratio per 1 arm-specific SD of the programme score. Discovery estimates reflect in-sample selection and are reported descriptively; external inference relies on GSE39582 validation, TCGA COAD+READ and GSE41258. Note the collinearity-induced odds-ratio inflation when ESTIMATE stromal/immune scores (Pearson r = %.2f–%.2f with bulk score across cohorts) are added alongside the score in TCGA and discovery.",
          min(r_orig), max(r_orig)),
  file.path(ROOT, "manuscript", "tables", "table2_independence.docx")
)

# ---- Table 3: Single-cell compartment dissection & in silico epithelial filtering across cohorts ----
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
  sprintf("Adjusted N+ models control for T + MMR + CMS (GSE39582 discovery), T + MMR (GSE39582 validation), T + age + sex + anatomical site + MSI + CMS (TCGA, harmonized identically with Table 2 and Supplementary Table S16), and T + MSI + CMS (GSE41258). Both the Original bulk 100-gene benchmark and all single-cell sub-scores and epithelial-filtered scores were computed and z-standardized strictly within each post-QC cohort arm separately (GSE39582 discovery n = 365 and internal validation n = 107 independently). Primary survival HR reflects collinearity-free Cox models for discovery RFS (n = %d, %d events) and TCGA PFS (n = %d, %d events) controlling for stage, MMR/MSI and CMS (and age/sex in TCGA) without collinear ESTIMATE stroma; adding collinear ESTIMATE stroma (r = %.2f with sc-Stromal/Vascular sub) induces suppression inflation of the sc-Stromal/Vascular TCGA PFS HR from %.2f (P = %.3f) to %.2f (P = %.3f). sc-Strict Malignant 100 was derived strictly within the %d single-cell-verified malignant-marker gene universe excluding stromal and immune markers from curated TISCH2 tumour-plus-adjacent-normal atlases CRC_GSE166555 and CRC_EMTAB8107.",
          g39_rfs_full$n, g39_rfs_full$events, tc_pfs_full$n, tc_pfs_full$events,
          tc_str_row$r_stromal, tc_str_row$HR_surv_adj, tc_str_row$P_surv_adj,
          tc_str_row$HR_surv_with_stroma, tc_str_row$P_surv_with_stroma, n_strict_univ),
  file.path(ROOT, "manuscript", "tables", "table3_single_cell.docx")
)

# ---- Copy upgraded supplementary CSVs (S12-S16; S1-S11 managed by 23_reorder_supplementary_tables.R) ----
sup <- file.path(ROOT, "manuscript", "supplementary")
dir.create(sup, showWarnings = FALSE, recursive = TRUE)
gsea_merged <- rbind(
  fread(file.path(PATH$results, "gsea_hallmark_attenuation.csv")),
  fread(file.path(PATH$results, "gsea_tcga_attenuation.csv")),
  fill = TRUE
)
fwrite(gsea_merged, file.path(PATH$results, "gsea_all_cohorts_attenuation.csv"))
file.copy(file.path(PATH$results, "score_tme_cell_corr.csv"), file.path(sup, "tableS12_tme_deconvolution_corr.csv"), overwrite = TRUE)
file.copy(file.path(PATH$results, "gsea_all_cohorts_attenuation.csv"), file.path(sup, "tableS13_gsea_hallmark_attenuation.csv"), overwrite = TRUE)
file.copy(file.path(PATH$results, "sc_gene_origin.csv"), file.path(sup, "tableS14_sc_gene_origin.csv"), overwrite = TRUE)
file.copy(file.path(PATH$results, "sc_lineage_enrichment.csv"), file.path(sup, "tableS15_sc_lineage_enrichment.csv"), overwrite = TRUE)
file.copy(file.path(PATH$results, "sc_strict_malignant_deep_tcga.csv"), file.path(sup, "tableS16_sc_strict_malignant_deep_tcga.csv"), overwrite = TRUE)

save_session("20_upgrade_tables")
cat("U6 20_upgrade_tables.R complete.\n")
