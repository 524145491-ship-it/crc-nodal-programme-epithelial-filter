# ============================================================
# 08_tables.R  —  S12 三线表（Word）
# 输出：manuscript/tables/table1_cohorts.docx
#       manuscript/tables/table2_independence.docx
#       manuscript/supplementary/tableS1_program_genes.csv
#       manuscript/supplementary/tableS2_robustness.csv
#       manuscript/supplementary/tableS3_within_cit.csv
#       manuscript/supplementary/tableS4_external.csv
# ============================================================
source("scripts/00_setup.R")
suppressPackageStartupMessages({ library(flextable); library(officer) })

co <- readRDS(file.path(PATH$processed, "scored.rds"))
g <- co$gse39582$pheno
g <- g[!is.na(g$qc_outlier) & !g$qc_outlier, ]

pct <- function(x, denom) ifelse(is.na(x), NA, sprintf("%.1f", 100 * x / denom))
med <- function(x) ifelse(all(is.na(x)), NA, sprintf("%.1f", median(x, na.rm = TRUE)))

make_row <- function(nm, d, n_sub, n0, npos, t34, dmmr, cit, ev, time, tlab) {
  data.frame(
    Cohort = nm, Platform = d,
    `Analysed, n` = n_sub,
    `N0 / N+` = sprintf("%d / %d", n0, npos),
    `T3–T4, %` = pct(t34, n_sub),
    `dMMR, %` = ifelse(is.na(dmmr), "NA", pct(dmmr, n_sub)),
    `CIT C1–C3 / C4–C6, %` = cit,
    `Events, n` = ev,
    `Median observed time (months)` = time,
    `Event type` = tlab,
    check.names = FALSE, stringsAsFactors = FALSE)
}

cit_split <- function(x) {
  x <- factor(x)
  if (!any(grepl("^C", levels(x)))) return("NA")
  sprintf("%s / %s", pct(sum(x %in% c("C1", "C2", "C3")), length(x)),
          pct(sum(x %in% c("C4", "C5", "C6")), length(x)))
}

dis <- g[g$dataset == "discovery", ]; val <- g[g$dataset == "validation", ]
tc <- co$tcga$pheno; tc <- tc[!is.na(tc$qc_outlier) & !tc$qc_outlier, ]
p41 <- co$gse41258$pheno; p41 <- p41[!is.na(p41$qc_outlier) & !p41$qc_outlier, ]

tab <- rbind(
  make_row("GSE39582 discovery", "GPL570", nrow(dis), sum(dis$n_status == "N0"), sum(dis$n_status == "N+"),
           sum(dis$t_stage %in% c("3", "4")), sum(dis$mmr_bin == "dMMR", na.rm = TRUE),
           cit_split(dis$cit), sum(dis$rfs_event == 1, na.rm = TRUE), med(dis$rfs_time), "RFS"),
  make_row("GSE39582 validation", "GPL570", nrow(val), sum(val$n_status == "N0"), sum(val$n_status == "N+"),
           sum(val$t_stage %in% c("3", "4")), sum(val$mmr_bin == "dMMR", na.rm = TRUE),
           cit_split(val$cit), sum(val$rfs_event == 1, na.rm = TRUE), med(val$rfs_time), "RFS"),
  make_row("TCGA COAD+READ", "RNA-seq", nrow(tc), sum(tc$n_status == "N0"), sum(tc$n_status == "N+"),
           sum(tc$t_stage %in% c("T3", "T4")), NA,
           "NA", sum(tc$os_event == 1, na.rm = TRUE), med(tc$os_time / 30.44), "OS"),
  make_row("GSE41258", "GPL96", nrow(p41), sum(p41$n_status == "N0"), sum(p41$n_status == "N+"),
           sum(p41$t_stage %in% c("3", "4")), NA,
           "NA", sum(p41$recur_event == 1, na.rm = TRUE), med(p41$fup_time), "Recurrence"))

ft <- flextable(tab)
ft <- fontsize(ft, size = 8, part = "all")
ft <- font(ft, fontname = "Arial", part = "all")
ft <- bold(ft, part = "header")
ft <- border_remove(ft)
ft <- hline_top(ft, border = fp_border(width = 1.2), part = "header")
ft <- hline_bottom(ft, border = fp_border(width = 1.2), part = "header")
ft <- hline_bottom(ft, border = fp_border(width = 1.2), part = "body")
ft <- autofit(ft)
ft <- set_caption(ft, "Table 1. Characteristics of the analysed cohorts (stage I–III primary tumours, after quality control).")
doc <- read_docx()
doc <- body_add_flextable(doc, ft)
doc <- body_add_par(doc, "Percentages are of the analysed samples. dMMR, mismatch-repair deficient. CIT, Cartes d'Identité des Tumeurs six-subtype classification. Event types: RFS, recurrence-free survival; OS, overall survival. Median observed time is the median of the recorded follow-up or survival time field, not a Kaplan–Meier estimate.", style = "Normal")
print(doc, target = file.path(ROOT, "manuscript", "tables", "table1_cohorts.docx"))

# ---- Table 2 独立性 -----------------------------------------
ind <- fread(file.path(PATH$results, "independence.csv"))
t2 <- data.frame(
  Set = ind$set, Model = sub("^[0-9] ", "", ind$model),
  n = ind$n, `N0 / N+` = sprintf("%d / %d", ind$n0, ind$n_pos),
  OR = sprintf("%.2f (%.2f–%.2f)", ind$OR, ind$lower, ind$upper),
  P = ifelse(ind$P < 0.001, "<0.001", sprintf("%.3f", ind$P)),
  McFadden = sprintf("%.2f", ind$mcFadden), check.names = FALSE)
ft2 <- flextable(t2)
ft2 <- fontsize(ft2, size = 8, part = "all"); ft2 <- font(ft2, fontname = "Arial", part = "all")
ft2 <- bold(ft2, part = "header"); ft2 <- border_remove(ft2)
ft2 <- hline_top(ft2, border = fp_border(width = 1.2), part = "header")
ft2 <- hline_bottom(ft2, border = fp_border(width = 1.2), part = "header")
ft2 <- hline_bottom(ft2, border = fp_border(width = 1.2), part = "body")
ft2 <- autofit(ft2)
ft2 <- set_caption(ft2, "Table 2. Association between the programme score and node positivity with stepwise adjustment.")
doc2 <- read_docx(); doc2 <- body_add_flextable(doc2, ft2)
doc2 <- body_add_par(doc2, "OR, odds ratio per 1 SD of the score, with 95% confidence interval. n is the complete-case sample size for that model; N+ is the number of node-positive tumours (the modelled event), not the number of recurrence events. McFadden pseudo-R2 of the corresponding model. Discovery estimates are subject to selection because the score was derived in this set; validation estimates are independent of score derivation.", style = "Normal")
print(doc2, target = file.path(ROOT, "manuscript", "tables", "table2_independence.docx"))

# ---- 补充材料 -------------------------------------------------
dir.create(file.path(ROOT, "manuscript", "supplementary"), showWarnings = FALSE, recursive = TRUE)
sup <- file.path(ROOT, "manuscript", "supplementary")
file.copy(file.path(PATH$results, "program_genes.csv"), file.path(sup, "tableS1_program_genes.csv"), overwrite = TRUE)
file.copy(file.path(PATH$results, "robust_score_variants.csv"), file.path(sup, "tableS2_robustness.csv"), overwrite = TRUE)
file.copy(file.path(PATH$results, "within_cit.csv"), file.path(sup, "tableS3_within_cit.csv"), overwrite = TRUE)
file.copy(file.path(PATH$results, "external.csv"), file.path(sup, "tableS4_external.csv"), overwrite = TRUE)
file.copy(file.path(PATH$results, "robust_permutation_main.csv"), file.path(sup, "tableS5_permutation.csv"), overwrite = TRUE)
file.copy(file.path(PATH$results, "robust_random_main.csv"), file.path(sup, "tableS6_random_genesets.csv"), overwrite = TRUE)
file.copy(file.path(PATH$results, "extraction_batch.csv"), file.path(sup, "tableS7_extraction_batch.csv"), overwrite = TRUE)
file.copy(file.path(PATH$results, "extraction_sensitivity.csv"), file.path(sup, "tableS8_extraction_sensitivity.csv"), overwrite = TRUE)
file.copy(file.path(PATH$results, "external_missingness.csv"), file.path(sup, "tableS9_external_missingness.csv"), overwrite = TRUE)
cat("tables done\n")
