# ============================================================
# figS1_qc.R — Supplementary Figure S1: Sample-level quality
# control across all five stage I–III CRC bulk cohorts
# (Nature double-column 183 mm)
#
# Design Spec (per figure-standard & plan/upgrade_analysis_plan.md):
# - Conclusion: Uniform sample-level QC (|PC1 z| > 3 or median
#   inter-sample correlation < 0.85) flagged 16/1,476 tumours
#   across five cohorts, yielding 1,460 analysed primary tumours.
# - Panels:
#   a: Median inter-sample Pearson correlation across all 5 cohorts
#   b: Distribution of first principal component z-scores (|z| > 3 flagged)
# - Canvas: 183 x 92 mm (Nature doubleColumnMm), 300 dpi PNG + PDF/TIFF
# - Reference: refs/figure_refs/23700391_fig1.png
# ============================================================
source("scripts/00_setup.R")
source("scripts/mc_figure.R")
set.seed(SEED)
suppressPackageStartupMessages({
  library(ggplot2); library(patchwork); library(data.table)
})

W <- mc_spec()$doubleColumnMm  # 183 mm
qc <- fread(file.path(PATH$results, "qc.csv"))
qc[, cohort_lab := factor(cohort,
  levels = c("gse39582", "tcga", "gse41258", "gse14333", "gse17536"),
  labels = c("GSE39582", "TCGA", "GSE41258", "GSE14333", "GSE17536"))]
qc[, status := factor(ifelse(outlier, "Flagged", "Retained"), levels = c("Retained", "Flagged"))]
n_tot <- nrow(qc)
n_flag <- sum(qc$outlier, na.rm = TRUE)
n_ext <- sum(abs(qc$PC1_z) > 5.5, na.rm = TRUE)

COL_QC <- c(Retained = "#384D7A", Flagged = "#C4615A")

# Panel a: Median inter-sample correlation across all 5 cohorts
pa <- ggplot(qc, aes(cohort_lab, median_cor, colour = status)) +
  geom_hline(yintercept = 0.85, linetype = "dashed", linewidth = 0.3, colour = "#5A6270") +
  geom_boxplot(aes(group = cohort_lab), outlier.shape = NA, width = 0.52,
               colour = "#1F2430", fill = "#EEF1F7", linewidth = 0.3) +
  geom_jitter(position = position_jitter(width = 0.14, height = 0, seed = SEED),
              size = 0.55, alpha = 0.55) +
  scale_colour_manual(values = COL_QC, name = NULL) +
  labs(x = NULL, y = "Median inter-sample Pearson r",
       title = "Inter-sample correlation across 5 cohorts",
       subtitle = sprintf("%d/%d tumours flagged (r < 0.85 or |PC1 z| > 3)", n_flag, n_tot)) +
  theme_mc(W) +
  theme(legend.position = "bottom",
        axis.text.x = element_text(angle = 20, hjust = 1))

# Panel b: First principal component z-score distribution (windowed cleanly via coord_cartesian)
pb <- ggplot(qc, aes(PC1_z, fill = status)) +
  geom_histogram(bins = 45, colour = "white", linewidth = 0.12, boundary = 0) +
  geom_vline(xintercept = c(-3, 3), linetype = "dashed", linewidth = 0.3, colour = "#5A6270") +
  scale_fill_manual(values = COL_QC, name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.10))) +
  coord_cartesian(xlim = c(-5.5, 5.5)) +
  labs(x = "First principal component z-score", y = "Tumours (n)",
       title = "PC1 outlier screening across 5 cohorts",
       subtitle = sprintf("Display window [-5.5, 5.5] (%d extreme flagged %s beyond window)",
                          n_ext, ifelse(n_ext == 1, "outlier", "outliers"))) +
  theme_mc(W) +
  theme(legend.position = "bottom")

fs1 <- mc_compose(pa, pb, design = "AB", widths = c(1.12, 0.98),
                  width_mm = W, height_mm = 94)
mc_save(fs1, file.path(PATH$figures, "figS1_qc.png"),
        width_mm = W, height_mm = 94,
        ref = "refs/figure_refs/23700391_fig1.png",
        formats = c("pdf", "tiff"))
cat("figS1_qc done\n")
