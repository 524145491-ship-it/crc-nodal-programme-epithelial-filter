# ============================================================
# fig5_external.R — Figure 5: External validation across TCGA
# COAD+READ and GSE41258 under unified CMS/CRIS/MSI adjustment
# (Nature double-column 183 mm)
#
# Design Spec (per figure-standard & plan/upgrade_analysis_plan.md):
# - Conclusion: Bulk nodal score association in TCGA (n = 501)
#   attenuates to null once unified CMS and official MSI are
#   controlled (OR = 1.20, P = 0.201) and is null within every
#   TCGA CMS stratum; collinear ESTIMATE stroma induces upward
#   suppression inflation (OR = 1.99).
# - Panels:
#   a: TCGA COAD+READ bulk score by N status (violin + boxplot)
#   b: GSE41258 bulk score by N status (violin + boxplot)
#   c: TCGA stepwise CMS/CRIS/EPIC vs collinear ESTIMATE and within-CMS forest
#   d: Cross-cohort directional consistency (N+ - N0 median difference across 6 cohorts)
# - Canvas: 183 x 180 mm (Nature doubleColumnMm), 300 dpi PNG + PDF/TIFF
# - Reference: refs/figure_refs/32887573_fig2.png
# ============================================================
source("scripts/00_setup.R")
source("scripts/mc_figure.R")
set.seed(SEED)
suppressPackageStartupMessages({
  library(ggplot2); library(patchwork); library(data.table)
})

W <- mc_spec()$doubleColumnMm  # 183 mm
co <- readRDS(file.path(PATH$processed, "scored_upgraded.rds"))
indu <- fread(file.path(PATH$results, "independence_cms_cris.csv"))
epim <- fread(file.path(PATH$results, "epic_adjusted_models.csv"))
wcms <- fread(file.path(PATH$results, "within_cms_cohorts.csv"))
dirn <- fread(file.path(PATH$results, "direction_consistency.csv"))
COL_N <- mc_colors(c("N0", "N+"))

tc <- co$tcga$pheno[!is.na(co$tcga$pheno$qc_outlier) & !co$tcga$pheno$qc_outlier, ]
tc$N <- factor(tc$n_status, levels = c("N0", "N+"))
tc$score <- as.numeric(scale(tc$score_ssgsea))

p41 <- co$gse41258$pheno[!is.na(co$gse41258$pheno$qc_outlier) & !co$gse41258$pheno$qc_outlier, ]
p41$N <- factor(p41$n_status, levels = c("N0", "N+"))
p41$score <- as.numeric(scale(p41$score_ssgsea))

# Panel a: TCGA violin + boxplot
tc_cms <- indu[cohort == "TCGA COAD+READ" & model == "+Clinical+MSI+CMS"][1]
w_tc <- wilcox.test(score ~ N, data = tc)$p.value
pa <- ggplot(tc, aes(N, score, fill = N)) +
  geom_violin(width = 0.68, alpha = 0.55, colour = NA) +
  geom_boxplot(width = 0.16, outlier.shape = NA, fill = "white", linewidth = 0.3) +
  annotate("text", x = 1.5, y = 3.25,
           label = sprintf("Unadj. Wilcoxon P = %.3f\n+Clin+MSI+CMS OR = %.2f (P = %.3f)",
                           w_tc, tc_cms$OR, tc_cms$P),
           size = mc_spec()$minFontPt / .pt, colour = "#1F2430", lineheight = 0.95) +
  scale_fill_manual(values = COL_N, guide = "none") +
  coord_cartesian(ylim = c(-3.1, 3.7)) +
  labs(x = NULL, y = "Programme score (SD)",
       title = sprintf("TCGA COAD+READ (n = %d)", nrow(tc))) +
  theme_mc(W)

# Panel b: GSE41258 violin + boxplot
g41_cc <- indu[cohort == "GSE41258" & model == "+T+MSI+CMS+CRIS"][1]
w_41 <- wilcox.test(score ~ N, data = p41)$p.value
pb <- ggplot(p41, aes(N, score, fill = N)) +
  geom_violin(width = 0.68, alpha = 0.55, colour = NA) +
  geom_boxplot(width = 0.16, outlier.shape = NA, fill = "white", linewidth = 0.3) +
  annotate("text", x = 1.5, y = 3.25,
           label = sprintf("Unadj. Wilcoxon P = %.3f\n+T+MSI+CMS+CRIS OR = %.2f (P = %.3f)",
                           w_41, g41_cc$OR, g41_cc$P),
           size = mc_spec()$minFontPt / .pt, colour = "#1F2430", lineheight = 0.95) +
  scale_fill_manual(values = COL_N, guide = "none") +
  coord_cartesian(ylim = c(-3.1, 3.7)) +
  labs(x = NULL, y = "Programme score (SD)",
       title = sprintf("GSE41258 (n = %d)", nrow(p41))) +
  theme_mc(W)

# Panel c: TCGA stepwise CMS/CRIS/EPIC vs collinear ESTIMATE and within-CMS strata
tc_forest <- rbindlist(list(
  indu[cohort == "TCGA COAD+READ" & model == "Unadjusted",
       .(label = "TCGA Unadjusted", grp = "Stepwise", OR, lower, upper, P)],
  indu[cohort == "TCGA COAD+READ" & model == "+Clinical",
       .(label = "TCGA + Clinical", grp = "Stepwise", OR, lower, upper, P)],
  indu[cohort == "TCGA COAD+READ" & model == "+Clinical+MSI+CMS",
       .(label = "TCGA + Clin + MSI + CMS", grp = "Stepwise", OR, lower, upper, P)],
  indu[cohort == "TCGA COAD+READ" & model == "+Clinical+MSI+CMS+CRIS",
       .(label = "TCGA + Clin + MSI + CMS + CRIS", grp = "Stepwise", OR, lower, upper, P)],
  epim[cohort == "TCGA COAD+READ" & model == "+Clin+MSI+CMS+CRIS+EPIC all",
       .(label = "TCGA + CMS + CRIS + EPIC all", grp = "Stepwise", OR, lower, upper, P)],
  indu[cohort == "TCGA COAD+READ" & model == "+Clinical+MSI+CMS+stromal+immune",
       .(label = "TCGA + CMS + ESTIMATE stroma*", grp = "Collinear TME", OR, lower, upper, P)],
  wcms[cohort == "TCGA COAD+READ",
       .(label = sprintf("Within TCGA %s (n = %d)", model, n), grp = "Within CMS", OR, lower, upper, P = P_BH)]
))
tc_forest[, label := factor(label, levels = rev(label))]
tc_forest[, grp := factor(grp, levels = c("Stepwise", "Collinear TME", "Within CMS"))]
tc_forest[, p_lbl := ifelse(P < 0.001, "P < 0.001", sprintf("P = %.3f", P))]

pc <- ggplot(tc_forest, aes(OR, label, colour = grp)) +
  geom_vline(xintercept = 1, linetype = "dashed", linewidth = 0.3, colour = "#5A6270") +
  geom_pointrange(aes(xmin = lower, xmax = upper), size = 0.28, linewidth = 0.45) +
  geom_text(aes(x = upper * 1.07, label = p_lbl), hjust = 0,
            size = mc_spec()$minFontPt / .pt, colour = "#1F2430", show.legend = FALSE) +
  scale_colour_manual(values = c(Stepwise = "#384D7A", `Collinear TME` = "#C4615A", `Within CMS` = "#65B9B7"),
                      name = NULL) +
  scale_x_log10(breaks = c(0.5, 1, 2, 4), expand = expansion(mult = c(0.06, 0.32))) +
  labs(x = "Odds ratio per SD (95% CI, log scale)", y = NULL,
       title = "TCGA N+ attenuation under CMS and within strata") +
  theme_mc(W) + theme(legend.position = "bottom")

# Panel d: Cross-cohort median score difference (N+ - N0)
dirn[, cohort_clean := gsub("-", " ", cohort)]
dirn[, cohort_clean := factor(cohort_clean, levels = rev(cohort_clean))]
dirn[, role := ifelse(grepl("discovery", cohort_clean, ignore.case = TRUE), "Discovery", "External / val.")]

pd <- ggplot(dirn, aes(cohort_clean, median_diff, fill = role)) +
  geom_col(width = 0.6) +
  geom_hline(yintercept = 0, linewidth = 0.3, colour = "#1F2430") +
  geom_text(aes(label = sprintf("+%.2f", median_diff)),
            hjust = -0.15, size = mc_spec()$minFontPt / .pt, colour = "#1F2430") +
  coord_flip() +
  scale_fill_manual(values = c(Discovery = "#C4615A", `External / val.` = "#384D7A"), name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.28))) +
  labs(x = NULL, y = "Median score shift (N+ minus N0, SD)",
       title = "Directional consistency across 6 cohorts") +
  theme_mc(W) + theme(legend.position = "bottom")

f5 <- mc_compose(pa, pb, pc, pd, design = "AB\nCD",
                 widths = c(1.22, 0.88), heights = c(0.92, 1.28),
                 width_mm = W, height_mm = 180)
mc_save(f5, file.path(PATH$figures, "fig5_external.png"),
        width_mm = W, height_mm = 180,
        ref = "refs/figure_refs/32887573_fig2.png",
        formats = c("pdf", "tiff"))
cat("fig5_external done\n")
