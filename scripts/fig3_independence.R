# ============================================================
# fig3_independence.R — Figure 3: Stepwise clinical, CIT, CMS,
# CRIS and microenvironment adjustment in GSE39582 discovery
# (Nature double-column 183 mm)
#
# Design Spec (per figure-standard & plan/upgrade_analysis_plan.md):
# - Conclusion: Within GSE39582 discovery, the bulk score retains
#   association across T, MMR, CIT, CMS and CRIS tiers and within
#   each CIT subtype, while adding collinear ESTIMATE stromal/immune
#   scores induces upward odds-ratio inflation (suppression).
# - Panels:
#   a: Stepwise N+ forest plot (clinical, CIT, CMS, CRIS, +stroma/immune)
#   b: McFadden pseudo-R2 across adjustment tiers
#   c: Within-CIT subtype adjusted ORs (clean P < 0.001 formatting)
#   d: 1,000-permutation null distribution (text padded away from red line)
# - Canvas: 183 x 175 mm (Nature doubleColumnMm), 300 dpi PNG + PDF/TIFF
# - Reference: refs/figure_refs/34972191_fig1.png
# ============================================================
source("scripts/00_setup.R")
source("scripts/mc_figure.R")
set.seed(SEED)
suppressPackageStartupMessages({
  library(ggplot2); library(patchwork); library(data.table)
})

W <- mc_spec()$doubleColumnMm  # 183 mm
ind0 <- fread(file.path(PATH$results, "independence.csv"))
indu <- fread(file.path(PATH$results, "independence_cms_cris.csv"))

step_dt <- rbindlist(list(
  ind0[set == "discovery" & model == "1 unadjusted", .(label = "Unadjusted", tier = "Clinical/subtype", OR, lower, upper, mcFadden)],
  ind0[set == "discovery" & model == "2 +T", .(label = "+ T stage", tier = "Clinical/subtype", OR, lower, upper, mcFadden)],
  ind0[set == "discovery" & model == "3 +T+MMR", .(label = "+ T + MMR", tier = "Clinical/subtype", OR, lower, upper, mcFadden)],
  ind0[set == "discovery" & model == "4 +T+MMR+CIT", .(label = "+ T + MMR + CIT", tier = "Clinical/subtype", OR, lower, upper, mcFadden)],
  indu[cohort == "GSE39582 discovery" & model == "+T+MMR+CMS", .(label = "+ T + MMR + CMS", tier = "Clinical/subtype", OR, lower, upper, mcFadden)],
  indu[cohort == "GSE39582 discovery" & model == "+T+MMR+CMS+CRIS", .(label = "+ T + MMR + CMS + CRIS", tier = "Clinical/subtype", OR, lower, upper, mcFadden)],
  ind0[set == "discovery" & model == "5 +T+MMR+CIT+stromal+immune", .(label = "+ CIT + stroma/immune", tier = "+ Collinear TME", OR, lower, upper, mcFadden)],
  ind0[set == "discovery" & model == "6 +chemotherapy (full)", .(label = "+ Full (+chemo)", tier = "+ Collinear TME", OR, lower, upper, mcFadden)]
))
step_dt[, label := factor(label, levels = rev(label))]
step_dt[, tier := factor(tier, levels = c("Clinical/subtype", "+ Collinear TME"))]

# Panel a: Stepwise adjustment forest plot
pa <- ggplot(step_dt, aes(OR, label, colour = tier)) +
  geom_vline(xintercept = 1, linetype = "dashed", linewidth = 0.3, colour = "#5A6270") +
  geom_pointrange(aes(xmin = lower, xmax = upper), size = 0.32, linewidth = 0.48) +
  scale_colour_manual(values = c(`Clinical/subtype` = "#384D7A", `+ Collinear TME` = "#C4615A"), name = NULL) +
  scale_x_log10(breaks = c(1, 2, 5, 10, 20)) +
  labs(x = "Odds ratio per SD (95% CI, log scale)", y = NULL,
       title = "Stepwise N+ association (discovery)") +
  theme_mc(W) +
  theme(legend.position = "bottom")

# Panel b: McFadden pseudo-R2
pb <- ggplot(step_dt, aes(label, mcFadden, fill = tier)) +
  geom_col(width = 0.62) +
  geom_text(aes(label = sprintf("%.3f", mcFadden)), hjust = -0.15,
            size = mc_spec()$minFontPt / .pt, colour = "#1F2430") +
  coord_flip() +
  scale_fill_manual(values = c(`Clinical/subtype` = "#384D7A", `+ Collinear TME` = "#C4615A"), guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.24))) +
  labs(x = NULL, y = expression("McFadden pseudo-"*R^2), title = "Model explained variation") +
  theme_mc(W)

# Panel c: Within-CIT subtype adjusted ORs (clean P < 0.001 syntax)
wc <- fread(file.path(PATH$results, "within_cit.csv"))
wc6 <- wc[CIT == "C6"]
wc_fit <- wc[!is.na(OR_adj)]
wc_fit[, p_txt := ifelse(P_adj_BH < 0.001, "P < 0.001", sprintf("P = %.3f", P_adj_BH))]
wc_fit[, lab := sprintf("%s (n = %d; %s)", CIT, n, p_txt)]
wc_fit[, lab := factor(lab, levels = rev(lab))]

pc <- ggplot(wc_fit, aes(OR_adj, lab)) +
  geom_vline(xintercept = 1, linetype = "dashed", linewidth = 0.3, colour = "#5A6270") +
  geom_pointrange(aes(xmin = lower, xmax = upper), colour = "#384D7A", size = 0.32, linewidth = 0.48) +
  scale_x_log10(breaks = c(1, 3, 10, 30, 100)) +
  annotate("text", x = 0.42, y = 0.48, hjust = 0, vjust = 0,
           label = sprintf("C6 excluded from stratified fit (n = %d, N0 = %d)", wc6$n, wc6$n0),
           size = mc_spec()$minFontPt / .pt, colour = "#5A6270") +
  coord_cartesian(ylim = c(0.35, 5.45)) +
  labs(x = "Adjusted OR per SD (95% CI, log scale)", y = NULL,
       title = "Association within CIT subtypes (BH-adjusted P)") +
  theme_mc(W)

# Panel d: Label-permutation null distribution (text clearly padded from vertical line)
perm <- fread(file.path(PATH$results, "robust_perm_distribution_main.csv"))
permobs <- fread(file.path(PATH$results, "robust_permutation_main.csv"))
p_emp_txt <- ifelse(permobs$P_empirical < 0.001, "P < 0.001", sprintf("P = %.3f", permobs$P_empirical))

pd <- ggplot(perm, aes(OR)) +
  geom_histogram(bins = 40, fill = "#B9C4DA", colour = "white", linewidth = 0.15) +
  geom_vline(xintercept = permobs$obs_OR, colour = "#C4615A", linewidth = 0.65) +
  annotate("text", x = permobs$obs_OR * 0.80, y = Inf,
           label = sprintf("Observed OR = %.1f\nEmpirical %s", permobs$obs_OR, p_emp_txt),
           hjust = 1, vjust = 1.25, size = mc_spec()$minFontPt / .pt, colour = "#1F2430") +
  scale_x_log10(breaks = c(0.5, 1, 2, 5, 10)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(x = "OR under permuted N labels (log scale)", y = "Permutations (n)",
       title = sprintf("Label-permutation null (%d draws)", nrow(perm))) +
  theme_mc(W)

f3 <- mc_compose(pa, pb, pc, pd, design = "AB\nCD",
                 widths = c(1.12, 0.98), heights = c(1.15, 0.95),
                 width_mm = W, height_mm = 175)
mc_save(f3, file.path(PATH$figures, "fig3_independence.png"),
        width_mm = W, height_mm = 175,
        ref = "refs/figure_refs/34972191_fig1.png",
        formats = c("pdf", "tiff"))
cat("fig3_independence done\n")
