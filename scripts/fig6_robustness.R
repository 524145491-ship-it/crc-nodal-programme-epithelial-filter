# ============================================================
# fig6_robustness.R — Figure 6: Nodal burden gradient, score
# variants, clinical/molecular subgroups and random-set null
# (Nature double-column 183 mm)
#
# Design Spec (per figure-standard & plan/upgrade_analysis_plan.md):
# - Conclusion: The discovery association exhibits an N0->N1->N2
#   burden gradient, persists across all 7 score definitions and
#   across anatomical/driver subgroups (proximal/distal, KRAS/BRAF/TP53),
#   and far exceeds 1,000 matched random gene sets (P < 0.001).
# - Panels:
#   a: Nodal burden gradient (N0, N1, N2) in GSE39582 & TCGA with JT trend P
#   b: All 7 score & adjustment variants from robust_score_variants.csv
#   c: Clinical & driver-mutation subgroup consistency (proximal/distal, KRAS/BRAF/TP53, TCGA colon/rectum)
#   d: 1,000 matched random gene-set null distribution (padded annotation + ssGSEA/z-mean r)
# - Canvas: 183 x 178 mm (Nature doubleColumnMm), 300 dpi PNG + PDF/TIFF
# - Reference: refs/figure_refs/34972191_fig1.png
# ============================================================
source("scripts/00_setup.R")
source("scripts/mc_figure.R")
set.seed(SEED)
suppressPackageStartupMessages({
  library(ggplot2); library(patchwork); library(data.table)
})

W <- mc_spec()$doubleColumnMm  # 183 mm
co <- readRDS(file.path(PATH$processed, "scored_upgraded.rds"))
g39 <- co$gse39582$pheno[!is.na(co$gse39582$pheno$qc_outlier) & !co$gse39582$pheno$qc_outlier, ]
dis <- g39[g39$dataset == "discovery", ]
dis$score <- as.numeric(scale(dis$score_ssgsea))
tc <- co$tcga$pheno[!is.na(co$tcga$pheno$qc_outlier) & !co$tcga$pheno$qc_outlier, ]
tc$score <- as.numeric(scale(tc$score_ssgsea))

# Panel a: N0 -> N1 -> N2 burden gradient with JT trend P
jtd <- fread(file.path(PATH$results, "robust_n_gradient.csv"))
p_g39_jt <- jtd[cohort == "GSE39582-discovery"]$P[1]
p_tc_jt  <- jtd[cohort == "TCGA"]$P[1]
lab_g39 <- sprintf("GSE39582 (JT %s)", ifelse(p_g39_jt < 0.001, "P < 0.001", sprintf("P = %.3f", p_g39_jt)))
lab_tc  <- sprintf("TCGA (JT %s)", ifelse(p_tc_jt < 0.001, "P < 0.001", sprintf("P = %.3f", p_tc_jt)))

nd1 <- data.frame(cohort = lab_g39, score = dis$score,
                  ncat = ifelse(dis$n_status == "N0", "N0", as.character(dis$n_stage)))
nd2 <- data.frame(cohort = lab_tc, score = tc$score,
                  ncat = ifelse(tc$n_status == "N0", "N0", sub("[a-c]$", "", tc$n_raw)))
nd <- rbind(nd1, nd2)
nd <- nd[nd$ncat %in% c("N0", "N1", "N2"), ]
nd$ncat <- factor(nd$ncat, levels = c("N0", "N1", "N2"))
nd$cohort <- factor(nd$cohort, levels = c(lab_g39, lab_tc))

pa <- ggplot(nd, aes(ncat, score, fill = ncat)) +
  geom_boxplot(width = 0.55, outlier.shape = NA, linewidth = 0.32) +
  facet_wrap(vars(cohort)) +
  scale_fill_manual(values = c(N0 = "#384D7A", N1 = "#E7D894", N2 = "#C4615A"), guide = "none") +
  coord_cartesian(ylim = c(-2.8, 3.1)) +
  labs(x = "Pathological N category", y = "Programme score (SD)",
       title = "Nodal burden gradient (N0 to N2)") +
  theme_mc(W)

# Panel b: ALL 7 score & adjustment variants (fixing old 5-vs-7 mismatch)
rv <- fread(file.path(PATH$results, "robust_score_variants.csv"))
rv[, short_lab := fcase(
  label == "main (ssGSEA, full adj.)", "Main (ssGSEA, full adj.)",
  label == "z-mean score", "Weighted z-mean score",
  label == "adjust stromal only", "Adjust stromal only",
  label == "adjust immune only", "Adjust immune only",
  label == "no stromal/immune adj.", "No stromal/immune adj.",
  label == "exclude C4/C6", "Exclude C4/C6 subtypes",
  label == "score residualised on stromal/immune", "Score residualized on TME",
  default = label
)]
rv[, short_lab := factor(short_lab, levels = rev(short_lab))]
rv[, grp := ifelse(grepl("no stromal|immune only|residualised", label), "Without stromal collinearity", "Includes stromal term")]

pb <- ggplot(rv, aes(as.numeric(OR), short_lab, colour = grp)) +
  geom_vline(xintercept = 1, linetype = "dashed", linewidth = 0.3, colour = "#5A6270") +
  geom_pointrange(aes(xmin = as.numeric(lower), xmax = as.numeric(upper)), size = 0.3, linewidth = 0.48) +
  scale_colour_manual(values = c(`Without stromal collinearity` = "#384D7A", `Includes stromal term` = "#C4615A"), name = NULL) +
  scale_x_log10(breaks = c(1, 2, 5, 10, 20)) +
  labs(x = "Odds ratio per SD (95% CI, log scale)", y = NULL,
       title = "All 7 score & adjustment variants (discovery)") +
  theme_mc(W) + theme(legend.position = "bottom")

# Panel c: Clinical & molecular subgroup consistency (location, KRAS, BRAF, TP53, TCGA site)
subg <- fread(file.path(PATH$results, "gse39582_subgroups_os.csv"))
subg[, clean_lab := fcase(
  subgroup_var == "location" & subgroup_val == "proximal", sprintf("Proximal colon (n = %d)", n),
  subgroup_var == "location" & subgroup_val == "distal", sprintf("Distal colon (n = %d)", n),
  subgroup_var == "kras" & subgroup_val == "WT", sprintf("KRAS wild-type (n = %d)", n),
  subgroup_var == "kras" & subgroup_val == "M", sprintf("KRAS mutant (n = %d)", n),
  subgroup_var == "braf" & subgroup_val == "WT", sprintf("BRAF wild-type (n = %d)", n),
  subgroup_var == "braf" & subgroup_val == "M", sprintf("BRAF mutant (n = %d)", n),
  subgroup_var == "tp53" & subgroup_val == "WT", sprintf("TP53 wild-type (n = %d)", n),
  subgroup_var == "tp53" & subgroup_val == "M", sprintf("TP53 mutant (n = %d)", n),
  subgroup_var == "anat_group" & subgroup_val == "Colon", sprintf("TCGA Colon (n = %d)", n),
  subgroup_var == "anat_group" & subgroup_val == "Rectum", sprintf("TCGA Rectum (n = %d)", n),
  default = model
)]
subg[, clean_lab := factor(clean_lab, levels = rev(clean_lab))]
subg[, coh_grp := ifelse(grepl("TCGA", cohort), "TCGA (+Clin+Stroma)", "GSE39582 (+T+MMR)")]

pc <- ggplot(subg, aes(OR, clean_lab, colour = coh_grp)) +
  geom_vline(xintercept = 1, linetype = "dashed", linewidth = 0.3, colour = "#5A6270") +
  geom_pointrange(aes(xmin = lower, xmax = upper), size = 0.28, linewidth = 0.45) +
  scale_colour_manual(values = c(`GSE39582 (+T+MMR)` = "#384D7A", `TCGA (+Clin+Stroma)` = "#65B9B7"), name = NULL) +
  scale_x_log10(breaks = c(0.5, 1, 2, 5, 10)) +
  labs(x = "Adjusted OR per SD (95% CI, log scale)", y = NULL,
       title = "Anatomical and driver-mutation subgroups") +
  theme_mc(W) + theme(legend.position = "bottom")

# Panel d: Random gene-set null (matched draws from robust_random_main.csv) + ssGSEA vs z-mean concordance note
rnd <- fread(file.path(PATH$results, "robust_random_main_distribution.csv"))
rnds <- fread(file.path(PATH$results, "robust_random_main.csv"))
accr <- fread(file.path(PATH$results, "score_algorithm_corr.csv"))
rr <- accr[cohort == "gse39582"]$pearson_r[1]
p_rnd_txt <- ifelse(rnds$P_empirical < 0.001, "P < 0.001", sprintf("P = %.3f", rnds$P_empirical))

pd <- ggplot(rnd, aes(OR)) +
  geom_histogram(bins = 38, fill = "#B9C4DA", colour = "white", linewidth = 0.15) +
  geom_vline(xintercept = rnds$obs_OR, colour = "#C4615A", linewidth = 0.65) +
  scale_x_log10(breaks = c(0.5, 1, 2, 5, 10)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(x = sprintf("OR with %d matched random gene sets (log scale)", rnds$n_perm), y = "Draws (n)",
       title = "Random gene-set null distribution",
       subtitle = sprintf("Observed OR = %.1f (%s); ssGSEA vs z-mean r = %.2f",
                          rnds$obs_OR, p_rnd_txt, rr)) +
  theme_mc(W)

f6 <- mc_compose(pa, pb, pc, pd, design = "AB\nCD",
                 widths = c(1.02, 1.08), heights = c(1.0, 1.15),
                 width_mm = W, height_mm = 178)
mc_save(f6, file.path(PATH$figures, "fig6_robustness.png"),
        width_mm = W, height_mm = 178,
        ref = "refs/figure_refs/34972191_fig1.png",
        formats = c("pdf", "tiff"))
cat("fig6_robustness done\n")
