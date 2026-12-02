# ============================================================
# fig7_tme_pathways.R — Figure 7: Pre- vs post-adjustment
# Hallmark pathway attenuation, fine-grained cellular TME
# deconvolution and variance-block decomposition
# (Nature double-column 183 mm)
#
# Design Spec (per figure-standard & plan/upgrade_analysis_plan.md):
# - Conclusion: Stromal/mesenchymal Hallmark pathways (EMT,
#   myogenesis, angiogenesis, coagulation) collapse once CMS/TME
#   are adjusted whereas tumour-intrinsic OXPHOS/MYC/E2F repression
#   persists; the bulk score strongly tracks EPIC CAFs, endothelial
#   and macrophages while opposing tumour-cell fraction (r = -0.65
#   to -0.77) and adds negligible explained variance in TCGA.
# - Panels:
#   a: Full-width MSigDB Hallmark NES attenuation heatmap across GSE39582 & TCGA
#   b: EPIC & xCell cell-type correlation heatmap across GSE39582, TCGA & GSE41258
#   c: EPIC multi-compartment adjusted N+ forest plot across cohorts
#   d: Nested McFadden pseudo-R2 variance-block decomposition across 3 cohorts
# - Canvas: 183 x 212 mm (Nature doubleColumnMm), 300 dpi PNG + PDF/TIFF
# - Reference: refs/figure_refs/32887573_fig2.png
# ============================================================
source("scripts/00_setup.R")
source("scripts/mc_figure.R")
set.seed(SEED)
suppressPackageStartupMessages({
  library(ggplot2); library(patchwork); library(data.table)
})

W <- mc_spec()$doubleColumnMm  # 183 mm

# ---- Panel a: MSigDB Hallmark NES attenuation heatmap (GSE39582 & TCGA) ----
g39_gsea <- fread(file.path(PATH$results, "gsea_hallmark_attenuation.csv"))
tc_gsea  <- fread(file.path(PATH$results, "gsea_tcga_attenuation.csv"))[cohort == "TCGA COAD+READ"]
gsea_all <- rbind(g39_gsea, tc_gsea)

pw_map <- c(
  HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION = "EMT (mesenchymal)",
  HALLMARK_MYOGENESIS                        = "Myogenesis",
  HALLMARK_ANGIOGENESIS                      = "Angiogenesis",
  HALLMARK_COAGULATION                       = "Coagulation",
  HALLMARK_COMPLEMENT                        = "Complement",
  HALLMARK_INFLAMMATORY_RESPONSE             = "Inflammatory response",
  HALLMARK_INTERFERON_GAMMA_RESPONSE         = "IFN-gamma response",
  HALLMARK_OXIDATIVE_PHOSPHORYLATION         = "Oxidative phosphorylation",
  HALLMARK_MYC_TARGETS_V1                    = "MYC targets v1",
  HALLMARK_MYC_TARGETS_V2                    = "MYC targets v2",
  HALLMARK_E2F_TARGETS                       = "E2F targets",
  HALLMARK_G2M_CHECKPOINT                    = "G2M checkpoint"
)
gsea_sub <- gsea_all[pathway %in% names(pw_map)]
gsea_sub[, pw_lab := factor(pw_map[pathway], levels = rev(unname(pw_map)))]
gsea_sub[, mod_short := fcase(
  model == "1 Unadjusted", "Unadj.",
  model == "2 +T+MMR", "+T+MMR",
  model == "3 +T+MMR+CIT", "+CIT",
  model == "4 +T+MMR+CMS", "+CMS",
  model == "5 Full (+CIT+Stroma+Immune+Chemo)", "+Full TME",
  model == "6 +CMS+CRIS+EPIC TME", "+EPIC",
  model == "2 +T+MSI", "+T+MSI",
  model == "3 +T+MSI+CMS", "+CMS",
  model == "4 +T+MSI+CMS+Stroma+Immune", "+Stroma",
  model == "5 +T+MSI+CMS+EPIC TME", "+EPIC",
  default = model
)]
gsea_sub[, cohort := factor(cohort, levels = c("GSE39582 discovery", "TCGA COAD+READ"))]
gsea_sub[, mod_short := factor(mod_short, levels = c("Unadj.", "+T+MMR", "+T+MSI", "+CIT", "+CMS", "+Full TME", "+Stroma", "+EPIC"))]
gsea_sub[, sig_lbl := fifelse(padj < 0.001, "**", fifelse(padj < 0.05, "*", ""))]
gsea_sub[, cell_txt := ifelse(nzchar(sig_lbl), sprintf("%.1f%s", NES, sig_lbl), sprintf("%.1f", NES))]

pa <- ggplot(gsea_sub, aes(mod_short, pw_lab, fill = NES)) +
  geom_tile(colour = "white", linewidth = 0.35) +
  geom_text(data = gsea_sub[abs(NES) < 1.9], aes(label = cell_txt), colour = "#1F2430",
            size = mc_spec()$minFontPt / .pt) +
  geom_text(data = gsea_sub[abs(NES) >= 1.9], aes(label = cell_txt), colour = "white",
            size = mc_spec()$minFontPt / .pt) +
  facet_grid(cols = vars(cohort), scales = "free_x", space = "free_x") +
  scale_fill_gradient2(low = "#2B4C7E", mid = "#F8F9FB", high = "#B23A3A", midpoint = 0,
                       limits = c(-4.0, 4.0), oob = scales::squish, breaks = c(-4, -2, 0, 2, 4),
                       name = "GSEA NES",
                       guide = guide_colorbar(barheight = unit(2.5, "mm"), barwidth = unit(32, "mm"))) +
  scale_x_discrete(expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  labs(x = NULL, y = NULL,
       title = "Hallmark pathway attenuation across sequential adjustment tiers (* padj < 0.05, ** padj < 0.001)") +
  theme_mc(W) +
  theme(axis.line = element_blank(), axis.ticks = element_blank(),
        legend.position = "bottom",
        strip.background = element_blank())

# ---- Panel b: Fine-grained EPIC & xCell correlation heatmap ----
corr_dt <- fread(file.path(PATH$results, "score_tme_cell_corr.csv"))
cell_keep <- data.table(
  method = c("EPIC","EPIC","EPIC","EPIC","EPIC","EPIC","EPIC",
             "xCell","xCell","xCell","xCell","xCell"),
  cell_type = c("CAFs","Endothelial","Macrophages","CD4_Tcells","Bcells","CD8_Tcells","otherCells",
                "Fibroblasts","ly Endothelial cells","Macrophages M1","Monocytes","Epithelial cells"),
  nice_name = c("EPIC: CAFs","EPIC: Endothelial","EPIC: Macrophages","EPIC: CD4+ T cells",
                "EPIC: B cells","EPIC: CD8+ T cells","EPIC: Tumour / other",
                "xCell: Fibroblasts","xCell: Ly. endothelial","xCell: Macrophages M1",
                "xCell: Monocytes","xCell: Epithelial")
)
cor_sub <- merge(corr_dt, cell_keep, by = c("method", "cell_type"))
cor_sub[, nice_name := factor(nice_name, levels = rev(cell_keep$nice_name))]
cor_sub[, coh_short := fcase(
  cohort == "GSE39582 discovery", "GSE39582",
  cohort == "TCGA COAD+READ", "TCGA",
  cohort == "GSE41258", "GSE41258"
)]
cor_sub[, coh_short := factor(coh_short, levels = c("GSE39582", "TCGA", "GSE41258"))]
cor_sub[, r_txt := sprintf("%.2f", pearson_r)]

pb <- ggplot(cor_sub, aes(coh_short, nice_name, fill = pearson_r)) +
  geom_tile(colour = "white", linewidth = 0.35) +
  geom_text(data = cor_sub[abs(pearson_r) < 0.45], aes(label = r_txt), colour = "#1F2430",
            size = mc_spec()$minFontPt / .pt) +
  geom_text(data = cor_sub[abs(pearson_r) >= 0.45], aes(label = r_txt), colour = "white",
            size = mc_spec()$minFontPt / .pt) +
  scale_fill_gradient2(low = "#2B4C7E", mid = "#F8F9FB", high = "#B23A3A", midpoint = 0,
                       limits = c(-0.85, 0.85), breaks = c(-0.8, -0.4, 0, 0.4, 0.8),
                       name = "Pearson r",
                       guide = guide_colorbar(barheight = unit(2.5, "mm"), barwidth = unit(26, "mm"))) +
  scale_x_discrete(expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  labs(x = NULL, y = NULL, title = "Bulk score vs cellular TME fractions") +
  theme_mc(W) +
  theme(axis.line = element_blank(), axis.ticks = element_blank(),
        legend.position = "bottom")

# ---- Panel c: EPIC multi-compartment adjusted N+ forest plot ----
epim <- fread(file.path(PATH$results, "epic_adjusted_models.csv"))
epim[, nice_lab := fcase(
  cohort == "GSE39582 discovery" & model == "+EPIC stroma/myeloid", "GSE39582 dis. +EPIC",
  cohort == "GSE39582 discovery" & model == "+T+MMR+CMS+EPIC all", "GSE39582 dis. +CMS+EPIC",
  cohort == "GSE39582 discovery" & model == "+T+MMR+CMS+CRIS+EPIC all", "GSE39582 dis. +CMS+CRIS+EPIC",
  cohort == "GSE39582 validation" & model == "+T+MMR+CMS+EPIC stroma/myeloid", "GSE39582 val. +CMS+EPIC",
  cohort == "TCGA COAD+READ" & model == "+EPIC stroma/myeloid", "TCGA +EPIC",
  cohort == "TCGA COAD+READ" & model == "+Clin+MSI+CMS+EPIC all", "TCGA +Clin+CMS+EPIC",
  cohort == "TCGA COAD+READ" & model == "+Clin+MSI+CMS+CRIS+EPIC all", "TCGA +Clin+CMS+CRIS+EPIC",
  cohort == "GSE41258" & model == "+T+MSI+CMS+EPIC stroma/myeloid", "GSE41258 +CMS+EPIC",
  default = paste(cohort, model)
)]
epim[, nice_lab := factor(nice_lab, levels = rev(nice_lab))]
epim[, role := ifelse(cohort == "GSE39582 discovery", "Discovery", "External / val.")]
epim[, p_txt := ifelse(P < 0.001, "P < 0.001", sprintf("P = %.3f", P))]

pc <- ggplot(epim, aes(OR, nice_lab, colour = role)) +
  geom_vline(xintercept = 1, linetype = "dashed", linewidth = 0.3, colour = "#5A6270") +
  geom_pointrange(aes(xmin = lower, xmax = upper), size = 0.28, linewidth = 0.45) +
  geom_text(aes(x = upper * 1.08, label = p_txt), hjust = 0,
            size = mc_spec()$minFontPt / .pt, colour = "#1F2430", show.legend = FALSE) +
  scale_colour_manual(values = c(Discovery = "#C4615A", `External / val.` = "#384D7A"), name = NULL) +
  scale_x_log10(breaks = c(0.3, 1, 3, 10), expand = expansion(mult = c(0.06, 0.38))) +
  labs(x = "Adjusted OR per SD (95% CI, log scale)", y = NULL,
       title = "N+ association after EPIC TME adjustment") +
  theme_mc(W) + theme(legend.position = "bottom")

# ---- Panel d: Nested McFadden pseudo-R2 variance-block decomposition ----
vb <- fread(file.path(PATH$results, "variance_blocks.csv"))
vb[, block_short := fcase(
  grepl("^1 ", model), "Clinical",
  grepl("^2 ", model), "CMS/CRIS",
  grepl("^3 ", model), "EPIC TME",
  grepl("^4 ", model), "Score alone",
  grepl("^5 ", model), "Baseline",
  grepl("^6 ", model), "Full (+Score)",
  default = model
)]
vb[, block_short := factor(block_short, levels = c("Clinical", "CMS/CRIS", "EPIC TME", "Score alone", "Baseline", "Full (+Score)"))]
vb[, cohort := factor(cohort, levels = c("GSE39582 discovery", "TCGA COAD+READ", "GSE39582 validation"))]
vb[, highlight := ifelse(block_short %in% c("Score alone", "Full (+Score)"), "Includes score", "Covariate block")]

pd <- ggplot(vb, aes(block_short, mcFadden, fill = highlight)) +
  geom_col(width = 0.62) +
  geom_text(aes(label = sprintf("%.3f", mcFadden)), vjust = -0.35,
            size = mc_spec()$minFontPt / .pt, colour = "#1F2430") +
  facet_wrap(vars(cohort), nrow = 1) +
  scale_fill_manual(values = c(`Covariate block` = "#384D7A", `Includes score` = "#C4615A"), name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.20))) +
  labs(x = NULL, y = expression("McFadden pseudo-"*R^2),
       title = "Variance-block decomposition across discovery and external cohorts") +
  theme_mc(W) +
  theme(axis.text.x = element_text(angle = 28, hjust = 1),
        legend.position = "bottom")

f7 <- mc_compose(pa, pb, pc, pd, design = "AA\nBC\nDD",
                 widths = c(0.95, 1.15), heights = c(1.15, 1.15, 0.90),
                 width_mm = W, height_mm = 212)
mc_save(f7, file.path(PATH$figures, "fig7_tme_pathways.png"),
        width_mm = W, height_mm = 212,
        ref = "refs/figure_refs/32887573_fig2.png",
        formats = c("pdf", "tiff"))
cat("fig7_tme_pathways done\n")
