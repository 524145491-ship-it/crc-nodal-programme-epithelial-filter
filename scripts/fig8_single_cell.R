# ============================================================
# fig8_single_cell.R — Figure 8: Dual-atlas single-cell cellular
# origin dissection and epithelial-vs-stromal double dissociation
# (Nature double-column 183 mm)
#
# Design Spec (per figure-standard & plan/upgrade_analysis_plan.md):
# - Conclusion: Across two independent primary CRC scRNA-seq
#   atlases (100,334 cells, 19 patients), N+ up-regulated bulk
#   genes originate overwhelmingly from stromal/vascular (34-42%,
#   OR = 5.4-5.6) and myeloid cells (11-19%, OR = 3.9) rather than
#   malignant epithelium (0-3.8%). In silico single-cell epithelial
#   filtering halves stromal collinearity across all 6 bulk cohorts
#   and rescues CMS-, CRIS-, and EPIC-independent N+ replication
#   in TCGA (OR = 1.60 to 1.84, P < 0.001), specifically within
#   epithelial CMS2 (OR = 2.04, BH P = 0.016) and metabolic CMS3
#   (OR = 2.88, BH P = 0.016) while remaining null for collinearity-
#   free TCGA PFS (malignant HR = 0.96, P = 0.701; stromal HR = 1.01,
#   P = 0.947).
# - Panels:
#   a: CRC_GSE166555 UMAP (66,050 cells, 12 patients) with Nature L-axes
#   b: Dual-atlas cellular-origin % & Fisher OR of 53 N+ up-regulated genes
#   c: TCGA Epithelial-Filtered Rescue (+CMS, +CRIS+EPIC, Within CMS2/3/4 + PFS)
#   d: Stromal collinearity drop across all 6 cohorts (Original bulk vs sc-Strict Malignant)
# - Canvas: 183 x 198 mm (Nature doubleColumnMm), 300 dpi PNG + PDF/TIFF
# - Reference: refs/figure_refs/32887573_fig2.png
# ============================================================
source("scripts/00_setup.R")
source("scripts/mc_figure.R")
set.seed(SEED)
suppressPackageStartupMessages({
  library(ggplot2); library(patchwork); library(data.table)
})

W <- mc_spec()$doubleColumnMm  # 183 mm

# ---- Panel a: CRC_GSE166555 UMAP (66,050 cells, 12 patients) ----
m1 <- fread("data/archives/tisch/CRC_GSE166555/current/CRC_GSE166555_CellMetainfo_table.tsv")
map_comp_label <- function(lin) {
  fifelse(lin == "Malignant", "Malignant",
  fifelse(lin == "Epithelial", "Normal epithelial",
  fifelse(lin %in% c("Fibroblasts", "Myofibroblasts", "Endothelial", "Enteric glial"), "Stromal / vascular",
  fifelse(lin %in% c("Mono/Macro", "DC", "Mast"), "Myeloid",
  fifelse(lin %in% c("CD4Tconv", "CD8T", "CD8Tex", "Tprolif", "B", "Plasma"), "Lymphoid", "Other")))))
}
m1[, comp := factor(map_comp_label(`Celltype (major-lineage)`),
                    levels = c("Malignant", "Normal epithelial", "Stromal / vascular", "Myeloid", "Lymphoid"))]
m1 <- m1[!is.na(comp)]
set.seed(SEED)
m1_shuf <- m1[sample(.N)]

COL_SC <- c(
  Malignant            = "#C4615A",
  `Normal epithelial`  = "#E7D894",
  `Stromal / vascular` = "#384D7A",
  Myeloid              = "#8A6CAA",
  Lymphoid             = "#65B9B7"
)

pa_base <- ggplot(m1_shuf, aes(UMAP_1, UMAP_2, colour = comp)) +
  geom_point(size = 0.16, alpha = 0.72, stroke = 0) +
  scale_colour_manual(values = COL_SC, name = NULL,
                      guide = guide_legend(nrow = 2, override.aes = list(size = 2.0, alpha = 1))) +
  labs(title = "CRC tumour & normal mucosa atlas (GSE166555)") +
  theme_mc(W) +
  theme(legend.position = "bottom")
pa <- mc_umap_axes(pa_base, basis = "UMAP", n_cells = nrow(m1), size_pt = mc_spec()$minFontPt)

# ---- Panel b: Dual-atlas cellular-origin enrichment of 53 N+ up-regulated genes ----
enr <- fread(file.path(PATH$results, "sc_lineage_enrichment.csv"))[direction == "up_in_Npos"]
enr[, comp_lab := fcase(
  compartment == "Stromal_Vascular", "Stromal / vascular",
  compartment == "Myeloid", "Myeloid",
  compartment == "Lymphoid", "Lymphoid",
  compartment == "Normal_Epithelial", "Normal epithelial",
  compartment == "Malignant", "Malignant"
)]
enr[, comp_lab := factor(comp_lab, levels = rev(c("Stromal / vascular", "Myeloid", "Lymphoid", "Normal epithelial", "Malignant")))]
enr[, atlas_lab := factor(ifelse(atlas == "CRC_GSE166555", "GSE166555 (12 pts)", "E-MTAB-8107 (7 pts)"),
                          levels = c("GSE166555 (12 pts)", "E-MTAB-8107 (7 pts)"))]
enr[, sig := fifelse(P_BH < 0.001, "**", fifelse(P_BH < 0.05, "*", ""))]
enr[, lbl := ifelse(n_overlap > 0,
                    sprintf("%.1f%% (OR %.1f%s)", pct_set, OR, sig),
                    "0.0%")]

pb <- ggplot(enr, aes(pct_set, comp_lab, fill = atlas_lab)) +
  geom_col(position = position_dodge(width = 0.76), width = 0.68) +
  geom_text(aes(label = lbl),
            position = position_dodge(width = 0.76),
            hjust = -0.08, size = mc_spec()$minFontPt / .pt, colour = "#1F2430") +
  scale_fill_manual(values = c(`GSE166555 (12 pts)` = "#384D7A", `E-MTAB-8107 (7 pts)` = "#C4615A"),
                    name = NULL) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.56))) +
  labs(x = "Share of 53 N+ up-regulated bulk genes (%)", y = NULL,
       title = "Cellular origin across two scRNA-seq atlases") +
  theme_mc(W) +
  theme(legend.position = "bottom")

# ---- Panel c: TCGA Epithelial-Filtered Rescue (+CMS, +EPIC all & Within all 4 TCGA CMS strata) ----
sc_rep <- fread(file.path(PATH$results, "sc_subscores_replication.csv"))
deep_tc <- fread(file.path(PATH$results, "sc_strict_malignant_deep_tcga.csv"))

tc_sc <- sc_rep[cohort == "TCGA COAD+READ"]
c_rows <- rbindlist(list(
  tc_sc[score_type == "Original bulk 100-gene",
        .(label = "Original bulk 100 (+CMS)", grp = "Bulk / TME", OR = OR_adj_subtype, lower = lower_adj, upper = upper_adj, P = P_adj)],
  tc_sc[score_type == "sc-Stromal/Vascular sub",
        .(label = "sc-Stromal/vascular (+CMS)", grp = "Bulk / TME", OR = OR_adj_subtype, lower = lower_adj, upper = upper_adj, P = P_adj)],
  tc_sc[score_type == "sc-Immune/Myeloid sub",
        .(label = "sc-Immune/myeloid (+CMS)", grp = "Bulk / TME", OR = OR_adj_subtype, lower = lower_adj, upper = upper_adj, P = P_adj)],
  deep_tc[model == "+Clin+MSI+CMS",
        .(label = "sc-Strict mal. (+CMS)", grp = "Strict malignant", OR, lower, upper, P)],
  deep_tc[model == "+Clin+MSI+CMS+CRIS+EPIC all",
        .(label = "sc-Strict mal. (+CMS+CRIS+EPIC)", grp = "Strict malignant", OR, lower, upper, P)],
  deep_tc[model == "Within TCGA CMS1",
        .(label = sprintf("sc-Strict mal.: CMS1 (n = %d)", n), grp = "Within TCGA CMS", OR, lower, upper, P = P_BH)],
  deep_tc[model == "Within TCGA CMS2",
        .(label = sprintf("sc-Strict mal.: CMS2 (n = %d)", n), grp = "Within TCGA CMS", OR, lower, upper, P = P_BH)],
  deep_tc[model == "Within TCGA CMS3",
        .(label = sprintf("sc-Strict mal.: CMS3 (n = %d)", n), grp = "Within TCGA CMS", OR, lower, upper, P = P_BH)],
  deep_tc[model == "Within TCGA CMS4",
        .(label = sprintf("sc-Strict mal.: CMS4 (n = %d)", n), grp = "Within TCGA CMS", OR, lower, upper, P = P_BH)]
))
c_rows[, label := factor(label, levels = rev(label))]
c_rows[, grp := factor(grp, levels = c("Bulk / TME", "Strict malignant", "Within TCGA CMS"))]
c_rows[, p_txt := ifelse(P < 0.001, "P < 0.001", sprintf("P = %.3f", P))]

hr_mal <- tc_sc[score_type == "sc-Strict Malignant 100"]$HR_surv_adj[1]
p_mal  <- tc_sc[score_type == "sc-Strict Malignant 100"]$P_surv_adj[1]
hr_str <- tc_sc[score_type == "sc-Stromal/Vascular sub"]$HR_surv_adj[1]
p_str  <- tc_sc[score_type == "sc-Stromal/Vascular sub"]$P_surv_adj[1]

pc <- ggplot(c_rows, aes(OR, label, colour = grp)) +
  geom_vline(xintercept = 1, linetype = "dashed", linewidth = 0.3, colour = "#5A6270") +
  geom_pointrange(aes(xmin = lower, xmax = upper), size = 0.28, linewidth = 0.48) +
  geom_text(aes(x = upper * 1.07, label = p_txt), hjust = 0,
            size = mc_spec()$minFontPt / .pt, colour = "#1F2430", show.legend = FALSE) +
  scale_colour_manual(values = c(`Bulk / TME` = "#384D7A", `Strict malignant` = "#C4615A", `Within TCGA CMS` = "#65B9B7"),
                      name = NULL) +
  scale_x_log10(breaks = c(0.7, 1.0, 2.0, 4.0, 8.0)) +
  coord_cartesian(xlim = c(0.65, 17.5)) +
  labs(x = "TCGA adjusted N+ OR per SD (95% CI, log scale)", y = NULL,
       title = "Epithelial filtering rescues TCGA N+ in CMS2/3",
       subtitle = sprintf("TCGA CMS-adj. PFS: mal. HR %.2f (P=%.2f), str. HR %.2f (P=%.2f)",
                          hr_mal, p_mal, hr_str, p_str)) +
  theme_mc(W) +
  theme(legend.position = "bottom")

# ---- Panel d: Stromal collinearity collapse across all 6 bulk cohorts ----
dumb <- sc_rep[score_type %in% c("Original bulk 100-gene", "sc-Strict Malignant 100"),
               .(cohort, score_type, r_stromal)]
dumb_w <- dcast(dumb, cohort ~ score_type, value.var = "r_stromal")
setnames(dumb_w, c("Original bulk 100-gene", "sc-Strict Malignant 100"), c("r_orig", "r_strict"))
coh_ord <- c("GSE39582 discovery", "GSE39582 validation", "TCGA COAD+READ",
             "GSE41258", "GSE14333", "GSE17536")
dumb_w[, cohort := factor(cohort, levels = rev(coh_ord))]
dumb[, cohort := factor(cohort, levels = rev(coh_ord))]
dumb[, score_short := factor(ifelse(score_type == "Original bulk 100-gene",
                                    "Original bulk 100", "sc-Strict malignant 100"),
                             levels = c("Original bulk 100", "sc-Strict malignant 100"))]

pd <- ggplot() +
  geom_segment(data = dumb_w, aes(x = r_strict, xend = r_orig, y = cohort, yend = cohort),
               colour = "#9AA1AE", linewidth = 0.6) +
  geom_point(data = dumb, aes(x = r_stromal, y = cohort, colour = score_short), size = 2.4) +
  geom_text(data = dumb_w, aes(x = r_strict - 0.03, y = cohort, label = sprintf("%.2f", r_strict)),
            hjust = 1, size = mc_spec()$minFontPt / .pt, colour = "#C4615A") +
  geom_text(data = dumb_w, aes(x = r_orig + 0.03, y = cohort, label = sprintf("%.2f", r_orig)),
            hjust = 0, size = mc_spec()$minFontPt / .pt, colour = "#384D7A") +
  scale_colour_manual(values = c(`Original bulk 100` = "#384D7A", `sc-Strict malignant 100` = "#C4615A"),
                      name = NULL) +
  scale_x_continuous(limits = c(0.18, 1.02), breaks = seq(0.2, 1.0, 0.2)) +
  labs(x = "Correlation with ESTIMATE stromal score (Pearson r)", y = NULL,
       title = "In silico epithelial filtering halves stromal collinearity") +
  theme_mc(W) +
  theme(legend.position = "bottom")

f8 <- mc_compose(pa, pb, pc, pd, design = "AB\nCD",
                 widths = c(1.06, 1.04), heights = c(1.06, 1.06),
                 width_mm = W, height_mm = 198)
mc_save(f8, file.path(PATH$figures, "fig8_single_cell.png"),
        width_mm = W, height_mm = 198,
        ref = "refs/figure_refs/32887573_fig2.png",
        formats = c("pdf", "tiff"))
cat("fig8_single_cell done\n")
