# ============================================================
# fig2_program.R — Figure 2: Discovery of the bulk nodal
# programme (Nature double-column 183 mm)
#
# Design Spec (per figure-standard & plan/upgrade_analysis_plan.md):
# - Conclusion: Zero genes survive full-model FDR < 0.05 in GSE39582
#   discovery (min adj.P = 0.280); fallback T+MMR 100-gene programme
#   separates N+ from N0 in discovery (including T3) but collapses in
#   internal validation.
# - Panels:
#   a: Full-model volcano plot (explicit raw P = 0.05 line vs FDR = 0.05 count)
#   b: Top 100 programme genes expression heatmap re-indexed continuously within N0/N+
#   c: Programme score by N status in GSE39582 discovery vs validation
#   d: Programme score by N status restricted to the T3 stratum (discovery)
# - Canvas: 183 x 175 mm (Nature doubleColumnMm), 300 dpi PNG + PDF/TIFF
# - Reference: refs/figure_refs/23700391_fig1.png
# ============================================================
source("scripts/00_setup.R")
source("scripts/mc_figure.R")
set.seed(SEED)
suppressPackageStartupMessages({
  library(ggplot2); library(patchwork); library(data.table); library(ggrepel)
})

W <- mc_spec()$doubleColumnMm  # 183 mm
co <- readRDS(file.path(PATH$processed, "scored_upgraded.rds"))
g39 <- co$gse39582$pheno[!is.na(co$gse39582$pheno$qc_outlier) & !co$gse39582$pheno$qc_outlier, ]
g39$N <- factor(g39$n_status, levels = c("N0", "N+"))
dis <- g39[g39$dataset == "discovery", ]
dis$score <- as.numeric(scale(dis$score_ssgsea))
val <- g39[g39$dataset == "validation", ]
val$score <- as.numeric(scale(val$score_ssgsea))
COL_N <- mc_colors(c("N0", "N+"))

# Panel a: Full-model volcano plot with explicit raw P = 0.05 threshold vs FDR = 0.05 summary
tt <- as.data.table(readRDS(file.path(PATH$processed, "program_genes_full.rds")))
tt[, neglogP := -log10(pmax(P.Value, 1e-300))]
top <- fread(file.path(PATH$results, "program_genes.csv"))
psum <- fread(file.path(PATH$results, "program_summary.csv"))
tt[, in_prog := gene %in% top$gene]

top_up <- tt[in_prog == TRUE & logFC > 0 & !grepl("^LOC", gene)][order(P.Value)][1:min(2, .N)]
top_dn <- tt[in_prog == TRUE & logFC < 0 & !grepl("^LOC", gene)][order(P.Value)][1:min(2, .N)]
min_fdr <- min(tt$adj.P.Val, na.rm = TRUE)
xr <- range(tt$logFC, na.rm = TRUE)

pa <- ggplot(tt, aes(logFC, neglogP)) +
  geom_point(data = tt[in_prog == FALSE], colour = "#C8CDD6", size = 0.45, alpha = 0.55) +
  geom_point(data = tt[in_prog == TRUE], colour = "#C4615A", size = 0.85, alpha = 0.85) +
  geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed", linewidth = 0.3, colour = "#5A6270") +
  geom_hline(yintercept = -log10(0.05), linetype = "dotted", linewidth = 0.35, colour = "#5A6270") +
  geom_text_repel(data = top_dn, aes(label = gene),
                  xlim = c(NA, -0.52), direction = "y", hjust = 1,
                  size = mc_spec()$minFontPt / .pt, fontface = "italic",
                  colour = "#1F2430", box.padding = 0.25, force = 2,
                  min.segment.length = 0, segment.size = 0.25, segment.colour = "#5A6270", seed = SEED) +
  geom_text_repel(data = top_up, aes(label = gene),
                  xlim = c(0.52, NA), direction = "y", hjust = 0,
                  size = mc_spec()$minFontPt / .pt, fontface = "italic",
                  colour = "#1F2430", box.padding = 0.25, force = 2,
                  min.segment.length = 0, segment.size = 0.25, segment.colour = "#5A6270", seed = SEED) +
  annotate("text", x = max(xr[2], 0.88), y = -log10(0.05) + 0.16, hjust = 1, vjust = 0,
           label = "raw P = 0.05", size = mc_spec()$minFontPt / .pt, colour = "#5A6270") +
  scale_x_continuous(limits = c(min(xr[1] - 0.15, -0.95), max(xr[2] + 0.15, 0.95))) +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.10))) +
  labs(x = expression(log[2]~"FC (N+ vs N0, fully adjusted)"),
       y = expression(-log[10]~"(raw P)"),
       title = "Full-model differential expression",
       subtitle = sprintf("%d genes at FDR < 0.05 (min adj. P = %.3f)",
                          psum$n_FDR005[1], min_fdr)) +
  theme_mc(W)

# Panel b: Top 100 programme genes expression heatmap (continuous x within N0 and N+ facets -> zero white stripes)
prog_genes <- top$gene[top$gene %in% rownames(co$gse39582$expr)]
e <- co$gse39582$expr[prog_genes, dis$sample, drop = FALSE]
ez <- t(scale(t(e)))
ez[ez > 2.5] <- 2.5
ez[ez < -2.5] <- -2.5

# Order genes: Up block clustered + Down block clustered for clean visual contrast
up_g <- intersect(top[direction == "up_in_Npos"]$gene, rownames(ez))
dn_g <- intersect(top[direction == "down_in_Npos"]$gene, rownames(ez))
ord_up <- up_g[hclust(dist(ez[up_g, , drop = FALSE]))$order]
ord_dn <- dn_g[hclust(dist(ez[dn_g, , drop = FALSE]))$order]
g_levels <- rev(c(ord_up, ord_dn))

# Re-index x continuously WITHIN N0 and N+ ordered by score
dis_dt <- as.data.table(dis)[, .(sample, N, score)]
setorder(dis_dt, N, score)
dis_dt[, x_in_grp := seq_len(.N), by = N]
n0_n <- sum(dis_dt$N == "N0")
np_n <- sum(dis_dt$N == "N+")
dis_dt[, N_lab := factor(ifelse(N == "N0", sprintf("N0 (n = %d)", n0_n), sprintf("N+ (n = %d)", np_n)),
                         levels = c(sprintf("N0 (n = %d)", n0_n), sprintf("N+ (n = %d)", np_n)))]

ez_ord <- ez[g_levels, dis_dt$sample, drop = FALSE]
long <- data.table(
  gene = factor(rep(g_levels, times = ncol(ez_ord)), levels = g_levels),
  x = rep(dis_dt$x_in_grp, each = nrow(ez_ord)),
  N_lab = rep(dis_dt$N_lab, each = nrow(ez_ord)),
  z = as.numeric(ez_ord)
)

pb <- ggplot(long, aes(x, gene, fill = z)) +
  geom_raster() +
  facet_grid(cols = vars(N_lab), scales = "free_x", space = "free_x") +
  scale_fill_gradient2(low = "#2B4C7E", mid = "white", high = "#B23A3A", midpoint = 0,
                       limits = c(-2.5, 2.5), breaks = c(-2.5, 0, 2.5),
                       name = "Row z-score",
                       guide = guide_colorbar(barheight = unit(2.5, "mm"), barwidth = unit(26, "mm"))) +
  scale_x_continuous(expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  labs(x = "Discovery tumours ordered by score within N group", y = "Top 100 genes (53 up / 47 down)",
       title = "Fallback 100-gene programme expression") +
  theme_mc(W) +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        axis.line = element_blank(),
        legend.position = "bottom",
        strip.background = element_blank())

# Panel c: Score by N status in Discovery vs Validation with exact Wilcoxon P
w_dis <- wilcox.test(score ~ N, data = dis)$p.value
w_val <- wilcox.test(score ~ N, data = val)$p.value
fmt_p <- function(p) ifelse(p < 1e-4, sprintf("P = %.1e", p), sprintf("P = %.3f", p))

scd <- rbind(
  data.frame(set = sprintf("Discovery (n = %d)", nrow(dis)), score = dis$score, N = dis$N),
  data.frame(set = sprintf("Validation (n = %d)", nrow(val)), score = val$score, N = val$N)
)
scd$set <- factor(scd$set, levels = unique(scd$set))
ann_c <- data.frame(
  set = factor(levels(scd$set), levels = levels(scd$set)),
  x = 1.5, y = 3.25,
  lbl = c(fmt_p(w_dis), fmt_p(w_val))
)

pc <- ggplot(scd, aes(N, score, fill = N)) +
  geom_violin(width = 0.72, alpha = 0.55, colour = NA) +
  geom_boxplot(width = 0.18, outlier.shape = NA, fill = "white", linewidth = 0.3) +
  geom_text(data = ann_c, aes(x = x, y = y, label = lbl), inherit.aes = FALSE,
            size = mc_spec()$minFontPt / .pt, colour = "#1F2430") +
  facet_wrap(vars(set)) +
  scale_fill_manual(values = COL_N, guide = "none") +
  coord_cartesian(ylim = c(-3.1, 3.6)) +
  labs(x = NULL, y = "Programme score (SD)", title = "Programme score in discovery vs validation") +
  theme_mc(W)

# Panel d: T3 stratum in Discovery
t3d <- dis[dis$t_stage == "3", ]
w_t3 <- wilcox.test(score ~ N, data = t3d)$p.value
pd <- ggplot(t3d, aes(N, score, fill = N)) +
  geom_violin(width = 0.65, alpha = 0.55, colour = NA) +
  geom_boxplot(width = 0.16, outlier.shape = NA, fill = "white", linewidth = 0.3) +
  annotate("text", x = 1.5, y = 3.25, label = fmt_p(w_t3),
           size = mc_spec()$minFontPt / .pt, colour = "#1F2430") +
  scale_fill_manual(values = COL_N, guide = "none") +
  coord_cartesian(ylim = c(-3.1, 3.6)) +
  labs(x = NULL, y = "Programme score (SD)",
       title = sprintf("T3 stratum in discovery (n = %d)", nrow(t3d))) +
  theme_mc(W)

f2 <- mc_compose(pa, pb, pc, pd, design = "AB\nCD",
                 widths = c(1.0, 1.15), heights = c(1.15, 0.95),
                 width_mm = W, height_mm = 175)
mc_save(f2, file.path(PATH$figures, "fig2_program.png"),
        width_mm = W, height_mm = 175,
        ref = "refs/figure_refs/23700391_fig1.png",
        formats = c("pdf", "tiff"))
cat("fig2_program done\n")
