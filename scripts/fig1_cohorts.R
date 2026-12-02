# ============================================================
# fig1_cohorts.R — Figure 1: Cohort assembly, CIT×CMS concordance
# and multi-cohort overview (Nature double-column 183 mm)
#
# Design Spec (per figure-standard & plan/upgrade_analysis_plan.md):
# - Conclusion: Five stage I–III CRC cohorts (n = 1,460) harmonized with
#   unified CMS subtyping (CIT×CMS Cramer's V = 0.739) and TCGA PFS events.
# - Panels:
#   a: GSE39582 cohort assembly flow schematic (mc_schematic)
#   b: N0/N+ distribution across native CIT C1–C6 subtypes (discovery)
#   c: GSE39582 native CIT C1–C6 vs CMScaller CMS1–CMS4 concordance heatmap (MAIN)
#   d: Analysed sample sizes and survival/recurrence events across all 6 cohort arms
# - Canvas: 183 x 175 mm (Nature doubleColumnMm), 300 dpi PNG + PDF/TIFF
# - Reference: refs/figure_refs/23700391_fig1.png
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
dis$N <- factor(dis$n_status, levels = c("N0", "N+"))
dis$CIT <- factor(dis$cit, levels = paste0("C", 1:6))

COL_N <- mc_colors(c("N0", "N+"))

# Panel a: Cohort assembly schematic (aligned horizontal boxes and centered arrows)
fl <- fread(file.path(PATH$results, "flow_counts.csv"))
flow <- data.frame(
  x = c(1, 3.2, 5.4, 7.6),
  label = c(
    sprintf("Screened primary\nGSE39582 (n = %d)", fl$n[1]),
    sprintf("Stage I–III, M0\n(n = %d)", fl$n[2]),
    sprintf("N status recorded\n(n = %d)", fl$n[3]),
    sprintf("Post-QC analysed\n(n = %d)", fl$n[4])
  )
)
arrows_df <- data.frame(x = c(1.88, 4.08, 6.28), xend = c(2.32, 4.52, 6.72), y = 1)
pa <- ggplot(flow) +
  geom_segment(data = arrows_df, aes(x = x, xend = xend, y = y, yend = y),
               arrow = arrow(length = unit(1.5, "mm"), type = "closed"),
               colour = "#5A6270", linewidth = 0.4) +
  geom_label(aes(x = x, y = 1, label = label),
             fill = "#EEF1F7", colour = "#1F2430", lineheight = 0.95,
             linewidth = 0.3, size = mc_spec()$minFontPt / .pt,
             label.padding = unit(0.28, "lines")) +
  coord_cartesian(xlim = c(0.1, 8.5), ylim = c(0.65, 1.35)) +
  theme_mc(W) +
  theme(axis.text = element_blank(), axis.title = element_blank(),
        axis.ticks = element_blank(), axis.line = element_blank(),
        panel.grid = element_blank()) +
  labs(title = "GSE39582 stage I–III cohort assembly")
pa <- mc_schematic(pa)

# Panel b: N status across native CIT subtypes in discovery
pb_data <- as.data.frame(table(CIT = dis$CIT, N = dis$N))
names(pb_data) <- c("CIT", "N", "n")
pb <- ggplot(pb_data, aes(CIT, n, fill = N)) +
  geom_col(width = 0.68) +
  scale_fill_manual(values = COL_N, name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
  labs(x = "CIT subtype", y = "Tumours (n)", title = "Node positivity across CIT subtypes") +
  theme_mc(W) + theme(legend.position = "bottom")

# Panel c: Real CIT x CMScaller CMS1-4 concordance heatmap (n = 472)
conc <- fread(file.path(PATH$results, "cit_cms_concordance.csv"))
conc$CIT <- factor(conc$CIT, levels = rev(paste0("C", 1:6)))
conc$CMS <- factor(conc$CMS, levels = c("CMS1", "CMS2", "CMS3", "CMS4", "Unclassified"),
                   labels = c("CMS1", "CMS2", "CMS3", "CMS4", "Uncl."))
conc$lbl <- ifelse(conc$count > 0, sprintf("%d\n(%.0f%%)", conc$count, conc$row_pct), "0")
cv <- conc$cramers_v_classified[1]
pc <- ggplot(conc, aes(CMS, CIT, fill = row_pct)) +
  geom_tile(colour = "white", linewidth = 0.4) +
  geom_text(data = conc[row_pct < 45], aes(label = lbl), colour = "#1F2430",
            size = mc_spec()$minFontPt / .pt, lineheight = 0.85) +
  geom_text(data = conc[row_pct >= 45], aes(label = lbl), colour = "white",
            size = mc_spec()$minFontPt / .pt, lineheight = 0.85) +
  scale_fill_gradient(low = "#F7F9FC", high = "#2B4C7E", limits = c(0, 100),
                      name = "Row %", guide = guide_colorbar(barheight = unit(2.5, "mm"), barwidth = unit(28, "mm"))) +
  scale_x_discrete(expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) +
  labs(x = "CMScaller subtype", y = "Native CIT subtype",
       title = sprintf("CIT vs CMS concordance (Cramér's V = %.2f)", cv)) +
  theme_mc(W) +
  theme(legend.position = "bottom", axis.line = element_blank(), axis.ticks = element_blank())

# Panel d: Analysed sample sizes & events (501 GDC OS events; 95 PFS / 76 OS among 479 PanCanAtlas-matched tumours)
coh <- fread(file.path(PATH$results, "cohorts.csv"))
tc_ok <- co$tcga$pheno[!is.na(co$tcga$pheno$qc_outlier) & !co$tcga$pheno$qc_outlier, ]
n_pfs <- sum(tc_ok$pfs_event == 1, na.rm = TRUE)
coh$cohort <- gsub("-", " ", coh$cohort)
coh$label <- ifelse(coh$cohort == "TCGA COAD+READ",
                    sprintf("%d (%d PFS / %d GDC OS)", coh$n, n_pfs, coh$events),
                    sprintf("%d (%d %s)", coh$n, coh$events, coh$event_type))
pd <- ggplot(coh, aes(reorder(cohort, n), n)) +
  geom_col(fill = "#384D7A", width = 0.62) +
  geom_text(aes(label = label), hjust = -0.08, size = mc_spec()$minFontPt / .pt) +
  coord_flip() +
  scale_y_continuous(expand = expansion(mult = c(0, 0.50))) +
  labs(x = NULL, y = "Analysed stage I–III tumours (n)", title = "Multi-cohort sample sizes and outcome events") +
  theme_mc(W)

f1 <- mc_compose(pa, pb, pc, pd, design = "AA\nBC\nDD",
                 heights = c(0.48, 1.25, 0.95), widths = c(0.95, 1.15),
                 width_mm = W, height_mm = 175)
mc_save(f1, file.path(PATH$figures, "fig1_cohorts.png"),
        width_mm = W, height_mm = 175,
        ref = "refs/figure_refs/23700391_fig1.png",
        formats = c("pdf", "tiff"))
cat("fig1_cohorts done\n")
