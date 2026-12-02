# ============================================================
# 07_figures.R  —  S12 投稿级成图（Figure 1–6 + 补充图）
# 每张图一个固定文件名，仅由本脚本生成；蓝图见 plan/analysis_plan.md 第六节
# ============================================================
source("scripts/00_setup.R")
source("scripts/mc_figure.R")
set.seed(SEED)
suppressPackageStartupMessages({
  library(ggplot2); library(patchwork); library(ComplexHeatmap); library(circlize)
  library(survival); library(data.table)
})

co <- readRDS(file.path(PATH$processed, "scored.rds"))
prep <- function(x) {
  p <- x$pheno
  p <- p[!is.na(p$qc_outlier) & !p$qc_outlier, ]
  p$N <- factor(p$n_status, levels = c("N0", "N+"))
  p$T <- droplevels(factor(p$t_stage)); p$MMR <- droplevels(factor(p$mmr_bin))
  p$CIT <- droplevels(factor(p$cit))
  p$score <- as.numeric(scale(p$score_ssgsea))
  p$STROMA <- as.numeric(scale(p$stromal)); p$IMMUNE <- as.numeric(scale(p$immune))
  p
}
g <- prep(co$gse39582); dis <- g[g$dataset == "discovery", ]; val <- g[g$dataset == "validation", ]
COL_N <- c(N0 = "#384D7A", `N+` = "#C4615A")

# ===================== Figure 1 =============================
# A 样本流程；B CIT×N 堆叠柱；C 各队列 N 构成；D 各队列事件数
fl <- fread(file.path(PATH$results, "flow_counts.csv"))
flow <- data.frame(
  x = c(1, 3, 5, 7),
  label = c(sprintf("Screened primary tumours\nGSE39582 (n = %d)", fl$n[1]),
            sprintf("Stage I–III, M0\n(n = %d)", fl$n[2]),
            sprintf("N status available\n(n = %d)", fl$n[3]),
            sprintf("After QC\n(n = %d)", fl$n[4])))
flow$xend <- c(flow$x[-1] - .95, NA)
pa <- ggplot(flow) +
  geom_segment(aes(x = x + .9, xend = xend, y = .55, yend = .55), na.rm = TRUE,
               arrow = arrow(length = unit(1.6, "mm"), type = "closed"),
               colour = "#6B7385", linewidth = .35) +
  geom_label(aes(x = x, y = 1, label = label), fill = "#EEF1F7", colour = "#1F2430",
             lineheight = .95, linewidth = .25, size = mc_spec()$minFontPt / .pt) +
  coord_cartesian(xlim = c(0, 8), ylim = c(.35, 1.35)) +
  theme_mc(180) +
  theme(axis.text = element_blank(), axis.title = element_blank(),
        axis.ticks = element_blank(), axis.line = element_blank(), panel.grid = element_blank(),
        plot.title = element_text(size = 8, hjust = 0)) +
  labs(title = "Cohort assembly")
pa <- mc_schematic(pa)

pb_data <- as.data.frame(table(dis$CIT, dis$N))
names(pb_data) <- c("CIT", "N", "n")
pb <- ggplot(pb_data, aes(CIT, n, fill = N)) +
  geom_col(width = .7) +
  scale_fill_manual(values = COL_N, name = NULL) +
  labs(x = "CIT subtype", y = "Tumours", title = "N status across CIT subtypes") +
  theme_mc(180) + theme(legend.position = "bottom")

pc_data <- rbind(
  data.frame(cohort = "GSE39582", N = dis$n_status),
  data.frame(cohort = "TCGA", N = co$tcga$pheno$n_status),
  data.frame(cohort = "GSE41258", N = co$gse41258$pheno$n_status))
pc_data$N <- factor(pc_data$N, levels = c("N0", "N1", "N2", "N+"))
pc_data$N[pc_data$cohort != "GSE39582"] <- ifelse(pc_data$N[pc_data$cohort != "GSE39582"] == "N0", "N0", "N+")
pc <- ggplot(pc_data, aes(cohort, fill = N)) + geom_bar(position = "fill", width = .65) +
  scale_fill_manual(values = c(N0 = "#384D7A", `N+` = "#C4615A"), name = NULL) +
  scale_y_continuous(labels = scales::percent) +
  labs(x = NULL, y = "Proportion", title = "N category by cohort") +
  theme_mc(180) + theme(legend.position = "none")

coh <- fread(file.path(PATH$results, "cohorts.csv"))
coh$cohort <- gsub("-", " ", coh$cohort)   # 全文统一用空格写法（与 Figure 5 一致）
pd <- ggplot(coh, aes(reorder(cohort, n), n)) +
  geom_col(fill = "#384D7A", width = .6) +
  geom_text(aes(label = paste0(n, " (", events, ")")), hjust = -.15,
            size = mc_spec()$minFontPt / .pt) +
  coord_flip() + scale_y_continuous(expand = expansion(mult = c(0, .25))) +
  labs(x = NULL, y = "Analysed samples (events)", title = "Cohort size and events") +
  theme_mc(180)

f1 <- mc_compose(pa, pb, pc, pd, design = "AA\nBC\nDD",
                 heights = c(.62, 1.15, 1.05), width_mm = 180, height_mm = 170)
mc_save(f1, file.path(PATH$figures, "fig1_cohorts.png"), width_mm = 180, height_mm = 170,
        ref = "refs/figure_refs/23700391_fig1.png")
cat("fig1 done\n")

# ===================== Figure 2 =============================
# A 火山；B 程序基因热图；C 评分按 N（discovery/validation）；D T3 内
tt <- as.data.table(readRDS(file.path(PATH$processed, "program_genes_full.rds")))
tt$neglogP <- -log10(pmax(tt$P.Value, 1e-300))
top <- fread(file.path(PATH$results, "program_genes.csv"))
pa2 <- ggplot(tt, aes(logFC, neglogP)) +
  geom_point(colour = "grey70", size = .5, alpha = .6) +
  geom_point(data = tt[gene %in% top$gene], colour = "#C4615A", size = .7) +
  geom_vline(xintercept = c(-.5, .5), linetype = "dashed", linewidth = .3, colour = "grey40") +
  geom_hline(yintercept = -log10(0.05), linetype = "dotted", linewidth = .3, colour = "grey40") +
  annotate("text", x = -2.6, y = 4.4,
           label = sprintf("%d genes at FDR < 0.05", fread(file.path(PATH$results, "program_summary.csv"))$n_FDR005[1]),
           hjust = 0, size = mc_spec()$minFontPt / .pt) +
  labs(x = expression(log[2]~"FC (N+ vs N0, fully adjusted)"), y = expression(-log[10]~"P"),
       title = "No gene survives full adjustment") +
  theme_mc(180)

e <- co$gse39582$expr[, dis$sample, drop = FALSE]
e <- e[top$gene[top$gene %in% rownames(e)], , drop = FALSE]
ez <- t(scale(t(e))); ez[ez > 2.5] <- 2.5; ez[ez < -2.5] <- -2.5
ord <- order(dis$score, na.last = FALSE)
ha <- HeatmapAnnotation(
  N = dis$N[ord], T = dis$T[ord], MMR = dis$MMR[ord], CIT = dis$CIT[ord],
  col = list(N = COL_N,
             T = c(`1` = "#D9E1F2", `2` = "#9DB3D6", `3` = "#5C7FB3", `4` = "#22436E"),
             MMR = c(pMMR = "#E8E8E8", dMMR = "#D9A441"),
             CIT = c(C1 = "#8DD3C7", C2 = "#FFFFB3", C3 = "#BEBADA", C4 = "#FB8072",
                     C5 = "#80B1D3", C6 = "#FDB462")),
  annotation_name_gp = gpar(fontsize = 6), simple_anno_size = unit(2.5, "mm"),
  annotation_legend_param = list(title_gp = gpar(fontsize = 7), labels_gp = gpar(fontsize = 6),
                                 grid_height = unit(3, "mm"), grid_width = unit(3, "mm")))
# 用 ggplot 栅格画热图，保证字号档与其他面板一致
gord <- hclust(dist(ez))$order
long <- data.table(
  gene = rep(rownames(ez)[gord], times = ncol(ez)),
  sample = rep(seq_len(ncol(ez)), each = nrow(ez)),
  z = as.numeric(ez[gord, ]),
  Ng = rep(dis$N[ord], each = nrow(ez)))
hb <- ggplot(long, aes(sample, factor(gene, levels = rev(rownames(ez)[gord])), fill = z)) +
  geom_raster() +
  facet_grid(cols = vars(Ng), scales = "free_x", space = "free_x") +
  scale_fill_gradient2(low = "#313695", mid = "white", high = "#a50026", midpoint = 0,
                       limits = c(-2.5, 2.5), breaks = c(-2.5, -1.25, 0, 1.25, 2.5),
                       name = "z-score") +
  scale_x_continuous(expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) +
  labs(x = "Tumours ordered by score", y = NULL, title = "Programme genes (top 100)") +
  theme_mc(180) +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        legend.position = "bottom", legend.key.width = unit(12, "mm"),
        strip.background = element_blank(), strip.text = element_text(size = 8))

scd <- rbind(data.frame(set = "Discovery", score = dis$score, N = dis$N),
             data.frame(set = "Validation", score = val$score, N = val$N))
scd$set <- factor(scd$set, levels = c("Discovery", "Validation"))
pc2 <- ggplot(scd, aes(N, score, fill = N)) +
  geom_violin(width = .7, alpha = .55, colour = NA) +
  geom_boxplot(width = .18, outlier.shape = NA, fill = "white", linewidth = .3) +
  facet_wrap(vars(set)) + scale_fill_manual(values = COL_N, guide = "none") +
  labs(x = NULL, y = "Programme score (SD)", title = "Score by N status") +
  theme_mc(180)

t3d <- dis[dis$t_stage == "3", ]
pd2 <- ggplot(t3d, aes(N, score, fill = N)) +
  geom_violin(width = .7, alpha = .55, colour = NA) +
  geom_boxplot(width = .18, outlier.shape = NA, fill = "white", linewidth = .3) +
  scale_fill_manual(values = COL_N, guide = "none") +
  labs(x = NULL, y = "Programme score (SD)", title = "T3 stratum") +
  theme_mc(180)

f2 <- mc_compose(pa2, hb, pc2, pd2, design = "AB\nCD", width_mm = 180, height_mm = 180)
pc2 <- pc2 + coord_cartesian(ylim = c(-3, 3.5))
pd2 <- pd2 + coord_cartesian(ylim = c(-3, 3.5))
f2 <- mc_compose(pa2, hb, pc2, pd2, design = "AB\nCD", width_mm = 180, height_mm = 180)
mc_save(f2, file.path(PATH$figures, "fig2_program.png"), width_mm = 180, height_mm = 180,
        ref = "refs/figure_refs/23700391_fig1.png")
cat("fig2 done\n")

# ===================== Figure 3 =============================
ind <- fread(file.path(PATH$results, "independence.csv"))
ind_d <- ind[set == "discovery"]
labs_model <- c("1 unadjusted" = "Unadjusted", "2 +T" = "+ T stage", "3 +T+MMR" = "+ MMR",
                "4 +T+MMR+CIT" = "+ CIT subtype", "5 +T+MMR+CIT+stromal+immune" = "+ stromal/immune",
                "6 +chemotherapy (full)" = "+ chemotherapy")
ind_d$model <- factor(labs_model[ind_d$model], levels = rev(unname(labs_model)))
pa3 <- ggplot(ind_d, aes(OR, model)) +
  geom_vline(xintercept = 1, linetype = "dashed", linewidth = .3, colour = "grey40") +
  geom_pointrange(aes(xmin = lower, xmax = upper), colour = "#C4615A", size = .3, linewidth = .5) +
  scale_x_log10() +
  labs(x = "Odds ratio per SD (95% CI)", y = NULL,
       title = "Association with N+ after stepwise adjustment") +
  theme_mc(180)

pb3 <- ggplot(ind_d, aes(model, mcFadden)) +
  geom_col(fill = "#384D7A", width = .65) +
  geom_text(aes(label = sprintf("%.2f", mcFadden)), hjust = -.2,
            size = mc_spec()$minFontPt / .pt) +
  coord_flip() + scale_y_continuous(expand = expansion(mult = c(0, .18))) +
  labs(x = NULL, y = "McFadden pseudo-R²", title = "Explained variation") +
  theme_mc(180)

wc <- fread(file.path(PATH$results, "within_cit.csv"))
wc$lab <- ifelse(is.na(wc$OR_adj),
                 sprintf("%s (n = %d; not fitted)", wc$CIT, wc$n),
                 sprintf("%s (n = %d; P = %s)", wc$CIT, wc$n,
                         ifelse(wc$P_adj_BH < 0.001, "<0.001", sprintf("%.3f", wc$P_adj_BH))))
wc$lab <- factor(wc$lab, levels = wc$lab)
wc6 <- wc[wc$CIT == "C6", ]
wc <- wc[!is.na(OR_adj)]
pc3 <- ggplot(wc, aes(OR_adj, lab)) +
  geom_vline(xintercept = 1, linetype = "dashed", linewidth = .3, colour = "grey40") +
  geom_pointrange(aes(xmin = lower, xmax = upper), colour = "#384D7A", size = .3, linewidth = .5) +
  scale_x_log10() +
  annotate("text", x = 0.35, y = 0.55, hjust = 0,
           label = sprintf("C6: n = %d (N0 = %d), not fitted",
                           wc6$n, wc6$n0), size = mc_spec()$minFontPt / .pt) +
  coord_cartesian(ylim = c(0.4, 5.4)) +
  labs(x = "Adjusted OR per SD (95% CI)", y = "CIT subtype (BH-adjusted P)",
       title = "Association within CIT subtypes") +
  theme_mc(180)

perm <- fread(file.path(PATH$results, "robust_perm_distribution_main.csv"))
permobs <- fread(file.path(PATH$results, "robust_permutation_main.csv"))
pd3 <- ggplot(perm, aes(OR)) +
  geom_histogram(bins = 45, fill = "grey70", colour = NA) +
  geom_vline(xintercept = permobs$obs_OR, colour = "#C4615A", linewidth = .7) +
  annotate("text", x = permobs$obs_OR, y = Inf, label = sprintf("observed OR = %.1f\nP = %.3f", permobs$obs_OR, permobs$P_empirical),
           hjust = 1.05, vjust = 1.2, size = mc_spec()$minFontPt / .pt) +
  scale_x_log10() +
  labs(x = "OR under permuted N labels", y = "Permutations",
       title = "Null distribution (main model, 1000 permutations)") +
  theme_mc(180)

f3 <- mc_compose(pa3, pb3, pc3, pd3, design = "AB\nCD", width_mm = 180, height_mm = 180)
mc_save(f3, file.path(PATH$figures, "fig3_independence.png"), width_mm = 180, height_mm = 180,
        ref = "refs/figure_refs/34972191_fig1.png")
cat("fig3 done\n")

# ===================== Figure 4 =============================
# A KM；B C-index/AIC；C HR forest；D score vs stromal
d0 <- dis[!is.na(dis$rfs_time) & !is.na(dis$rfs_event) & dis$rfs_time > 0, ]
d0$grp <- factor(ifelse(d0$score > median(d0$score, na.rm = TRUE), "High score", "Low score"),
                 levels = c("Low score", "High score"))
# 与 S8 预后模型同一完整病例集（05 写出的 km_groups.csv / km_stats.csv）
sdf <- fread(file.path(PATH$results, "km_groups.csv"))
sdf$strata <- sub("score_group=", "", sdf$strata)
sdf <- sdf[, .(time, surv, strata)]
sdf <- rbind(data.frame(time = 0, surv = 1, strata = c("Low score", "High score")), sdf)
kms <- fread(file.path(PATH$results, "km_stats.csv"))
plr <- kms$logrank_P[1]
pst <- kms$stage_stratified_logrank_P[1]
pa4 <- ggplot(sdf, aes(time, surv, colour = strata)) +
  geom_step(linewidth = .55) +
  scale_colour_manual(values = c(`Low score` = "#384D7A", `High score` = "#C4615A"), name = NULL) +
  annotate("text", x = max(sdf$time) * .45, y = .18,
           label = sprintf("Log-rank P = %.3f\nStage-stratified P = %.3f", plr, pst),
           size = mc_spec()$minFontPt / .pt, hjust = 0) +
  labs(x = "Recurrence-free survival (months)", y = "Survival probability",
       title = "RFS by programme score (discovery)") +
  theme_mc(180) + theme(legend.position = "bottom")

prog <- fread(file.path(PATH$results, "prognosis.csv"))
pb4d <- data.frame(
  metric = rep(c("C-index", "AIC"), each = 2),
  model = rep(c("Baseline", "+ score"), 2),
  value = c(prog$Cindex[1], prog$Cindex[2], prog$AIC[1], prog$AIC[2]))
pb4 <- ggplot(pb4d, aes(model, value, fill = model)) +
  geom_col(width = .55) +
  geom_text(aes(label = sprintf(ifelse(metric == "C-index", "%.3f", "%.1f"), value)),
            vjust = -.3, size = mc_spec()$minFontPt / .pt) +
  facet_wrap(vars(metric), scales = "free_y") +
  scale_fill_manual(values = c(Baseline = "#9AA1AE", `+ score` = "#C4615A"), guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, .18))) +
  labs(x = NULL, y = "Value", title = "Prognostic model comparison") +
  theme_mc(180)

cx <- fread(file.path(PATH$results, "external_cox.csv"))
d1 <- d0[complete.cases(d0[, c("rfs_time", "rfs_event", "stage", "MMR", "CIT", "STROMA", "IMMUNE", "score")]), ]
d1$STAGE <- droplevels(factor(d1$stage))
m1 <- coxph(Surv(rfs_time, rfs_event) ~ STAGE + MMR + CIT + STROMA + IMMUNE + score, data = d1)
s1 <- summary(m1)$coefficients
cx <- rbind(data.frame(set = "GSE39582 discovery", outcome = "RFS (adjusted)",
                       n = nrow(d1), events = sum(d1$rfs_event == 1),
                       HR = exp(s1["score", "coef"]),
                       lower = exp(s1["score", "coef"] - 1.96 * s1["score", "se(coef)"]),
                       upper = exp(s1["score", "coef"] + 1.96 * s1["score", "se(coef)"]),
                       P = s1["score", "Pr(>|z|)"]), cx, fill = TRUE)
cx <- cx[cx$n > 30 & is.finite(cx$HR) & is.finite(cx$lower), ]
cx$set[cx$set == "validation"] <- "GSE39582 validation"
cx$label <- paste0(cx$set, " – ", cx$outcome)
cx$label <- factor(cx$label, levels = cx$label)
pc4 <- ggplot(cx, aes(HR, label)) +
  geom_vline(xintercept = 1, linetype = "dashed", linewidth = .3, colour = "grey40") +
  geom_pointrange(aes(xmin = lower, xmax = upper), colour = "#384D7A", size = .3, linewidth = .5, na.rm = TRUE) +
  geom_point(colour = "#384D7A", size = 1) +
  scale_x_log10() +
  labs(x = "Hazard ratio per SD (95% CI)", y = NULL, title = "Survival associations") +
  theme_mc(180)

pd4 <- ggplot(d1, aes(STROMA, score)) +
  geom_point(colour = "#384D7A", size = .6, alpha = .55) +
  geom_smooth(method = "lm", formula = y ~ x, colour = "#C4615A", linewidth = .6, se = FALSE) +
  annotate("text", x = min(d1$STROMA), y = max(d1$score) * .95,
           label = sprintf("r = %.2f", cor(d1$STROMA, d1$score)), hjust = 0,
           size = mc_spec()$minFontPt / .pt) +
  labs(x = "ESTIMATE stromal score (SD)", y = "Programme score (SD)",
       title = "Score tracks stromal content") +
  theme_mc(180)

f4 <- mc_compose(pa4, pb4, pc4, pd4, design = "AB\nCD", width_mm = 180, height_mm = 180)
mc_save(f4, file.path(PATH$figures, "fig4_prognosis.png"), width_mm = 180, height_mm = 180,
        ref = "refs/figure_refs/31504112_fig2.png")
cat("fig4 done\n")

# ===================== Figure 5 =============================
ext <- fread(file.path(PATH$results, "external.csv"))
t3p <- co$tcga$pheno; t3p <- t3p[!is.na(t3p$qc_outlier) & !t3p$qc_outlier, ]
t3p$N <- factor(t3p$n_status, levels = c("N0", "N+")); t3p$score <- as.numeric(scale(t3p$score_ssgsea))
p41p <- co$gse41258$pheno; p41p <- p41p[!is.na(p41p$qc_outlier) & !p41p$qc_outlier, ]
p41p$N <- factor(p41p$n_status, levels = c("N0", "N+")); p41p$score <- as.numeric(scale(p41p$score_ssgsea))

boxN <- function(d, ttl, orlab) {
  ggplot(d, aes(N, score, fill = N)) +
    geom_violin(width = .7, alpha = .55, colour = NA) +
    geom_boxplot(width = .18, outlier.shape = NA, fill = "white", linewidth = .3) +
    scale_fill_manual(values = COL_N, guide = "none") +
    annotate("text", x = 1.5, y = 3.3, label = orlab,
             size = mc_spec()$minFontPt / .pt) +
    coord_cartesian(ylim = c(-3, 3.5)) +
    labs(x = NULL, y = "Programme score (SD)", title = ttl) + theme_mc(180)
}
pa5 <- boxN(t3p, "TCGA COAD+READ", sprintf("adjusted OR = %.2f", ext$OR[ext$set == "TCGA"]))
pb5 <- boxN(p41p, "GSE41258", sprintf("adjusted OR = %.2f", ext$OR[ext$set == "GSE41258"]))

or_tab <- rbind(
  data.frame(cohort = "GSE39582 discovery", OR = ind_d$OR[ind_d$model == "+ CIT subtype"],
             lower = ind_d$lower[ind_d$model == "+ CIT subtype"], upper = ind_d$upper[ind_d$model == "+ CIT subtype"]),
  data.frame(cohort = "GSE39582 validation", OR = ind$OR[ind$set == "validation" & ind$model == "3 +T+MMR"],
             lower = ind$lower[ind$set == "validation" & ind$model == "3 +T+MMR"],
             upper = ind$upper[ind$set == "validation" & ind$model == "3 +T+MMR"]),
  data.frame(cohort = "TCGA", OR = ext$OR[ext$set == "TCGA"], lower = ext$lower[ext$set == "TCGA"], upper = ext$upper[ext$set == "TCGA"]),
  data.frame(cohort = "GSE41258", OR = ext$OR[ext$set == "GSE41258"], lower = ext$lower[ext$set == "GSE41258"], upper = ext$upper[ext$set == "GSE41258"]))
or_tab$cohort <- factor(or_tab$cohort, levels = rev(or_tab$cohort))
pc5 <- ggplot(or_tab, aes(OR, cohort)) +
  geom_vline(xintercept = 1, linetype = "dashed", linewidth = .3, colour = "grey40") +
  geom_pointrange(aes(xmin = lower, xmax = upper), colour = "#384D7A", size = .3, linewidth = .5) +
  scale_x_log10() + labs(x = "Adjusted OR per SD (95% CI)", y = NULL, title = "N association across cohorts") +
  theme_mc(180)

dirn <- fread(file.path(PATH$results, "direction_consistency.csv"))
dirn$cohort <- gsub("-", " ", dirn$cohort)
dirn$cohort <- factor(dirn$cohort, levels = dirn$cohort)
pd5 <- ggplot(dirn, aes(cohort, median_diff)) +
  geom_col(fill = "#384D7A", width = .6) +
  geom_hline(yintercept = 0, linewidth = .3) +
  geom_text(aes(label = sprintf("%.2f", median_diff), hjust = ifelse(median_diff > 0, -.2, 1.2)),
            size = mc_spec()$minFontPt / .pt) +
  coord_flip() + scale_y_continuous(expand = expansion(mult = c(.2, .2))) +
  labs(x = NULL, y = "Median score difference (N+ − N0)", title = "Direction consistency") +
  theme_mc(180)

f5 <- mc_compose(pa5, pb5, pc5, pd5, design = "AB\nCD", width_mm = 180, height_mm = 180)
mc_save(f5, file.path(PATH$figures, "fig5_external.png"), width_mm = 180, height_mm = 180,
        ref = "refs/figure_refs/32887573_fig2.png")
cat("fig5 done\n")

# ===================== Figure 6（稳健性，补充）================
jtd <- fread(file.path(PATH$results, "robust_n_gradient.csv"))
nd1 <- data.frame(cohort = "GSE39582", score = dis$score,
                  ncat = ifelse(dis$N == "N0", "N0", as.character(dis$n_stage)))
nd2 <- data.frame(cohort = "TCGA", score = t3p$score,
                  ncat = ifelse(t3p$N == "N0", "N0", sub("[a-c]$", "", t3p$n_raw)))
nd <- rbind(nd1, nd2)
nd <- nd[nd$ncat %in% c("N0", "N1", "N2"), ]
nd$ncat <- factor(nd$ncat, levels = c("N0", "N1", "N2"))
pa6 <- ggplot(nd, aes(ncat, score, fill = ncat)) +
  geom_boxplot(width = .55, outlier.shape = NA, fill = "#B9C4DA", linewidth = .3) +
  facet_wrap(vars(cohort)) +
  labs(x = "N category", y = "Programme score (SD)", title = "N burden gradient") +
  theme_mc(180)

rv <- fread(file.path(PATH$results, "robust_score_variants.csv"))
rv <- rv[rv$label %in% c("main (ssGSEA, full adj.)", "z-mean score", "exclude C4/C6",
                        "score residualised on stromal/immune", "no stromal/immune adj.")]
rv$label <- factor(rv$label, levels = rv$label)
pb6 <- ggplot(rv, aes(as.numeric(OR), label)) +
  geom_vline(xintercept = 1, linetype = "dashed", linewidth = .3, colour = "grey40") +
  geom_pointrange(aes(xmin = as.numeric(lower), xmax = as.numeric(upper)),
                  colour = "#384D7A", size = .3, linewidth = .5) +
  scale_x_log10() + labs(x = "OR per SD (95% CI)", y = NULL, title = "Score variants") + theme_mc(180)

rnd <- fread(file.path(PATH$results, "robust_random_main_distribution.csv"))
rnds <- fread(file.path(PATH$results, "robust_random_main.csv"))
pc6 <- ggplot(rnd, aes(OR)) +
  geom_histogram(bins = 40, fill = "grey70", colour = NA) +
  geom_vline(xintercept = rnds$obs_OR, colour = "#C4615A", linewidth = .7) +
  scale_x_log10() + labs(x = "OR with matched random gene sets", y = "Draws",
                         title = sprintf("Random gene-set null (OR %.1f, P = %.3f)", rnds$obs_OR, rnds$P_empirical)) +
  theme_mc(180)

algo <- fread(file.path(PATH$results, "score_summary.csv"))
algo_d <- algo[algo$cohort == "gse39582", ]
accr <- fread(file.path(PATH$results, "score_algorithm_corr.csv"))
rr <- accr$pearson_r[accr$cohort == "gse39582"]
pd6 <- ggplot(algo_d, aes(score_ssgsea, score_zmean)) +
  geom_point(colour = "#384D7A", size = .6, alpha = .5) +
  annotate("text", x = min(algo_d$score_ssgsea), y = max(algo_d$score_zmean) * .95,
           label = sprintf("r = %.2f", rr), hjust = 0,
           size = mc_spec()$minFontPt / .pt) +
  labs(x = "ssGSEA score (SD)", y = "Weighted z score (SD)", title = "Score algorithm agreement") +
  theme_mc(180)

f6 <- mc_compose(pa6, pb6, pc6, pd6, design = "AB\nCD", width_mm = 180, height_mm = 180)
mc_save(f6, file.path(PATH$figures, "fig6_robustness.png"), width_mm = 180, height_mm = 180)
cat("fig6 done\n")
