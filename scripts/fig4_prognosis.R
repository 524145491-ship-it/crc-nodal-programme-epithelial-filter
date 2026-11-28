# ============================================================
# fig4_prognosis.R — Figure 4: Prognostic evaluation across
# GSE39582 (RFS/OS) and TCGA PanCanAtlas (PFS/DSS/DFS/OS)
# (Nature double-column 183 mm)
#
# Design Spec (per figure-standard & plan/upgrade_analysis_plan.md):
# - Conclusion: The bulk nodal programme adds zero incremental
#   prognostic value for RFS, PFS, DSS, DFS or OS across GSE39582
#   and TCGA PanCanAtlas (all LRT P >= 0.19) and tightly tracks
#   ESTIMATE stromal content (r = 0.74–0.83).
# - Panels:
#   a: GSE39582 discovery RFS Kaplan-Meier curve (Low vs High score)
#   b: TCGA COAD+READ PanCanAtlas PFS Kaplan-Meier curve (Low vs High score)
#   c: Multi-endpoint adjusted survival forest plot (9 models across GSE39582 & TCGA)
#   d: Bulk programme score vs ESTIMATE stromal score in GSE39582 and TCGA
# - Canvas: 183 x 178 mm (Nature doubleColumnMm), 300 dpi PNG + PDF/TIFF
# - Reference: refs/figure_refs/31504112_fig2.png
# ============================================================
source("scripts/00_setup.R")
source("scripts/mc_figure.R")
set.seed(SEED)
suppressPackageStartupMessages({
  library(ggplot2); library(patchwork); library(data.table); library(survival)
})

W <- mc_spec()$doubleColumnMm  # 183 mm
co <- readRDS(file.path(PATH$processed, "scored_upgraded.rds"))
g39 <- co$gse39582$pheno[!is.na(co$gse39582$pheno$qc_outlier) & !co$gse39582$pheno$qc_outlier, ]
dis <- g39[g39$dataset == "discovery", ]
dis$score <- as.numeric(scale(dis$score_ssgsea))
dis$STROMA <- as.numeric(scale(dis$stromal))
dis$IMMUNE <- as.numeric(scale(dis$immune))

tc <- co$tcga$pheno[!is.na(co$tcga$pheno$qc_outlier) & !co$tcga$pheno$qc_outlier, ]
tc$score <- as.numeric(scale(tc$score_ssgsea))
tc$STROMA <- as.numeric(scale(tc$stromal))

COL_GRP <- c(`Low score` = "#384D7A", `High score` = "#C4615A")

# Panel a: GSE39582 discovery RFS KM curve (complete-case prognostic cohort)
sdf <- fread(file.path(PATH$results, "km_groups.csv"))
sdf$strata <- sub("score_group=", "", sdf$strata)
sdf <- rbind(data.table(time = 0, surv = 1, strata = c("Low score", "High score")),
             sdf[, .(time, surv, strata)])
kms <- fread(file.path(PATH$results, "km_stats.csv"))
n_rfs <- fread(file.path(PATH$results, "prognosis.csv"))$n[1]
ev_rfs <- fread(file.path(PATH$results, "prognosis.csv"))$events[1]

pa <- ggplot(sdf, aes(time, surv, colour = strata)) +
  geom_step(linewidth = 0.55) +
  scale_colour_manual(values = COL_GRP, name = NULL) +
  scale_y_continuous(limits = c(0, 1.02), breaks = seq(0, 1, 0.25)) +
  annotate("text", x = max(sdf$time) * 0.04, y = 0.14, hjust = 0, vjust = 0,
           label = sprintf("Log-rank P = %.3f\nStage-stratified P = %.3f\n(n = %d, %d events)",
                           kms$logrank_P[1], kms$stage_stratified_logrank_P[1], n_rfs, ev_rfs),
           size = mc_spec()$minFontPt / .pt, colour = "#1F2430") +
  labs(x = "Recurrence-free survival (months)", y = "Survival probability",
       title = "GSE39582 discovery RFS") +
  theme_mc(W) + theme(legend.position = "bottom")

# Panel b: TCGA PanCanAtlas PFS KM curve (n = 479 matched)
tc_pfs <- tc[!is.na(tc$pfs_months) & !is.na(tc$pfs_event) & tc$pfs_months > 0, ]
tc_pfs$grp <- factor(ifelse(tc_pfs$score > median(tc_pfs$score, na.rm = TRUE), "High score", "Low score"),
                     levels = c("Low score", "High score"))
sf_tc <- survfit(Surv(pfs_months, pfs_event) ~ grp, data = tc_pfs)
lr_tc <- survdiff(Surv(pfs_months, pfs_event) ~ grp, data = tc_pfs)
p_lr_tc <- pchisq(lr_tc$chisq, df = 1, lower.tail = FALSE)
tc_pfs_st <- tc_pfs[!is.na(tc_pfs$stage_num), ]
tc_pfs_st$STAGE <- factor(tc_pfs_st$stage_num)
lr_tc_st <- survdiff(Surv(pfs_months, pfs_event) ~ grp + strata(STAGE), data = tc_pfs_st)
p_lr_tc_st <- pchisq(lr_tc_st$chisq, df = 1, lower.tail = FALSE)
fwrite(data.table(
  cohort = "TCGA COAD+READ",
  endpoint = "PanCanAtlas PFS (positive follow-up)",
  n = nrow(tc_pfs),
  events = sum(tc_pfs$pfs_event == 1),
  logrank_P = p_lr_tc,
  stage_stratified_logrank_P = p_lr_tc_st
), file.path(PATH$results, "tcga_pfs_km_summary.csv"))

ss_tc <- summary(sf_tc)
sdf_tc <- rbind(
  data.table(time = 0, surv = 1, strata = c("Low score", "High score")),
  data.table(time = ss_tc$time, surv = ss_tc$surv, strata = sub("^grp=", "", as.character(ss_tc$strata)))
)

pb <- ggplot(sdf_tc, aes(time, surv, colour = strata)) +
  geom_step(linewidth = 0.55) +
  scale_colour_manual(values = COL_GRP, name = NULL) +
  scale_y_continuous(limits = c(0, 1.02), breaks = seq(0, 1, 0.25)) +
  annotate("text", x = max(sdf_tc$time) * 0.04, y = 0.14, hjust = 0, vjust = 0,
           label = sprintf("Log-rank P = %.3f\nStage-stratified P = %.3f\n(n = %d, %d events)",
                           p_lr_tc, p_lr_tc_st, nrow(tc_pfs), sum(tc_pfs$pfs_event == 1)),
           size = mc_spec()$minFontPt / .pt, colour = "#1F2430") +
  labs(x = "Progression-free survival (months)", y = "Survival probability",
       title = "TCGA COAD+READ PanCanAtlas PFS") +
  theme_mc(W) + theme(legend.position = "bottom")

# Panel c: Multi-endpoint adjusted survival forest plot
tc_cox <- fread(file.path(PATH$results, "tcga_pfs_dss_cox.csv"))
ext_cox <- fread(file.path(PATH$results, "external_cox.csv"))
d1 <- dis[!is.na(dis$rfs_time) & !is.na(dis$rfs_event) & dis$rfs_time > 0, ]
d1 <- d1[complete.cases(d1[, c("rfs_time", "rfs_event", "stage", "mmr_bin", "cit", "STROMA", "IMMUNE", "score")]), ]
d1$STAGE <- droplevels(factor(d1$stage)); d1$MMR <- droplevels(factor(d1$mmr_bin)); d1$CIT <- droplevels(factor(d1$cit))
m_cit <- coxph(Surv(rfs_time, rfs_event) ~ STAGE + MMR + CIT + STROMA + IMMUNE + score, data = d1)
s_cit <- summary(m_cit)$coefficients
m0_cit <- coxph(Surv(rfs_time, rfs_event) ~ STAGE + MMR + CIT + STROMA + IMMUNE, data = d1)
lrt_cit <- anova(m0_cit, m_cit, test = "LRT")[2, "Pr(>|Chi|)"]

forest_dt <- rbindlist(list(
  data.table(label = sprintf("GSE39582 RFS (CIT, %d ev)", sum(d1$rfs_event == 1)),
             cohort = "GSE39582",
             HR = exp(s_cit["score", "coef"]),
             lower = exp(s_cit["score", "coef"] - 1.96 * s_cit["score", "se(coef)"]),
             upper = exp(s_cit["score", "coef"] + 1.96 * s_cit["score", "se(coef)"]),
             P = lrt_cit),
  tc_cox[endpoint == "GSE39582 discovery RFS (CMS model)",
         .(label = sprintf("GSE39582 RFS (CMS, %d ev)", events), cohort = "GSE39582", HR = HR_adj, lower = lower_adj, upper = upper_adj, P = LRT_P)],
  tc_cox[endpoint == "GSE39582 discovery OS (CMS model)",
         .(label = sprintf("GSE39582 OS (CMS, %d ev)", events), cohort = "GSE39582", HR = HR_adj, lower = lower_adj, upper = upper_adj, P = LRT_P)],
  ext_cox[set == "validation",
          .(label = sprintf("GSE39582 val. RFS (unadj., %d ev)", events), cohort = "GSE39582", HR = HR, lower = lower, upper = upper, P = P)],
  tc_cox[endpoint == "TCGA PFS (clinical baseline)",
         .(label = sprintf("TCGA PFS (clinical, %d ev)", events), cohort = "TCGA", HR = HR_adj, lower = lower_adj, upper = upper_adj, P = LRT_P)],
  tc_cox[endpoint == "TCGA PFS (full CMS+MSI+stroma)",
         .(label = sprintf("TCGA PFS (full CMS, %d ev)", events), cohort = "TCGA", HR = HR_adj, lower = lower_adj, upper = upper_adj, P = LRT_P)],
  tc_cox[endpoint == "TCGA DSS (clinical baseline)",
         .(label = sprintf("TCGA DSS (clinical, %d ev)", events), cohort = "TCGA", HR = HR_adj, lower = lower_adj, upper = upper_adj, P = LRT_P)],
  tc_cox[endpoint == "TCGA DFS (clinical baseline)",
         .(label = sprintf("TCGA DFS (clinical, %d ev)", events), cohort = "TCGA", HR = HR_adj, lower = lower_adj, upper = upper_adj, P = LRT_P)],
  tc_cox[endpoint == "TCGA OS (full CMS+MSI+stroma)",
         .(label = sprintf("TCGA OS (full CMS, %d ev)", events), cohort = "TCGA", HR = HR_adj, lower = lower_adj, upper = upper_adj, P = LRT_P)]
))
forest_dt[, label := factor(label, levels = rev(label))]
forest_dt[, p_lbl := sprintf("P = %.2f", P)]

pc <- ggplot(forest_dt, aes(HR, label, colour = cohort)) +
  geom_vline(xintercept = 1, linetype = "dashed", linewidth = 0.3, colour = "#5A6270") +
  geom_pointrange(aes(xmin = lower, xmax = upper), size = 0.28, linewidth = 0.45) +
  geom_text(aes(x = upper * 1.07, label = p_lbl), hjust = 0,
            size = mc_spec()$minFontPt / .pt, colour = "#1F2430", show.legend = FALSE) +
  scale_colour_manual(values = c(GSE39582 = "#384D7A", TCGA = "#65B9B7"), name = NULL) +
  scale_x_log10(breaks = c(0.5, 0.75, 1.0, 1.5, 2.0), expand = expansion(mult = c(0.06, 0.28))) +
  labs(x = "HR per SD (95% CI, log scale)", y = NULL,
       title = "Null survival associations across endpoints") +
  theme_mc(W) + theme(legend.position = "bottom")

# Panel d: Bulk programme score vs ESTIMATE stromal score across GSE39582 and TCGA
r_g39 <- cor(dis$STROMA, dis$score, use = "complete.obs")
r_tc  <- cor(tc$STROMA, tc$score, use = "complete.obs")
scat <- rbind(
  data.table(cohort = sprintf("GSE39582 discovery (r = %.2f)", r_g39), STROMA = dis$STROMA, score = dis$score),
  data.table(cohort = sprintf("TCGA COAD+READ (r = %.2f)", r_tc), STROMA = tc$STROMA, score = tc$score)
)
scat[, cohort := factor(cohort, levels = unique(cohort))]

pd <- ggplot(scat, aes(STROMA, score)) +
  geom_point(colour = "#384D7A", size = 0.5, alpha = 0.45) +
  geom_smooth(method = "lm", formula = y ~ x, colour = "#C4615A", linewidth = 0.55, se = FALSE) +
  facet_wrap(vars(cohort), ncol = 1) +
  labs(x = "ESTIMATE stromal score (SD)", y = "Programme score (SD)",
       title = "Bulk score tracks stromal content") +
  theme_mc(W)

f4 <- mc_compose(pa, pb, pc, pd, design = "AB\nCD",
                 widths = c(1.18, 0.92), heights = c(0.95, 1.25),
                 width_mm = W, height_mm = 178)
mc_save(f4, file.path(PATH$figures, "fig4_prognosis.png"),
        width_mm = W, height_mm = 178,
        ref = "refs/figure_refs/31504112_fig2.png",
        formats = c("pdf", "tiff"))
cat("fig4_prognosis done\n")
