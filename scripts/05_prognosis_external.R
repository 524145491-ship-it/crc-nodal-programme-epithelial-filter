# ============================================================
# 05_prognosis_external.R  —  S8 预后增量（探索性）+ S9 外部重演
# 输出：results/prognosis.csv、results/prognosis_models.csv、
#       results/km_groups.csv、results/external.csv、
#       results/external_cox.csv、results/overlap_check.csv
# ============================================================
source("scripts/00_setup.R")
source("scripts/mc_trace.R")
set.seed(SEED)
suppressPackageStartupMessages({ library(survival) })

co <- readRDS(file.path(PATH$processed, "scored.rds"))
master_df <- rbindlist(lapply(names(co), function(nm) {
  d <- as.data.table(co[[nm]]$pheno)[!is.na(qc_outlier) & qc_outlier == FALSE, .(sample)]
  d[, cohort := nm]
  d
}))
master_df <- mc_checkpoint(as.data.frame(master_df), "纳入：全5队列质控后主样本表", id = "sample")
prep_arm <- function(p) {
  p <- p[!is.na(p$qc_outlier) & !p$qc_outlier, , drop = FALSE]
  p$N <- factor(p$n_status, levels = c("N0", "N+"))
  p$T <- droplevels(factor(p$t_stage))
  p$MMR <- droplevels(factor(p$mmr_bin))
  p$CIT <- droplevels(factor(p$cit))
  p$CHT <- factor(ifelse(p$chemo == "Y", "Y", ifelse(p$chemo == "N", "N", NA)), levels = c("N", "Y"))
  p$STROMA <- as.numeric(scale(p$stromal)); p$IMMUNE <- as.numeric(scale(p$immune))
  p$score <- as.numeric(scale(p$score_ssgsea))
  p
}
g_ok <- co$gse39582$pheno[!is.na(co$gse39582$pheno$qc_outlier) & !co$gse39582$pheno$qc_outlier, , drop = FALSE]
g_ok <- mc_checkpoint(g_ok, "纳入：GSE39582 质控后预后与外部验证基准", id = "sample", side = TRUE)
dis <- prep_arm(g_ok[g_ok$dataset == "discovery", , drop = FALSE])
val <- prep_arm(g_ok[g_ok$dataset == "validation", , drop = FALSE])
dis <- mc_checkpoint(dis, "纳入：GSE39582 discovery 独立分析臂", id = "sample", side = TRUE)
val <- mc_checkpoint(val, "纳入：GSE39582 validation 独立分析臂", id = "sample", side = TRUE)

# ---- S8 嵌套 Cox（discovery）-------------------------------
dis$STAGE <- droplevels(factor(dis$stage))
d0 <- dis[complete.cases(dis[, c("rfs_time", "rfs_event", "STAGE", "MMR", "CIT", "STROMA", "IMMUNE", "score")]) &
          dis$rfs_time > 0, ]
cat("prognosis complete cases:", nrow(d0), " events:", sum(d0$rfs_event == 1), "\n")
M0 <- coxph(Surv(rfs_time, rfs_event) ~ STAGE + MMR + CIT + STROMA + IMMUNE, data = d0)
M1 <- coxph(Surv(rfs_time, rfs_event) ~ STAGE + MMR + CIT + STROMA + IMMUNE + score, data = d0)
cat("PH test M1:\n"); print(cox.zph(M1)$table)
c0 <- concordance(M0); c1 <- concordance(M1)
an <- anova(M0, M1)
prog <- data.frame(
  model = c("M0 baseline", "M1 +score"),
  df = c(length(coef(M0)), length(coef(M1))),
  AIC = c(AIC(M0), AIC(M1)),
  Cindex = c(c0$concordance, c1$concordance),
  events = sum(d0$rfs_event == 1), n = nrow(d0))
fwrite(prog, file.path(PATH$results, "prognosis.csv"))
print(prog)
cat("LRT:\n"); print(an)
fwrite(data.frame(term = rownames(summary(M1)$coefficients), summary(M1)$coefficients, check.names = FALSE),
       file.path(PATH$results, "prognosis_models.csv"))
cat("score HR:", exp(coef(M1)["score"]), " P:", summary(M1)$coefficients["score", "Pr(>|z|)"], "\n")

# KM 分组（中位数）
d0$score_group <- factor(ifelse(d0$score > median(d0$score), "High score", "Low score"),
                         levels = c("Low score", "High score"))
km <- survfit(Surv(rfs_time, rfs_event) ~ score_group, data = d0)
fwrite(data.frame(time = km$time, surv = km$surv, strata = rep(names(km$strata), km$strata)),
       file.path(PATH$results, "km_groups.csv"))
sd_km <- survdiff(Surv(rfs_time, rfs_event) ~ score_group, data = d0)
p_lr <- 1 - pchisq(sd_km$chisq, length(sd_km$n) - 1)
sd_st <- survdiff(Surv(rfs_time, rfs_event) ~ score_group + strata(STAGE), data = d0)
p_st <- 1 - pchisq(sd_st$chisq, length(sd_st$n) - 1)
kmstats <- data.frame(n = nrow(d0), events = sum(d0$rfs_event == 1),
                      logrank_P = p_lr, stage_stratified_logrank_P = p_st)
fwrite(kmstats, file.path(PATH$results, "km_stats.csv"))
cat("log-rank p:", p_lr, " stage-stratified p:", p_st, "\n")

# validation：单变量 Cox（30 事件）
val2 <- val[!is.na(val$rfs_time) & !is.na(val$rfs_event) & val$rfs_time > 0, ]
mv <- coxph(Surv(rfs_time, rfs_event) ~ score, data = val2)
s <- summary(mv)$coefficients
valcox <- data.frame(set = "validation", n = nrow(val2), events = sum(val2$rfs_event == 1),
                     HR = exp(s["score", "coef"]), lower = exp(s["score", "coef"] - 1.96 * s["score", "se(coef)"]),
                     upper = exp(s["score", "coef"] + 1.96 * s["score", "se(coef)"]),
                     P = s["score", "Pr(>|z|)"])
print(valcox)

# ---- S9 外部重演 --------------------------------------------
ext <- list(); cox_ext <- list()

# TCGA：N ~ score 校正 T/年龄/性别/部位/间质/免疫
t3 <- co$tcga$pheno
t3 <- t3[!is.na(t3$qc_outlier) & !t3$qc_outlier, ]
t3 <- mc_checkpoint(t3, "纳入：TCGA 质控后 I-III 期原发瘤", id = "sample", side = TRUE)
t3$N <- factor(t3$n_status, levels = c("N0", "N+"))
t3$T <- droplevels(factor(t3$t_stage))
t3$score <- as.numeric(scale(t3$score_ssgsea))
t3$STROMA <- as.numeric(scale(t3$stromal)); t3$IMMUNE <- as.numeric(scale(t3$immune))
t3$sex <- factor(t3$gender)
organ <- tolower(ifelse(is.na(t3$tissue_or_organ_of_origin), "", t3$tissue_or_organ_of_origin))
t3$loc <- factor(ifelse(grepl("rectum|rectosigmoid", organ), "rectum",
                 ifelse(grepl("cecum|ascending|hepatic flexure|transverse", organ), "proximal",
                 ifelse(grepl("splenic flexure|descending|sigmoid", organ), "distal", NA))),
                 levels = c("proximal", "distal", "rectum"))
fit_t <- glm(N ~ score + T + age + sex + loc + STROMA + IMMUNE, family = binomial, data = t3)
cft <- summary(fit_t)$coefficients
ext[["TCGA N+ (adjusted)"]] <- data.frame(set = "TCGA", outcome = "N+ vs N0",
  n = nrow(fit_t$model), events = sum(fit_t$model$N == "N+"),
  OR = exp(cft["score", 1]), lower = exp(cft["score", 1] - 1.96 * cft["score", 2]),
  upper = exp(cft["score", 1] + 1.96 * cft["score", 2]), P = cft["score", 4])
t3os <- t3[!is.na(t3$os_time) & !is.na(t3$os_event) & t3$os_time > 0, ]
t3os$os_month <- t3os$os_time / 30.44
mo <- coxph(Surv(os_month, os_event) ~ score, data = t3os)
so <- summary(mo)$coefficients
cox_ext[["TCGA OS"]] <- data.frame(set = "TCGA", outcome = "OS (univariate)", n = nrow(t3os),
  events = sum(t3os$os_event == 1), HR = exp(so["score", "coef"]),
  lower = exp(so["score", "coef"] - 1.96 * so["score", "se(coef)"]),
  upper = exp(so["score", "coef"] + 1.96 * so["score", "se(coef)"]), P = so["score", "Pr(>|z|)"])
# 校正分期、年龄、性别（使用完整病例，确保 n 与 events 严格对应）
t3os$STAGE <- droplevels(factor(t3os$stage_num))
t3os_adj <- t3os[complete.cases(t3os[, c("os_month", "os_event", "score", "STAGE", "age", "sex")]), ]
mo2 <- coxph(Surv(os_month, os_event) ~ score + STAGE + age + sex, data = t3os_adj)
so2 <- summary(mo2)$coefficients
cox_ext[["TCGA OS adjusted"]] <- data.frame(set = "TCGA", outcome = "OS (adjusted)", n = nrow(t3os_adj),
  events = sum(t3os_adj$os_event == 1), HR = exp(so2["score", "coef"]),
  lower = exp(so2["score", "coef"] - 1.96 * so2["score", "se(coef)"]),
  upper = exp(so2["score", "coef"] + 1.96 * so2["score", "se(coef)"]), P = so2["score", "Pr(>|z|)"])

# GSE41258：N ~ score 校正 T/MSI/间质/免疫；复发 ~ score
p41 <- co$gse41258$pheno
p41 <- p41[!is.na(p41$qc_outlier) & !p41$qc_outlier, ]
p41 <- mc_checkpoint(p41, "纳入：GSE41258 质控后 I-III 期原发瘤", id = "sample", side = TRUE)
p41$N <- factor(p41$n_status, levels = c("N0", "N+"))
p41$T <- droplevels(factor(p41$t_stage))
p41$MSI <- droplevels(factor(p41$msi_bin))
p41$score <- as.numeric(scale(p41$score_ssgsea))
p41$STROMA <- as.numeric(scale(p41$stromal)); p41$IMMUNE <- as.numeric(scale(p41$immune))
f41 <- glm(N ~ score + T + MSI + STROMA + IMMUNE, family = binomial, data = p41)
c41 <- summary(f41)$coefficients
ext[["GSE41258 N+ (adjusted)"]] <- data.frame(set = "GSE41258", outcome = "N+ vs N0",
  n = nrow(f41$model), events = sum(f41$model$N == "N+"),
  OR = exp(c41["score", 1]), lower = exp(c41["score", 1] - 1.96 * c41["score", 2]),
  upper = exp(c41["score", 1] + 1.96 * c41["score", 2]), P = c41["score", 4])
p41r <- p41[!is.na(p41$recur_event) & !is.na(p41$rec_time) & p41$rec_time > 0, ]
mr <- coxph(Surv(rec_time, recur_event) ~ score, data = p41r)
sr <- summary(mr)$coefficients
cox_ext[["GSE41258 recurrence"]] <- data.frame(set = "GSE41258", outcome = "Recurrence (univariate)",
  n = nrow(p41r), events = sum(p41r$recur_event == 1), HR = exp(sr["score", "coef"]),
  lower = exp(sr["score", "coef"] - 1.96 * sr["score", "se(coef)"]),
  upper = exp(sr["score", "coef"] + 1.96 * sr["score", "se(coef)"]), P = sr["score", "Pr(>|z|)"])

# GSE14333 / GSE17536：分期作 N 代理，只报方向
d14 <- co$gse14333$pheno
d14 <- d14[!is.na(d14$qc_outlier) & !d14$qc_outlier, ]
d14 <- mc_checkpoint(d14, "纳入：GSE14333 质控后样本", id = "sample", side = TRUE)
d14$n_proxy <- factor(ifelse(d14$dukes == "C", "N+", "N0"), levels = c("N0", "N+"))
w14 <- wilcox.test(score_ssgsea ~ n_proxy, data = d14)
ext[["GSE14333 N proxy"]] <- data.frame(set = "GSE14333", outcome = "Dukes C vs A/B (proxy)",
  n = nrow(d14), events = sum(d14$n_proxy == "N+"), OR = NA, lower = NA, upper = NA, P = w14$p.value)
d17 <- co$gse17536$pheno
d17 <- d17[!is.na(d17$qc_outlier) & !d17$qc_outlier, ]
d17 <- mc_checkpoint(d17, "纳入：GSE17536 质控后样本", id = "sample", side = TRUE)
d17$n_proxy <- factor(ifelse(d17$stage == 3, "N+", "N0"), levels = c("N0", "N+"))
w17 <- wilcox.test(score_ssgsea ~ n_proxy, data = d17)
ext[["GSE17536 N proxy"]] <- data.frame(set = "GSE17536", outcome = "Stage III vs I/II (proxy)",
  n = nrow(d17), events = sum(d17$n_proxy == "N+"), OR = NA, lower = NA, upper = NA, P = w17$p.value)

extdf <- rbindlist(ext, use.names = TRUE)
coxdf <- rbindlist(cox_ext, use.names = TRUE, fill = TRUE)
valcox$outcome <- "RFS (univariate)"
coxdf <- rbind(coxdf, valcox, fill = TRUE)
# 不可估计 Cox 行保护（无删失观测值 events >= n 时置 NA）
coxdf$note <- NA_character_
bad_cox <- !is.na(coxdf$n) & !is.na(coxdf$events) & coxdf$events >= coxdf$n
coxdf$HR[bad_cox] <- NA_real_
coxdf$lower[bad_cox] <- NA_real_
coxdf$upper[bad_cox] <- NA_real_
coxdf$P[bad_cox] <- NA_real_
coxdf$note[bad_cox] <- "not estimable: no censored observations"
fwrite(extdf, file.path(PATH$results, "external.csv"))
fwrite(coxdf, file.path(PATH$results, "external_cox_checked.csv"))
fwrite(coxdf, file.path(PATH$results, "external_cox.csv"))
print(extdf); print(coxdf)

# 方向一致性汇总（效应符号 + 中位差）
dir_tab <- data.frame(
  cohort = c("GSE39582-discovery", "GSE39582-validation", "TCGA", "GSE41258", "GSE14333", "GSE17536"),
  median_diff = c(
    median(dis$score[dis$N == "N+"], na.rm = TRUE) - median(dis$score[dis$N == "N0"], na.rm = TRUE),
    median(val$score[val$N == "N+"], na.rm = TRUE) - median(val$score[val$N == "N0"], na.rm = TRUE),
    median(t3$score[t3$N == "N+"], na.rm = TRUE) - median(t3$score[t3$N == "N0"], na.rm = TRUE),
    median(p41$score[p41$N == "N+"], na.rm = TRUE) - median(p41$score[p41$N == "N0"], na.rm = TRUE),
    median(d14$score_ssgsea[d14$n_proxy == "N+"], na.rm = TRUE) - median(d14$score_ssgsea[d14$n_proxy == "N0"], na.rm = TRUE),
    median(d17$score_ssgsea[d17$n_proxy == "N+"], na.rm = TRUE) - median(d17$score_ssgsea[d17$n_proxy == "N0"], na.rm = TRUE)))
fwrite(dir_tab, file.path(PATH$results, "direction_consistency.csv"))
print(dir_tab)

# GSE14333 与 GSE17536 样本重叠检查
common <- intersect(rownames(co$gse14333$expr), rownames(co$gse17536$expr))
e1 <- co$gse14333$expr[common, ]; e2 <- co$gse17536$expr[common, ]
cm <- cor(e1, e2, use = "pairwise.complete.obs")
ov <- data.frame(gse14333 = rownames(cm)[row(cm)], gse17536 = colnames(cm)[col(cm)],
                 r = as.numeric(cm))
ov <- ov[ov$r > 0.98, ]
fwrite(ov, file.path(PATH$results, "overlap_check.csv"))
cat("duplicated sample pairs (r>0.98):", nrow(ov), "\n")

save_session("05_prognosis_external")
cat("done\n")
