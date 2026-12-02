# ============================================================
# 06_robustness.R  —  S10 稳健性检验
# 输出：results/robust_*.csv；图见 07_figures.R
# 随机种子 20261121；置换 1000 次、随机基因集 500 次
# ============================================================
source("scripts/00_setup.R")
source("scripts/mc_trace.R")
set.seed(SEED)
suppressPackageStartupMessages({ library(GSVA); library(clinfun) })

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
  p$STROMA <- as.numeric(scale(p$stromal)); p$IMMUNE <- as.numeric(scale(p$immune))
  p$score <- as.numeric(scale(p$score_ssgsea)); p$score_z <- as.numeric(scale(p$score_zmean))
  p
}
g <- co$gse39582
g_ok <- g$pheno[!is.na(g$pheno$qc_outlier) & !g$pheno$qc_outlier, , drop = FALSE]
dis <- prep_arm(g_ok[g_ok$dataset == "discovery", , drop = FALSE])
dis <- mc_checkpoint(dis, "纳入：GSE39582 discovery 独立分析臂（稳健性检验）", id = "sample")

get_or <- function(d, f) {
  d <- d[complete.cases(d[, all.vars(f)]), ]
  m <- glm(f, family = binomial, data = d)
  cf <- summary(m)$coefficients
  b <- cf["score", 1]; se <- cf["score", 2]
  c(n = nrow(d), OR = exp(b), lower = exp(b - 1.96 * se), upper = exp(b + 1.96 * se), P = cf["score", 4])
}
full <- N ~ score + T + MMR + CIT + STROMA + IMMUNE
rows <- list()
rows[["main (ssGSEA, full adj.)"]] <- c(analysis = "main", get_or(dis, full))

# 1 换评分算法
d <- dis; d$score <- d$score_z
rows[["z-mean score"]] <- c(analysis = "score algorithm", get_or(d, full))

# 2 微环境度量
rows[["adjust stromal only"]] <- c(analysis = "microenvironment",
                                   get_or(dis, N ~ score + T + MMR + CIT + STROMA))
rows[["adjust immune only"]] <- c(analysis = "microenvironment",
                                   get_or(dis, N ~ score + T + MMR + CIT + IMMUNE))
rows[["no stromal/immune adj."]] <- c(analysis = "microenvironment",
                                   get_or(dis, N ~ score + T + MMR + CIT))

# 3 剔除 C4/C6
d <- dis[!dis$CIT %in% c("C4", "C6"), ]; d$CIT <- droplevels(d$CIT)
rows[["exclude C4/C6"]] <- c(analysis = "subtype", get_or(d, full))

# 4 评分对间质/免疫取残差（正交化）
d <- dis
res <- residuals(lm(score ~ STROMA + IMMUNE, data = d))
d$score <- as.numeric(scale(res))
rows[["score residualised on stromal/immune"]] <- c(analysis = "residual score",
  get_or(d, N ~ score + T + MMR + CIT))

rob <- rbindlist(lapply(names(rows), function(k) as.data.table(as.list(rows[[k]]))[, label := k]))
setcolorder(rob, c("analysis", "label", "n", "OR", "lower", "upper", "P"))
fwrite(rob, file.path(PATH$results, "robust_score_variants.csv"))
print(rob)

# 5 N 负荷梯度（Jonckheere-Terpstra）
d <- dis
d$n3 <- factor(ifelse(d$N == "N0", "N0", d$n_stage), levels = c("N0", "N1", "N2"))
d <- d[!is.na(d$n3), ]
jt <- jonckheere.test(d$score, as.integer(d$n3), alternative = "increasing")
jt_df <- data.frame(cohort = "GSE39582-discovery", N0 = sum(d$n3 == "N0"), N1 = sum(d$n3 == "N1"),
                    N2 = sum(d$n3 == "N2"), JT_stat = as.numeric(jt$statistic), P = jt$p.value)
# TCGA 同样
t3 <- co$tcga$pheno; t3 <- t3[!is.na(t3$qc_outlier) & !t3$qc_outlier, ]
t3 <- mc_checkpoint(t3, "纳入：TCGA 质控后样本（N负荷梯度）", id = "sample", side = TRUE)
t3 <- t3[!is.na(t3$n_raw), ]
t3$n3 <- factor(ifelse(t3$n_status == "N0", "N0", sub("[a-c]$", "", t3$n_raw)), levels = c("N0", "N1", "N2"))
t3 <- t3[!is.na(t3$n3), ]
jt2 <- jonckheere.test(scale(t3$score_ssgsea)[, 1], as.integer(t3$n3), alternative = "increasing")
jt_df <- rbind(jt_df, data.frame(cohort = "TCGA", N0 = sum(t3$n3 == "N0"), N1 = sum(t3$n3 == "N1"),
                                 N2 = sum(t3$n3 == "N2"), JT_stat = as.numeric(jt2$statistic), P = jt2$p.value))
fwrite(jt_df, file.path(PATH$results, "robust_n_gradient.csv"))
print(jt_df)

# 6 置换检验：在 T x CIT 层内置换 N 标签 1000 次
d <- dis[complete.cases(dis[, c("N", "T", "MMR", "CIT", "STROMA", "IMMUNE", "score")]), ]
obs <- get_or(d, full)[["OR"]]
strata <- interaction(d$T, d$CIT, drop = TRUE)
set.seed(SEED)
perm_or <- numeric(1000)
for (i in seq_len(1000)) {
  d$Np <- d$N
  for (s in levels(strata)) {
    idx <- which(strata == s)
    d$Np[idx] <- sample(d$N[idx])
  }
  m <- suppressWarnings(glm(Np ~ score + T + MMR + CIT + STROMA + IMMUNE, family = binomial, data = d))
  perm_or[i] <- exp(coef(m)["score"])
}
p_perm <- (1 + sum(abs(log(perm_or)) >= abs(log(obs)))) / 1001
perm_df <- data.frame(model = "full (+T+MMR+CIT+stromal+immune)", n_perm = 1000, obs_OR = obs, null_median = median(perm_or),
                      null_q025 = quantile(perm_or, .025), null_q975 = quantile(perm_or, .975),
                      P_empirical = p_perm)
fwrite(perm_df, file.path(PATH$results, "robust_permutation.csv"))
fwrite(data.frame(OR = perm_or), file.path(PATH$results, "robust_perm_distribution.csv"))
print(perm_df)

# 7 随机基因集对照（表达均值匹配，500 次，z-mean 评分）
sd <- fread(file.path(PATH$results, "score_definition.csv"))
up <- sd$gene[sd$direction == "up_in_Npos"]; dn <- sd$gene[sd$direction == "down_in_Npos"]
e <- g$expr[, d$sample, drop = FALSE]
e <- e[apply(e, 1, var, na.rm = TRUE) > 0, ]
mu <- rowMeans(e, na.rm = TRUE)
genes <- rownames(e)
pick_matched <- function(target, n) {
  idx <- integer(0)
  tt <- target
  while (length(idx) < n) {
    cand <- which(abs(mu - sample(tt, 1)) < 0.5)
    idx <- unique(c(idx, sample(cand, 1)))
  }
  genes[idx]
}
set.seed(SEED)
rand_or <- numeric(500)
for (i in seq_len(500)) {
  s_up <- pick_matched(mu[up], length(up)); s_dn <- pick_matched(mu[dn], length(dn))
  z <- function(gs) colMeans(scale(t(e[gs, , drop = FALSE])))
  sc <- as.numeric(scale(z(s_up) - z(s_dn)))
  dd <- d; dd$score <- as.numeric(scale(sc[match(dd$sample, colnames(e))]))
  rand_or[i] <- suppressWarnings(get_or(dd, full)[["OR"]])
}
rand_df <- data.frame(model = "full (+T+MMR+CIT+stromal+immune)", n_perm = 500, obs_OR = obs,
                      null_median = median(rand_or, na.rm = TRUE),
                      null_q95 = quantile(rand_or, .95, na.rm = TRUE),
                      P_empirical = (1 + sum(rand_or >= obs, na.rm = TRUE)) / (1 + sum(!is.na(rand_or))))
fwrite(rand_df, file.path(PATH$results, "robust_random_genesets.csv"))
fwrite(data.frame(OR = rand_or), file.path(PATH$results, "robust_random_distribution.csv"))
print(rand_df)

# 8 探针折叠规则改为 IQR 最大（仅当本地存在原始 series matrix 时重跑，否则沿用已验证归档）
raw_gse39 <- file.path(PATH$geo, "GSE39582", "GSE39582_series_matrix.txt.gz")
if (file.exists(raw_gse39)) {
  gfull <- read_series_matrix(raw_gse39)
  ann <- read_platform_genes("GPL570")
  ann <- ann[!is.na(ann$symbol) & ann$probe %in% rownames(gfull$expr), ]
  m <- match(ann$probe, rownames(gfull$expr))
  ex <- gfull$expr[m, , drop = FALSE]
  iqr <- apply(ex, 1, IQR, na.rm = TRUE)
  ord <- order(ann$symbol, -iqr)
  ann2 <- ann[ord, ]; ex <- ex[ord, , drop = FALSE]
  kp <- !duplicated(ann2$symbol)
  ex2 <- ex[kp, ]; rownames(ex2) <- ann2$symbol[kp]
  ex2 <- ex2[, d$sample, drop = FALSE]
  sets <- list(UP = intersect(up, rownames(ex2)), DOWN = intersect(dn, rownames(ex2)))
  s <- as.matrix(GSVA::gsva(GSVA::ssgseaParam(ex2, sets, normalize = TRUE, verbose = FALSE), verbose = FALSE))
  zz <- t(scale(t(s)))
  sc2 <- as.numeric(scale(zz["UP", ] - zz["DOWN", ]))
  dd <- d; dd$score <- sc2
  alt <- data.frame(analysis = "probe collapse", label = "highest-IQR probe",
                    as.data.frame(as.list(get_or(dd, full))))
  fwrite(alt, file.path(PATH$results, "robust_probe_collapse.csv"))
  print(alt)
} else {
  cat("Raw GSE39582 series matrix not present locally; retaining verified results/robust_probe_collapse.csv\n")
}

save_session("06_robustness")
cat("done\n")
