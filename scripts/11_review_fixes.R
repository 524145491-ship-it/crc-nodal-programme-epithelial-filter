# ============================================================
# 11_review_fixes.R  —  数据分析审核意见的核实与修正（2026-11-21）
# 处理：
#   A 队列纳入数统一为「质控后」口径，并与筛查数分列（审核 #1/#5/#8）
#   B 对主结论模型（+T+MMR+CIT）补做置换与随机基因集零分布（审核 #2）
#   C RNA 提取方法与 N 状态的共线性核查 + 将其纳入的敏感性差异分析（审核 #7）
#   D 外部队列完整病例筛选的缺失结构（审核 #3/#11）
# 输出：results/cohorts.csv（覆盖为质控后口径）、
#       results/robust_permutation_main.csv、robust_perm_distribution_main.csv、
#       results/robust_random_main.csv、results/extraction_batch.csv、
#       results/extraction_sensitivity.csv、results/external_missingness.csv、
#       results/review_fix_summary.csv
# 说明：本脚本不重新派生评分基因，不改动已冻结的 score_definition.csv。
# ============================================================
source("scripts/00_setup.R")
source("scripts/mc_trace.R")
set.seed(SEED)
suppressPackageStartupMessages({ library(data.table); library(limma); library(survival) })

co <- readRDS(file.path(PATH$processed, "scored.rds"))
postqc <- function(x) { p <- x$pheno; p[!is.na(p$qc_outlier) & !p$qc_outlier, ] }
master_df <- rbindlist(lapply(names(co), function(nm) {
  d <- as.data.table(co[[nm]]$pheno)[!is.na(qc_outlier) & qc_outlier == FALSE, .(sample)]
  d[, cohort := nm]
  d
}))
master_df <- mc_checkpoint(as.data.frame(master_df), "纳入：全5队列质控后主样本表", id = "sample")

# ---------------- A. 队列纳入数（质控后） ----------------
g_all <- co$gse39582$pheno
g_q   <- postqc(co$gse39582)
tc_q  <- postqc(co$tcga)
p41_q <- postqc(co$gse41258)
p14_q <- postqc(co$gse14333)
p17_q <- postqc(co$gse17536)

cohorts <- data.frame(
  cohort = c("GSE39582 discovery", "GSE39582 validation", "TCGA COAD+READ", "GSE41258", "GSE14333", "GSE17536"),
  platform = c("GPL570", "GPL570", "RNA-seq", "GPL96", "GPL570", "GPL570"),
  screened = c(sum(g_all$dataset == "discovery"), sum(g_all$dataset == "validation"),
               nrow(co$tcga$pheno), nrow(co$gse41258$pheno), nrow(co$gse14333$pheno), nrow(co$gse17536$pheno)),
  n = c(sum(g_q$dataset == "discovery"), sum(g_q$dataset == "validation"),
        nrow(tc_q), nrow(p41_q), nrow(p14_q), nrow(p17_q)),
  n0 = c(sum(g_q$dataset == "discovery" & g_q$n_status == "N0"),
         sum(g_q$dataset == "validation" & g_q$n_status == "N0"),
         sum(tc_q$n_status == "N0"), sum(p41_q$n_status == "N0"),
         sum(p14_q$dukes %in% c("A", "B")), sum(p17_q$stage < 3)),
  npos = c(sum(g_q$dataset == "discovery" & g_q$n_status == "N+"),
           sum(g_q$dataset == "validation" & g_q$n_status == "N+"),
           sum(tc_q$n_status == "N+"), sum(p41_q$n_status == "N+"),
           sum(p14_q$dukes == "C", na.rm = TRUE), sum(p17_q$stage == 3, na.rm = TRUE)),
  events = c(sum(g_q$rfs_event == 1 & g_q$dataset == "discovery", na.rm = TRUE),
             sum(g_q$rfs_event == 1 & g_q$dataset == "validation", na.rm = TRUE),
             sum(tc_q$os_event == 1, na.rm = TRUE),
             sum(p41_q$recur_event == 1, na.rm = TRUE),
             sum(p14_q$dfs_event == 1, na.rm = TRUE),
             sum(p17_q$dfs_event == 1, na.rm = TRUE)),
  event_type = c("RFS", "RFS", "OS", "recurrence", "DFS", "DFS"),
  stringsAsFactors = FALSE)
fwrite(cohorts, file.path(PATH$results, "cohorts.csv"))
print(cohorts)
cat("A 完成：cohorts.csv 改为质控后口径（screened 列保留筛查数）\n")

# ---------------- B. 主结论模型的零分布 ----------------
prep_arm <- function(p) {
  p <- p[!is.na(p$qc_outlier) & !p$qc_outlier, , drop = FALSE]
  p$N <- factor(p$n_status, levels = c("N0", "N+"))
  p$T <- droplevels(factor(p$t_stage))
  p$MMR <- droplevels(factor(p$mmr_bin))
  p$CIT <- droplevels(factor(p$cit))
  p$STROMA <- as.numeric(scale(p$stromal)); p$IMMUNE <- as.numeric(scale(p$immune))
  p$score <- as.numeric(scale(p$score_ssgsea))
  p
}
dis <- prep_arm(g_q[g_q$dataset == "discovery", , drop = FALSE])
main_f <- N ~ score + T + MMR + CIT           # 主结论模型（不含间质/免疫）
full_f <- N ~ score + T + MMR + CIT + STROMA + IMMUNE

get_or <- function(d, f) {
  d <- d[complete.cases(d[, all.vars(f)]), ]
  m <- glm(f, family = binomial, data = d)
  cf <- summary(m)$coefficients
  b <- cf["score", 1]; se <- cf["score", 2]
  c(n = nrow(d), OR = exp(b), lower = exp(b - 1.96 * se), upper = exp(b + 1.96 * se), P = cf["score", 4])
}

d <- dis[complete.cases(dis[, c("N", "T", "MMR", "CIT", "score")]), ]
obs_main <- get_or(d, main_f)[["OR"]]
strata <- interaction(d$T, d$CIT, drop = TRUE)
set.seed(SEED)                      # 审核 minor #10：置换前显式重设种子
perm_main <- numeric(1000)
for (i in seq_len(1000)) {
  d$Np <- d$N
  for (s in levels(strata)) {
    idx <- which(strata == s)
    d$Np[idx] <- sample(d$N[idx])
  }
  m <- suppressWarnings(glm(Np ~ score + T + MMR + CIT, family = binomial, data = d))
  perm_main[i] <- exp(coef(m)["score"])
}
p_perm <- (1 + sum(abs(log(perm_main)) >= abs(log(obs_main)))) / 1001
perm_tab <- data.frame(model = "main (+T+MMR+CIT)", n_perm = 1000, n = nrow(d),
                       obs_OR = obs_main, null_median = median(perm_main),
                       null_q025 = quantile(perm_main, .025), null_q975 = quantile(perm_main, .975),
                       P_empirical = p_perm)
fwrite(perm_tab, file.path(PATH$results, "robust_permutation_main.csv"))
fwrite(data.frame(OR = perm_main), file.path(PATH$results, "robust_perm_distribution_main.csv"))
print(perm_tab)

# 随机基因集对照（表达均值匹配，500 次，主结论模型）
sdef <- fread(file.path(PATH$results, "score_definition.csv"))
up <- sdef$gene[sdef$direction == "up_in_Npos"]; dn <- sdef$gene[sdef$direction == "down_in_Npos"]
e <- co$gse39582$expr[, d$sample, drop = FALSE]
e <- e[apply(e, 1, var, na.rm = TRUE) > 0, ]
mu <- rowMeans(e, na.rm = TRUE); genes <- rownames(e)
pick_matched <- function(target, n) {
  idx <- integer(0); tt <- target
  while (length(idx) < n) {
    cand <- which(abs(mu - sample(tt, 1)) < 0.5)
    idx <- unique(c(idx, sample(cand, 1)))
  }
  genes[idx]
}
set.seed(SEED)
rand_main <- numeric(500)
for (i in seq_len(500)) {
  s_up <- pick_matched(mu[up], length(up)); s_dn <- pick_matched(mu[dn], length(dn))
  z <- function(gs) colMeans(scale(t(e[gs, , drop = FALSE])))
  sc <- as.numeric(scale(z(s_up) - z(s_dn)))
  dd <- d; dd$score <- as.numeric(scale(sc[match(dd$sample, colnames(e))]))
  rand_main[i] <- get_or(dd, main_f)[["OR"]]
}
rand_tab <- data.frame(model = "main (+T+MMR+CIT)", n_perm = 500, obs_OR = obs_main,
                       null_median = median(rand_main, na.rm = TRUE),
                       null_q95 = quantile(rand_main, .95, na.rm = TRUE),
                       P_empirical = (1 + sum(rand_main >= obs_main, na.rm = TRUE)) / (1 + sum(!is.na(rand_main))))
fwrite(rand_tab, file.path(PATH$results, "robust_random_main.csv"))
fwrite(data.frame(OR = rand_main), file.path(PATH$results, "robust_random_main_distribution.csv"))
print(rand_tab)
cat("B 完成：主结论模型置换与随机基因集零分布\n")

# ---------------- C. RNA 提取方法：共线性与敏感性 ----------------
raw_gse39 <- file.path(PATH$geo, "GSE39582", "GSE39582_series_matrix.txt.gz")
if (file.exists(raw_gse39)) {
  lines <- readLines(gzfile(raw_gse39))
  acc <- gsub('"', '', strsplit(grep("^!Sample_geo_accession", lines, value = TRUE)[1], "\t")[[1]][-1])
  ex_line <- grep("^!Sample_characteristics_ch1.*rna.extraction.method:", lines, value = TRUE)[1]
  ex_val <- gsub('"', '', strsplit(ex_line, "\t")[[1]][-1])
  ext <- data.frame(sample = acc, extraction = sub("^rna\\.extraction\\.method:\\s*", "", ex_val),
                    stringsAsFactors = FALSE)
  gq <- g_q[g_q$dataset == "discovery", ]
  gq <- merge(gq, ext, by = "sample", all.x = TRUE)
  gq$N <- factor(gq$n_status, levels = c("N0", "N+"))
  gq$T <- droplevels(factor(gq$t_stage))
  gq$MMR <- droplevels(factor(gq$mmr_bin))
  tb <- as.data.frame(table(gq$extraction, gq$n_status, useNA = "ifany"))
  names(tb) <- c("extraction", "n_status", "n")
  fwrite(tb, file.path(PATH$results, "extraction_batch.csv"))
  print(tb)
  chi <- suppressWarnings(chisq.test(table(gq$extraction, gq$n_status)))
  cat("extraction x N chi-square p:", format.pval(chi$p.value), "\n")

  # 敏感性：在发现集 limma 设计中加入提取方法（与主模型同一完整病例集）
  cc <- complete.cases(gq[, c("N", "T", "MMR", "extraction")])
  gqc <- gq[cc, ]
  exm <- co$gse39582$expr[, gqc$sample, drop = FALSE]
  keep_g <- apply(exm, 1, function(v) sum(!is.na(v)) > 0.5 * ncol(exm))
  exm <- exm[keep_g, , drop = FALSE]
  des <- model.matrix(~ N + T + MMR + extraction, data = gqc)
  fit <- eBayes(lmFit(exm, des))
  tt <- topTable(fit, coef = grep("^N", colnames(des), value = TRUE)[1], number = Inf, sort.by = "P")
  n_sig <- sum(tt$adj.P.Val < 0.05 & abs(tt$logFC) >= 0.5)
  top100 <- rownames(tt)[seq_len(min(100, nrow(tt)))]
  overlap <- length(intersect(top100, c(up, dn)))
  sens <- data.frame(n_genes_tested = nrow(tt), n_sig_full = n_sig,
                     top100_overlap_with_frozen = overlap,
                     min_adjP = min(tt$adj.P.Val))
  fwrite(sens, file.path(PATH$results, "extraction_sensitivity.csv"))
  print(sens)
  chi_p_txt <- format.pval(chi$p.value)
} else {
  cat("Raw GSE39582 series matrix not present locally; retaining verified extraction_batch.csv & extraction_sensitivity.csv\n")
  eb_old <- fread(file.path(PATH$results, "extraction_batch.csv"))
  es_old <- fread(file.path(PATH$results, "extraction_sensitivity.csv"))
  n_sig <- es_old$n_sig_full[1]; overlap <- es_old$top100_overlap_with_frozen[1]
  eb_mat <- xtabs(n ~ extraction + n_status, data = eb_old)
  chi_p_txt <- format.pval(suppressWarnings(chisq.test(eb_mat)$p.value))
}
cat("C 完成：提取方法共线性与敏感性\n")

# ---------------- D. 外部队列完整病例的缺失结构 ----------------
na_tab <- function(d, vars, cohort) {
  data.frame(cohort = cohort, variable = vars,
             n_total = nrow(d), n_missing = sapply(vars, function(v) sum(is.na(d[[v]]))),
             row.names = NULL)
}
mt <- rbind(
  na_tab(tc_q, c("t_stage", "age", "gender", "tissue_or_organ_of_origin", "stromal", "immune", "os_time", "os_event"), "TCGA"),
  na_tab(p41_q, c("t_stage", "msi_bin", "stromal", "immune", "recur_event", "rec_time"), "GSE41258"))
fwrite(mt, file.path(PATH$results, "external_missingness.csv"))
print(mt)
cat("D 完成：外部队列缺失结构\n")

# ---------------- E. 审核补充：旧稳健性文件标注、score×T 交互、剔除链 ----------------
# E1 旧版（全模型）零分布文件加 model 标签，避免与主结论模型混淆
for (f in c("robust_permutation.csv", "robust_random_genesets.csv")) {
  pth <- file.path(PATH$results, f)
  if (file.exists(pth)) {
    z <- fread(pth)
    if (!"model" %in% names(z)) { z$model <- "full (+T+MMR+CIT+stromal+immune)"; fwrite(z, pth) }
  }
}

# E2 score × T 交互（检验 T3 高 OR 是否来自分层/共线）
set.seed(SEED)
d2 <- dis[complete.cases(dis[, c("N", "T", "MMR", "CIT", "score")]), ]
m_int <- glm(N ~ score * T + MMR + CIT, family = binomial, data = d2)
m_add <- glm(N ~ score + T + MMR + CIT, family = binomial, data = d2)
lrt <- anova(m_add, m_int, test = "LRT")
int_tab <- data.frame(model = c("score + T (additive)", "score x T (interaction)"),
                      df = c(length(coef(m_add)), length(coef(m_int))),
                      AIC = c(AIC(m_add), AIC(m_int)),
                      LRT_P = c(NA, lrt$`Pr(>Chi)`[2]))
fwrite(int_tab, file.path(PATH$results, "interaction_score_T.csv"))
print(int_tab)

# E3 discovery 从入组到预后完整病例的剔除链
chain <- data.frame(
  step = c("analysed (post-QC)", "RFS event recorded", "RFS time > 0",
           "prognosis complete cases (M1 covariates)"),
  n = c(nrow(g_q[g_q$dataset == "discovery", ]),
        sum(g_q$dataset == "discovery" & !is.na(g_q$rfs_event)),
        sum(g_q$dataset == "discovery" & g_q$rfs_time > 0, na.rm = TRUE),
        nrow(subset(g_q, dataset == "discovery" & rfs_time > 0 &
                      complete.cases(g_q[, c("rfs_time", "rfs_event", "stage", "mmr_bin", "cit", "stromal", "immune", "score_ssgsea")])))),
  events = c(sum(g_q$rfs_event == 1 & g_q$dataset == "discovery", na.rm = TRUE),
             sum(g_q$rfs_event == 1 & g_q$dataset == "discovery", na.rm = TRUE),
             sum(g_q$rfs_event == 1 & g_q$dataset == "discovery" & g_q$rfs_time > 0, na.rm = TRUE),
             sum(subset(g_q, dataset == "discovery" & rfs_time > 0 &
                          complete.cases(g_q[, c("rfs_time", "rfs_event", "stage", "mmr_bin", "cit", "stromal", "immune", "score_ssgsea")]))$rfs_event == 1)))
fwrite(chain, file.path(PATH$results, "discovery_attrition.csv"))
print(chain)

summ <- rbind(
  data.frame(item = "cohorts post-QC", value = paste(cohorts$cohort, cohorts$n, collapse = "; ")),
  data.frame(item = "permutation main model", value = sprintf("OR %.2f, P=%.3f", perm_tab$obs_OR, perm_tab$P_empirical)),
  data.frame(item = "random gene sets main model", value = sprintf("OR %.2f, P=%.3f", rand_tab$obs_OR, rand_tab$P_empirical)),
  data.frame(item = "extraction x N chi-square", value = chi_p_txt),
  data.frame(item = "extraction-adjusted limma", value = sprintf("n_sig=%d, top100 overlap=%d", n_sig, overlap)))
fwrite(summ, file.path(PATH$results, "review_fix_summary.csv"))
save_session("11_review_fixes")
cat("done\n")
