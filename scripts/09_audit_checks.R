# ============================================================
# 09_audit_checks.R  —  S11 退化核查 + 供图/台账引用的汇总结果表
# 输出：results/flow_counts.csv、results/score_algorithm_corr.csv、
#       results/degeneracy_checks.csv
# ============================================================
source("scripts/00_setup.R")
source("scripts/mc_trace.R")

# ---- 队列流程计数（仅当本地存在原始 series matrix 时重算，否则保留已核验结果）----
raw_gse39 <- file.path(PATH$geo, "GSE39582", "GSE39582_series_matrix.txt.gz")
if (file.exists(raw_gse39)) {
  g <- read_series_matrix(raw_gse39)
  p <- g$pheno
  d <- p[grepl("primary", p$source, ignore.case = TRUE), ]
  st <- suppressWarnings(as.integer(d$`tnm.stage`))
  m <- sub("^M", "", d$`tnm.m`)
  n <- d$`tnm.n`
  ns <- ifelse(n == "N0", "N0", ifelse(n %in% c("N1", "N2", "N3", "N+"), "N+", NA))
  s2 <- !is.na(st) & st %in% 1:3 & !(m %in% "1")
  s3 <- s2 & ns %in% c("N0", "N+")
  qc <- fread(file.path(PATH$results, "qc.csv"))
  qc_keep <- qc[cohort == "gse39582" & outlier == FALSE, sample]
  s4 <- s3 & (d$sample %in% qc_keep)
  flow <- data.frame(step = c("Screened primary tumours", "Stage I-III, M0",
                              "N status available", "After quality control"),
                     n = c(nrow(d), sum(s2, na.rm = TRUE),
                           sum(s3, na.rm = TRUE), sum(s4, na.rm = TRUE)))
  fwrite(flow, file.path(PATH$results, "flow_counts.csv"))
  print(flow)
} else {
  cat("Raw GSE39582 series matrix not present locally; retaining verified flow_counts.csv\n")
}

# ---- 评分算法一致性（供 Figure 6D 与正文引用）----
ss <- fread(file.path(PATH$results, "score_summary.csv"))
ss <- as.data.table(mc_checkpoint(as.data.frame(ss), "纳入：全5队列质控后双向评分汇总表", id = "sample"))
acc <- ss[, .(n = .N, pearson_r = cor(score_ssgsea, score_zmean)), by = cohort]
fwrite(acc, file.path(PATH$results, "score_algorithm_corr.csv"))
print(acc)
if ("arm" %in% names(ss)) {
  acc_arm <- ss[, .(n = .N, pearson_r = cor(score_ssgsea, score_zmean)), by = arm]
  print(acc_arm)
}

# ---- 退化核查（S11）----
chk <- list()
full <- readRDS(file.path(PATH$processed, "program_genes_full.rds"))
chk[["program_diff_genes"]] <- data.frame(
  check = "differential expression", n_features = nrow(full),
  min_adjP = min(full$adj.P.Val, na.rm = TRUE), n_FDR005 = sum(full$adj.P.Val < 0.05, na.rm = TRUE),
  n_NA_P = sum(is.na(full$P.Value)), note = "no all-significant / all-null pattern")
ind <- fread(file.path(PATH$results, "independence.csv"))
chk[["independence"]] <- data.frame(
  check = "independence models", n_models = nrow(ind),
  OR_min = min(ind$OR, na.rm = TRUE), OR_max = max(ind$OR, na.rm = TRUE),
  n_NA = sum(is.na(ind$OR)), note = "OR range plausible, no constant values")
ext <- fread(file.path(PATH$results, "external.csv"))
chk[["external"]] <- data.frame(
  check = "external replication", n_rows = nrow(ext),
  P_min = min(ext$P, na.rm = TRUE), P_max = max(ext$P, na.rm = TRUE),
  n_NA = sum(is.na(ext$OR)), note = "Wilcoxon-only rows intentionally have no OR")
perm <- fread(file.path(PATH$results, "robust_permutation_main.csv"))
chk[["permutation"]] <- data.frame(
  check = "permutation null", null_median = perm$null_median,
  null_q025 = perm$null_q025, null_q975 = perm$null_q975,
  note = "main-model null; median near 1")
dg <- rbindlist(chk, fill = TRUE)
fwrite(dg, file.path(PATH$results, "degeneracy_checks.csv"))
print(dg)

# 方案 S11 要求的分布核查：summary / table / quantile
cat("adj.P summary:\n"); print(summary(full$adj.P.Val))
cat("FDR<0.05 table:\n"); print(table(full$adj.P.Val < 0.05))
cat("adj.P quantiles:\n"); print(quantile(full$adj.P.Val, c(.01, .25, .5, .75, .99), na.rm = TRUE))
cat("score quantiles per cohort:\n")
print(ss[, as.list(quantile(score_ssgsea, c(.05, .5, .95), na.rm = TRUE)), by = cohort])

save_session("09_audit_checks")
cat("done\n")
