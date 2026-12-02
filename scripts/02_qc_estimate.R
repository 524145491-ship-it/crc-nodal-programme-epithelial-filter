# ============================================================
# 02_qc_estimate.R  —  S2 质量评估与批次 + S3a 微环境评分
# 输出：data/processed/cohorts_scored.rds
#       results/qc.csv、results/estimate_scores.csv、figures/figS1_qc.png
# 说明：本环境 CMSclassifier（GitHub）与 CMScaller（Bioc 3.23 已下架）均不可安装，
#       外部队列不做 CMS 重算，改以 MMR/MSI、T 分期、ESTIMATE 间质/免疫校正；
#       该偏离已写入 scripts/analysis_audit.md。MCPcounter 亦不可用，微环境只用 ESTIMATE。
# ============================================================
source("scripts/00_setup.R")
source("scripts/mc_figure.R")
set.seed(SEED)
data("SI_geneset", package = "estimate")   # estimateScore 依赖全局同名对象

run_estimate <- function(expr, platform, tag) {
  gct <- tempfile(fileext = ".gct")
  con <- file(gct, "w")
  writeLines(c("#1.2", paste(nrow(expr), ncol(expr))), con)
  writeLines(paste(c("NAME", "Description", colnames(expr)), collapse = "\t"), con)
  desc <- rep("na", nrow(expr))
  writeLines(apply(cbind(rownames(expr), desc, expr), 1, paste, collapse = "\t"), con)
  close(con)
  out <- tempfile(fileext = ".gct")
  capture.output(estimate::estimateScore(gct, out, platform = platform))
  res <- read.delim(out, skip = 2, row.names = 1, check.names = FALSE)
  res <- res[, -(1), drop = FALSE]              # 去掉 Description 列
  stopifnot(ncol(res) == ncol(expr))            # 输出列顺序与输入一致
  sc <- data.frame(sample = colnames(expr),
                   stromal = as.numeric(res["StromalScore", ]),
                   immune  = as.numeric(res["ImmuneScore", ]),
                   estimate = as.numeric(res["ESTIMATEScore", ]),
                   stringsAsFactors = FALSE)
  sc$cohort <- tag
  sc
}

qc_one <- function(expr, pheno, tag) {
  # 去掉零方差行
  v <- apply(expr, 1, var, na.rm = TRUE)
  e <- expr[is.finite(v) & v > 0, , drop = FALSE]
  pca <- prcomp(t(e), scale. = TRUE, center = TRUE)
  pc1 <- pca$x[, 1]
  z <- as.numeric(scale(pc1))
  # 样本间中位相关
  cm <- cor(e, use = "pairwise.complete.obs", method = "pearson")
  medcor <- apply(cm, 2, median, na.rm = TRUE)
  data.frame(sample = colnames(expr), cohort = tag,
             PC1 = pc1, PC1_z = z, median_cor = medcor,
             outlier = abs(z) > 3 | medcor < 0.85,
             stringsAsFactors = FALSE)
}

cohorts <- list(
  gse39582 = readRDS(file.path(PATH$processed, "gse39582.rds")),
  gse41258 = readRDS(file.path(PATH$processed, "gse41258.rds")),
  gse14333 = readRDS(file.path(PATH$processed, "gse14333.rds")),
  gse17536 = readRDS(file.path(PATH$processed, "gse17536.rds")),
  tcga     = readRDS(file.path(PATH$processed, "tcga.rds"))
)

qc_all <- list(); est_all <- list()
for (nm in names(cohorts)) {
  cat("==", nm, "==\n")
  x <- cohorts[[nm]]
  cat("expr range:", round(range(x$expr, na.rm = TRUE), 2), "\n")
  q <- qc_one(x$expr, x$pheno, nm)
  qc_all[[nm]] <- q
  cat("outliers:", sum(q$outlier), "/", nrow(q), "\n")
  plat <- if (nm == "tcga") "illumina" else "affymetrix"
  est_all[[nm]] <- run_estimate(x$expr, plat, nm)
}
qc <- rbindlist(qc_all); est <- rbindlist(est_all)
fwrite(qc, file.path(PATH$results, "qc.csv"))
fwrite(est, file.path(PATH$results, "estimate_scores.csv"))

# 把 ESTIMATE 并入各队列 pheno，并标记离群
for (nm in names(cohorts)) {
  x <- cohorts[[nm]]
  m <- match(x$pheno$sample, est$sample[est$cohort == nm])
  x$pheno$stromal  <- est$stromal[est$cohort == nm][m]
  x$pheno$immune   <- est$immune[est$cohort == nm][m]
  x$pheno$estimate <- est$estimate[est$cohort == nm][m]
  q <- qc[qc$cohort == nm, ]
  x$pheno$qc_outlier <- q$outlier[match(x$pheno$sample, q$sample)]
  cohorts[[nm]] <- x
}
saveRDS(cohorts, file.path(PATH$processed, "cohorts_scored.rds"))

# 批次/技术因素与 N 的关联（GSE39582 提取方法）
g <- read_series_matrix(file.path(PATH$geo, "GSE39582", "GSE39582_series_matrix.txt.gz"))
meth <- g$pheno$`rna.extraction.method`[match(cohorts$gse39582$pheno$sample, g$pheno$sample)]
cat("extraction method table:\n"); print(table(meth, useNA = "ifany"))
if (length(unique(na.omit(meth))) > 1) {
  cat("N x method:\n"); print(table(meth, cohorts$gse39582$pheno$n_status))
}
cat("PC1 vs N (discovery) t-test p:",
    tryCatch(t.test(PC1 ~ n_status,
                    data = merge(qc[qc$cohort == "GSE39582", ],
                                 cohorts$gse39582$pheno[, c("sample", "n_status")], by = "sample"))$p.value,
             error = function(e) NA), "\n")

# ---- figS1：QC（补充图）----
source("scripts/mc_figure.R")
d <- qc[qc$cohort %in% c("gse39582", "tcga", "gse41258"), ]
d$cohort <- factor(d$cohort, levels = c("gse39582", "tcga", "gse41258"),
                   labels = c("GSE39582", "TCGA", "GSE41258"))
p1 <- ggplot(d, aes(cohort, median_cor, colour = outlier)) +
  geom_boxplot(outlier.shape = NA, width = .6) +
  geom_jitter(width = .12, size = .6, alpha = .5) +
  scale_colour_manual(values = c(`FALSE` = "#384D7A", `TRUE` = "#C4615A"),
                      labels = c("Retained", "Flagged"), name = NULL) +
  labs(x = NULL, y = "Median sample-sample correlation") +
  theme_mc(180)
p2 <- ggplot(d, aes(PC1_z, fill = outlier)) +
  geom_histogram(bins = 40, colour = NA) +
  scale_fill_manual(values = c(`FALSE` = "#384D7A", `TRUE` = "#C4615A"),
                    labels = c("Retained", "Flagged"), name = NULL) +
  labs(x = "First principal component (z)", y = "Samples") +
  theme_mc(180)
p <- mc_compose(p1, p2, design = "AB", width_mm = 180, height_mm = 90)
mc_save(p, file.path(PATH$figures, "figS1_qc.png"), width_mm = 180, height_mm = 90)

print(table(qc$cohort, qc$outlier))
save_session("02_qc_estimate")
cat("done\n")
