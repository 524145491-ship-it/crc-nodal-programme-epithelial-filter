# ============================================================
# 03_program.R  —  S4 淋巴结程序派生（仅 discovery，不使用结局）
# 模型：~ N + T + MMR + CIT + ESTIMATE 间质 + ESTIMATE 免疫 + 化疗
# 阈值（预注册）：FDR<0.05 且 |log2FC|>=0.5；零基因三级预案
# 输出：results/program_genes.csv、results/score_definition.csv、
#       data/processed/scored.rds、results/score_summary.csv
# ============================================================
source("scripts/00_setup.R")
set.seed(SEED)
suppressPackageStartupMessages(library(GSVA))

co <- readRDS(file.path(PATH$processed, "cohorts_scored.rds"))
g <- co$gse39582
ph <- g$pheno
# 只用非离群样本
ph$keep <- !is.na(ph$qc_outlier) & !ph$qc_outlier
dis <- ph$dataset == "discovery" & ph$keep

dat <- g$expr[, ph$sample[dis], drop = FALSE]
pd  <- ph[dis, ]
# 去掉零方差基因
v <- apply(dat, 1, var, na.rm = TRUE)
dat <- dat[is.finite(v) & v > 0, , drop = FALSE]

pd$N   <- factor(pd$n_status, levels = c("N0", "N+"))
pd$T   <- droplevels(factor(pd$t_stage))
pd$MMR <- droplevels(factor(pd$mmr_bin))
pd$CIT <- droplevels(factor(pd$cit))
pd$CHT <- factor(ifelse(pd$chemo == "Y", "Y", ifelse(pd$chemo == "N", "N", NA)),
                 levels = c("N", "Y"))
pd$STROMA <- as.numeric(scale(pd$stromal))
pd$IMMUNE <- as.numeric(scale(pd$immune))

ok <- complete.cases(pd[, c("N", "T", "MMR", "CIT", "CHT", "STROMA", "IMMUNE")])
dat <- dat[, ok, drop = FALSE]; pd <- pd[ok, ]
cat("discovery used:", ncol(dat), " N0/N+:", sum(pd$N == "N0"), "/", sum(pd$N == "N+"), "\n")
cat("CIT x N:\n"); print(table(pd$CIT, pd$N))

design <- model.matrix(~ N + T + MMR + CIT + STROMA + IMMUNE + CHT, data = pd)
fit <- lmFit(dat, design)
fit <- eBayes(fit)
tt <- topTable(fit, coef = "NN+", number = Inf, sort.by = "P")
tt$gene <- rownames(tt)
min_adjP_all <- min(tt$adj.P.Val, na.rm = TRUE)
n_fdr_all <- sum(tt$adj.P.Val < 0.05, na.rm = TRUE)
# 全基因差异表体量大（>2 万行），以 RDS 存 data/processed；results/ 另存前 2000 个便于查阅
saveRDS(tt, file.path(PATH$processed, "program_genes_full.rds"))
fwrite(head(tt[order(tt$P.Value), ], 2000), file.path(PATH$results, "program_genes_top2000.csv"))

pick_genes <- function(tt, fdr, lfc) {
  tt$gene[tt$adj.P.Val < fdr & abs(tt$logFC) >= lfc]
}
g1 <- pick_genes(tt, 0.05, 0.5)
tier <- 1
n_tier1 <- length(g1)
if (length(g1) < 20) {
  g1 <- pick_genes(tt, 0.10, 0.5); tier <- 2
  n_tier2 <- length(g1)
}
if (length(g1) < 20) {
  # 预案第 3 级：仅 T + MMR 校正模型的 top 100 基因
  des2 <- model.matrix(~ N + T + MMR, data = pd)
  fit2 <- eBayes(lmFit(dat, des2))
  tt2 <- topTable(fit2, coef = "NN+", number = 100, sort.by = "P")
  tt2$gene <- rownames(tt2)
  tt <- cbind(tt[match(tt2$gene, tt$gene), c("gene", "logFC", "AveExpr", "t", "P.Value", "adj.P.Val", "B")],
              t_tmmr = tt2$t, P_tmmr = tt2$P.Value)
  g1 <- tt2$gene; tier <- 3
}
cat("tier:", tier, " genes:", length(g1), " up:", sum(tt$logFC[match(g1, tt$gene)] > 0),
    " down:", sum(tt$logFC[match(g1, tt$gene)] < 0), "\n")
cat("full-model genes FDR<0.05:", n_tier1,
    " FDR<0.10 & |log2FC|>=0.5:", if (exists("n_tier2")) n_tier2 else NA, "\n")

tt_sel <- tt[match(g1, tt$gene), ]
tt_sel$direction <- ifelse(tt_sel$logFC > 0, "up_in_Npos", "down_in_Npos")
tt_sel$tier <- tier
keep_cols <- intersect(c("gene", "logFC", "AveExpr", "t", "P.Value", "adj.P.Val", "B",
                         "t_tmmr", "P_tmmr", "direction", "tier"), names(tt_sel))
fwrite(tt_sel[, keep_cols], file.path(PATH$results, "program_genes.csv"))

up <- tt_sel$gene[tt_sel$direction == "up_in_Npos"]
dn <- tt_sel$gene[tt_sel$direction == "down_in_Npos"]

# ---- 双向 GSVA/ssGSEA 评分 ----------------------------------
score_one <- function(expr, tag) {
  e <- expr
  sets <- list(UP = intersect(up, rownames(e)), DOWN = intersect(dn, rownames(e)))
  sets <- sets[lengths(sets) > 0]
  if (length(sets) == 0) return(NULL)
  gpar <- GSVA::ssgseaParam(e, sets, normalize = TRUE, verbose = FALSE)
  s <- as.matrix(GSVA::gsva(gpar, verbose = FALSE))
  z <- t(scale(t(s)))
  score <- if ("UP" %in% rownames(z) && "DOWN" %in% rownames(z)) {
    z["UP", ] - z["DOWN", ]
  } else if ("UP" %in% rownames(z)) z["UP", ] else -z["DOWN", ]
  score <- as.numeric(score)
  # 加权 z 评分的稳健性版本（按样本取基因均值）
  zu <- if (length(sets$UP)) rowMeans(scale(t(e[sets$UP, , drop = FALSE]))) else rep(0, ncol(e))
  zd <- if (length(sets$DOWN)) rowMeans(scale(t(e[sets$DOWN, , drop = FALSE]))) else rep(0, ncol(e))
  data.frame(sample = colnames(e), cohort = tag,
             score_ssgsea = as.numeric(scale(score)),
             score_zmean = as.numeric(scale(zu - zd)),
             n_up_used = length(sets$UP), n_down_used = length(sets$DOWN),
             stringsAsFactors = FALSE)
}

sc <- list()
for (nm in names(co)) {
  x <- co[[nm]]
  s <- score_one(x$expr, nm)
  if (!is.null(s)) sc[[nm]] <- s
}
sc <- rbindlist(sc)
fwrite(sc, file.path(PATH$results, "score_summary.csv"))

# 合并回 pheno
for (nm in names(co)) {
  x <- co[[nm]]
  m <- match(x$pheno$sample, sc$sample[sc$cohort == nm])
  x$pheno$score_ssgsea <- sc$score_ssgsea[sc$cohort == nm][m]
  x$pheno$score_zmean  <- sc$score_zmean[sc$cohort == nm][m]
  co[[nm]] <- x
}
saveRDS(co, file.path(PATH$processed, "scored.rds"))

# 评分定义（冻结）
fwrite(data.frame(gene = c(up, dn),
                  direction = c(rep("up_in_Npos", length(up)), rep("down_in_Npos", length(dn))),
                  logFC = tt_sel$logFC[match(c(up, dn), tt_sel$gene)],
                  adj.P.Val = tt_sel$adj.P.Val[match(c(up, dn), tt_sel$gene)],
                  tier = tier),
       file.path(PATH$results, "score_definition.csv"))

# 程序派生摘要（供正文与结论台账引用）
fwrite(data.frame(tier = tier, n_tier1 = n_tier1,
                  n_tier2 = if (exists("n_tier2")) n_tier2 else NA_integer_,
                  n_selected = length(g1), n_up = length(up), n_down = length(dn),
                  min_adjP_full = min_adjP_all,
                  n_FDR005 = n_fdr_all),
       file.path(PATH$results, "program_summary.csv"))

cat("score by cohort:\n")
print(aggregate(cbind(score_ssgsea, n_up_used, n_down_used) ~ cohort, data = sc,
                FUN = function(z) round(mean(z), 3)))
cat("n per cohort:\n"); print(table(sc$cohort))
save_session("03_program")
cat("done\n")
