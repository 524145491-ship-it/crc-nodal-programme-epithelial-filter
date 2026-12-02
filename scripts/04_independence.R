# ============================================================
# 04_independence.R  —  S5 独立性、S6 CIT 内分层、S7 T3 分层
# 输出：results/independence.csv、results/within_cit.csv、
#       results/t3_stratum.csv、results/model_fit.csv
# ============================================================
source("scripts/00_setup.R")
source("scripts/mc_trace.R")
set.seed(SEED)
suppressPackageStartupMessages(library(logistf))

co <- readRDS(file.path(PATH$processed, "scored.rds"))
master_df <- rbindlist(lapply(names(co), function(nm) {
  d <- as.data.table(co[[nm]]$pheno)[!is.na(qc_outlier) & qc_outlier == FALSE, .(sample)]
  d[, cohort := nm]
  d
}))
master_df <- mc_checkpoint(as.data.frame(master_df), "纳入：全5队列质控后主样本表", id = "sample")
prep_arm <- function(p) {
  p <- p[!is.na(p$qc_outlier) & !p$qc_outlier, , drop = FALSE]
  p$N   <- factor(p$n_status, levels = c("N0", "N+"))
  p$T   <- droplevels(factor(p$t_stage))
  p$MMR <- droplevels(factor(p$mmr_bin))
  p$CIT <- droplevels(factor(p$cit))
  p$CHT <- factor(ifelse(p$chemo == "Y", "Y", ifelse(p$chemo == "N", "N", NA)), levels = c("N", "Y"))
  p$STROMA <- as.numeric(scale(p$stromal))
  p$IMMUNE <- as.numeric(scale(p$immune))
  p$score <- as.numeric(scale(p$score_ssgsea))
  p
}
g <- co$gse39582
pg_ok <- g$pheno[!is.na(g$pheno$qc_outlier) & !g$pheno$qc_outlier, , drop = FALSE]
pg_ok <- mc_checkpoint(pg_ok, "纳入：GSE39582 质控后样本", id = "sample")
dis <- prep_arm(pg_ok[pg_ok$dataset == "discovery", , drop = FALSE])
val <- prep_arm(pg_ok[pg_ok$dataset == "validation", , drop = FALSE])
dis <- mc_checkpoint(dis, "纳入：GSE39582 discovery 独立分析臂", id = "sample", side = TRUE)
val <- mc_checkpoint(val, "纳入：GSE39582 validation 独立分析臂", id = "sample", side = TRUE)

mc_fit <- function(f, d, tag) {
  d <- d[complete.cases(d[, all.vars(f)]), ]
  m <- tryCatch(glm(f, family = binomial, data = d), error = function(e) NULL)
  if (is.null(m)) return(NULL)
  cf <- summary(m)$coefficients
  if (!"score" %in% rownames(cf)) return(NULL)
  b <- cf["score", "Estimate"]; se <- cf["score", "Std. Error"]
  ll <- as.numeric(logLik(m)); ll0 <- as.numeric(logLik(update(m, . ~ 1)))
  data.frame(model = tag, n = nrow(d), n0 = sum(d$N == "N0"), n_pos = sum(d$N == "N+"),
             OR = exp(b), lower = exp(b - 1.96 * se), upper = exp(b + 1.96 * se),
             P = cf["score", "Pr(>|z|)"], AIC = AIC(m),
             mcFadden = 1 - ll / ll0, stringsAsFactors = FALSE)
}

steps <- list(
  "1 unadjusted"                 = N ~ score,
  "2 +T"                          = N ~ score + T,
  "3 +T+MMR"                      = N ~ score + T + MMR,
  "4 +T+MMR+CIT"                  = N ~ score + T + MMR + CIT,
  "5 +T+MMR+CIT+stromal+immune"   = N ~ score + T + MMR + CIT + STROMA + IMMUNE,
  "6 +chemotherapy (full)"        = N ~ score + T + MMR + CIT + STROMA + IMMUNE + CHT)
ind <- rbindlist(lapply(names(steps), function(k) cbind(set = "discovery", mc_fit(steps[[k]], dis, k))))
ind_v <- rbindlist(lapply(names(steps)[c(1, 2, 3)], function(k) cbind(set = "validation", mc_fit(steps[[k]], val, k))))
ind <- rbind(ind, ind_v)
fwrite(ind, file.path(PATH$results, "independence.csv"))
print(ind)

# 完整模型系数（供审计）
dfull <- dis[complete.cases(dis[, all.vars(steps[[6]])]), ]
mfull <- glm(steps[[6]], family = binomial, data = dfull)
fwrite(data.frame(term = rownames(summary(mfull)$coefficients),
                  summary(mfull)$coefficients, check.names = FALSE),
       file.path(PATH$results, "model_fit.csv"))

# 共线性诊断：评分与间质/免疫/CIT 的相关、完整模型 VIF
cor_tab <- data.frame(
  variable = c("ESTIMATE stromal", "ESTIMATE immune", "CIT C4 (indicator)", "T stage (ordinal)"),
  pearson_r = c(cor(dfull$score, dfull$stromal),
                cor(dfull$score, dfull$immune),
                cor(dfull$score, as.integer(dfull$CIT == "C4")),
                cor(dfull$score, as.integer(dfull$T))))
fwrite(cor_tab, file.path(PATH$results, "score_microenv_corr.csv"))
print(cor_tab)

# 各队列/分析臂口径下的评分与 ESTIMATE 间质相关性留痕（区分完整病例 n=336、发现集 n=365、验证集 n=107 与合并 472）
cor_cohorts <- data.frame(
  scope = c("GSE39582 discovery complete-case (n=336)", "GSE39582 discovery post-QC (n=365)",
            "GSE39582 validation post-QC (n=107)", "GSE39582 pooled post-QC raw ssGSEA (n=472)"),
  n = c(nrow(dfull), nrow(dis), nrow(val), nrow(pg_ok)),
  pearson_r_stromal = c(cor(dfull$score, dfull$stromal),
                        cor(dis$score, dis$stromal),
                        cor(val$score, val$stromal),
                        cor(pg_ok$score_ssgsea, pg_ok$stromal))
)
fwrite(cor_cohorts, file.path(PATH$results, "score_microenv_corr_cohorts.csv"))
print(cor_cohorts)
if (requireNamespace("car", quietly = TRUE)) {
  vf <- car::vif(mfull)
  if (is.matrix(vf)) vf <- vf[, 1]
  fwrite(data.frame(term = names(vf), VIF = as.numeric(vf)),
         file.path(PATH$results, "vif.csv"))
  print(vf)
}

# ---- S6 CIT 内分层 ------------------------------------------
res <- list()
for (cc in levels(dis$CIT)) {
  d <- dis[dis$CIT == cc, ]
  d$N <- droplevels(d$N)
  if (nlevels(d$N) < 2) next
  w <- tryCatch(wilcox.test(score ~ N, data = d), error = function(e) NULL)
  med <- tapply(d$score, d$N, median, na.rm = TRUE)
  out <- data.frame(set = "discovery", CIT = cc, n = nrow(d),
                    n0 = sum(d$N == "N0"), npos = sum(d$N == "N+"),
                    median_N0 = med[["N0"]], median_Npos = med[["N+"]],
                    wilcox_P = if (is.null(w)) NA else w$p.value,
                    OR_adj = NA, lower = NA, upper = NA, P_adj = NA,
                    method_note = "not fitted", stringsAsFactors = FALSE)
  if (sum(d$N == "N0") >= 10 && sum(d$N == "N+") >= 10) {
    # 先核验完整病例中 MMR 与 T 是否具备至少 2 个有效水平；单一水平协变量自动剔除
    dd_mmr <- d[complete.cases(d[, c("N", "score", "T", "MMR")]), ]
    dd_mmr$MMR <- droplevels(dd_mmr$MMR)
    dd_mmr$T <- droplevels(dd_mmr$T)
    use_mmr <- nlevels(dd_mmr$MMR) >= 2
    if (use_mmr) {
      dd <- dd_mmr
      covs <- c("score", "T")
      if (nlevels(dd$T) < 2) covs <- "score"
      covs <- c(covs, "MMR")
      fa <- reformulate(covs, response = "N")
      note_prefix <- "glm(N ~ score + T + MMR)"
    } else {
      dd <- d[complete.cases(d[, c("N", "score", "T")]), ]
      dd$T <- droplevels(dd$T)
      covs <- if (nlevels(dd$T) >= 2) c("score", "T") else "score"
      fa <- reformulate(covs, response = "N")
      note_prefix <- sprintf("pMMR-only (MMR dropped); %s", paste("N ~", paste(covs, collapse = " + ")))
    }
    sep_flag <- FALSE
    mm <- tryCatch(
      withCallingHandlers(
        glm(fa, family = binomial, data = dd),
        warning = function(w) {
          if (grepl("fitted probabilities numerically 0 or 1|did not converge", conditionMessage(w))) sep_flag <<- TRUE
          invokeRestart("muffleWarning")
        }
      ),
      error = function(e) NULL
    )
    if (!is.null(mm)) {
      cf <- summary(mm)$coefficients
      if (any(abs(cf[, "Estimate"]) > 10) || any(cf[, "Std. Error"] > 20)) sep_flag <- TRUE
    }
    if (sep_flag || is.null(mm)) {
      # 完全分离时按方案 S5/S6 预设改用 Firth 惩罚回归
      dd$N_num <- ifelse(dd$N == "N+", 1L, 0L)
      fa_f <- reformulate(covs, response = "N_num")
      mf <- tryCatch(logistf::logistf(fa_f, data = dd), error = function(e) NULL)
      if (!is.null(mf) && "score" %in% names(mf$coefficients)) {
        idx <- which(names(mf$coefficients) == "score")
        out$OR_adj <- exp(mf$coefficients[idx])
        out$lower  <- exp(mf$ci.lower[idx])
        out$upper  <- exp(mf$ci.upper[idx])
        out$P_adj  <- mf$prob[idx]
        out$method_note <- paste0("Firth penalized; ", note_prefix)
      }
    } else {
      cf <- summary(mm)$coefficients
      if ("score" %in% rownames(cf)) {
        b <- cf["score", "Estimate"]; se <- cf["score", "Std. Error"]
        out$OR_adj <- exp(b); out$lower <- exp(b - 1.96 * se); out$upper <- exp(b + 1.96 * se)
        out$P_adj <- cf["score", "Pr(>|z|)"]
        out$method_note <- note_prefix
      }
    }
  }
  res[[cc]] <- out
}
wc <- rbindlist(res)
# 多重比较：6 个 CIT 亚型作为一个检验族做 BH 校正（方案 S6）
wc$wilcox_BH <- p.adjust(wc$wilcox_P, method = "BH")
wc$P_adj_BH  <- p.adjust(wc$P_adj, method = "BH")
fwrite(wc, file.path(PATH$results, "within_cit.csv"))
print(wc)

# ---- S7 T3 内分层 -------------------------------------------
t3 <- dis[dis$t_stage == "3", ]
t3res <- rbind(
  cbind(set = "T3", mc_fit(N ~ score, t3, "T3 unadjusted")),
  cbind(set = "T3", mc_fit(N ~ score + MMR, t3, "T3 +MMR")),
  cbind(set = "T3", mc_fit(N ~ score + MMR + CIT, t3, "T3 +MMR+CIT")),
  cbind(set = "T3", mc_fit(N ~ score + MMR + CIT + STROMA + IMMUNE, t3, "T3 +MMR+CIT+stromal+immune")))
# 4 个 T3 层模型作为一个检验族做 BH 校正（方案 S7）
t3res$P_BH <- p.adjust(t3res$P, method = "BH")
fwrite(t3res, file.path(PATH$results, "t3_stratum.csv"))
print(t3res)

# 描述：T 各层 N0/N+ 评分中位数
tdesc <- aggregate(score ~ t_stage + N, data = dis, FUN = median)
print(tdesc)
fwrite(tdesc, file.path(PATH$results, "score_by_T.csv"))

save_session("04_independence")
cat("done\n")
