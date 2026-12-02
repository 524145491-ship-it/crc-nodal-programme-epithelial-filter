# 12_prognosis_lrt.R
# Refit the two nested Cox models used in S8 and take the nested likelihood
# ratio test directly from anova(). This matches the model specification in
# 05_prognosis_external.R (QC-passed discovery tumours, z-scored score and
# stromal/immune scores within GSE39582, complete cases with rfs_time > 0).

suppressPackageStartupMessages({ library(survival) })
source("scripts/00_setup.R")
source("scripts/mc_trace.R")

co <- readRDS(file.path(PATH$processed, "scored.rds"))
master_df <- rbindlist(lapply(names(co), function(nm) {
  d <- as.data.table(co[[nm]]$pheno)[!is.na(qc_outlier) & qc_outlier == FALSE, .(sample)]
  d[, cohort := nm]
  d
}))
master_df <- mc_checkpoint(as.data.frame(master_df), "纳入：全5队列质控后主样本表", id = "sample")
p <- co$gse39582$pheno
p <- p[!is.na(p$qc_outlier) & !p$qc_outlier, ]
dis <- p[p$dataset == "discovery", ]
dis <- mc_checkpoint(dis, "纳入：GSE39582 discovery 独立分析臂（RFS 嵌套 LRT）", id = "sample", side = TRUE)
dis$STAGE <- factor(dis$stage)
dis$MMR <- droplevels(factor(dis$mmr_bin))
dis$CIT <- droplevels(factor(dis$cit))
dis$STROMA <- as.numeric(scale(dis$stromal))
dis$IMMUNE <- as.numeric(scale(dis$immune))
dis$score <- as.numeric(scale(dis$score_ssgsea))
d0 <- dis[complete.cases(dis[, c("rfs_time", "rfs_event", "STAGE", "MMR", "CIT", "STROMA", "IMMUNE", "score")]) &
          dis$rfs_time > 0, ]

resp <- "Surv(rfs_time, rfs_event)"
M0 <- coxph(reformulate(c("STAGE", "MMR", "CIT", "STROMA", "IMMUNE"), response = resp), data = d0)
M1 <- coxph(reformulate(c("STAGE", "MMR", "CIT", "STROMA", "IMMUNE", "score"), response = resp), data = d0)

an <- anova(M0, M1)
out <- data.frame(
  comparison = "M0 baseline vs M1 +score",
  df = an$Df[2],
  chisq = an$Chisq[2],
  P = an$`Pr(>|Chi|)`[2],
  dAIC = AIC(M1) - AIC(M0),
  Cindex_M0 = concordance(M0)$concordance,
  Cindex_M1 = concordance(M1)$concordance,
  n = nrow(d0),
  events = sum(d0$rfs_event == 1)
)
write.csv(out, "results/prognosis_lrt.csv", row.names = FALSE)
print(out)
