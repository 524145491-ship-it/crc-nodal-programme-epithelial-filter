# 12_prognosis_lrt.R
# Refit the two nested Cox models used in S8 and take the nested likelihood
# ratio test directly from anova(). This matches the model specification in
# 05_prognosis_external.R (QC-passed discovery tumours, z-scored score and
# stromal/immune scores within GSE39582, complete cases with rfs_time > 0).

suppressPackageStartupMessages({ library(survival) })
source("scripts/00_setup.R")

co <- readRDS(file.path(PATH$processed, "scored.rds"))
p <- co$gse39582$pheno
p <- p[!is.na(p$qc_outlier) & !p$qc_outlier, ]
p$STAGE <- factor(p$stage)
p$MMR <- droplevels(factor(p$mmr_bin))
p$CIT <- droplevels(factor(p$cit))
p$STROMA <- as.numeric(scale(p$stromal))
p$IMMUNE <- as.numeric(scale(p$immune))
p$score <- as.numeric(scale(p$score_ssgsea))

dis <- p[p$dataset == "discovery", ]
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
