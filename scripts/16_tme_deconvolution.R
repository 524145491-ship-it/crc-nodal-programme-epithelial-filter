# ============================================================
# 16_tme_deconvolution.R — U2: Fine-grained cellular TME
# deconvolution (EPIC absolute fractions + xCell 64 cell types),
# cell-type correlations, EPIC-adjusted N+ models & variance blocks
# Plan: plan/upgrade_analysis_plan.md (U2)
# ============================================================
source("scripts/00_setup.R")
source("scripts/mc_trace.R")
set.seed(SEED)

suppressPackageStartupMessages({
  library(data.table)
  library(EPIC)
  library(xCell)
})

co <- readRDS(file.path(PATH$processed, "scored_upgraded.rds"))
master_df <- rbindlist(lapply(names(co), function(nm) {
  d <- as.data.table(co[[nm]]$pheno)[!is.na(qc_outlier) & qc_outlier == FALSE, .(sample)]
  d[, cohort := nm]
  d
}))
master_df <- mc_checkpoint(as.data.frame(master_df), "纳入：读入全5队列质控后统一分型总表", id = "sample")

epic_all <- list()
xcell_all <- list()

for (nm in c("gse39582", "tcga", "gse41258", "gse14333", "gse17536")) {
  p <- co[[nm]]$pheno
  p_ok <- p[!is.na(p$qc_outlier) & !p$qc_outlier, , drop = FALSE]
  p_ok <- mc_checkpoint(p_ok, sprintf("纳入：%s 质控后微环境解卷积队列", nm), id = "sample", side = TRUE)
  expr_ok <- co[[nm]]$expr[, p_ok$sample, drop = FALSE]
  is_rna <- (nm == "tcga")

  # EPIC expects linear (non-log) expression
  lin_mat <- if (is_rna) pmax(2^expr_ok - 1, 0) else 2^expr_ok
  ep <- suppressWarnings(EPIC::EPIC(bulk = lin_mat, reference = "TRef"))
  ep_dt <- as.data.table(ep$cellFractions, keep.rownames = "sample")
  ep_dt[, cohort := nm]
  epic_all[[nm]] <- ep_dt

  # xCell (rank-based ssGSEA + spillover compensation; single-thread for Windows stability)
  xc <- suppressMessages(suppressWarnings(
    xCell::xCellAnalysis(expr_ok, rnaseq = is_rna, parallel.sz = 1)
  ))
  xc_dt <- as.data.table(t(xc), keep.rownames = "sample")
  xc_dt[, cohort := nm]
  xcell_all[[nm]] <- xc_dt
  cat(sprintf("[%s] EPIC (%d samples) & xCell (%d cell types) completed.\n", nm, nrow(ep_dt), nrow(xc)))
}

epic_dt <- rbindlist(epic_all, fill = TRUE)
xcell_dt <- rbindlist(xcell_all, fill = TRUE)
fwrite(epic_dt, file.path(PATH$results, "epic_fractions.csv"))
fwrite(xcell_dt, file.path(PATH$results, "xcell_scores.csv"))

# ---- 1. Correlations between nodal programme score and EPIC + key xCell lineages ----
cor_rows <- list()
xcell_key <- c("Fibroblasts", "Smooth muscle", "Endothelial cells", "mv Endothelial cells",
               "ly Endothelial cells", "Pericytes", "Macrophages", "Macrophages M1",
               "Macrophages M2", "Monocytes", "Epithelial cells", "CD8+ T-cells",
               "CD4+ T-cells", "B-cells", "Tregs", "StromaScore", "ImmuneScore", "MicroenvironmentScore")

for (coh_def in list(
  list(name = "GSE39582 discovery", nm = "gse39582", sub_discovery = TRUE),
  list(name = "TCGA COAD+READ", nm = "tcga", sub_discovery = FALSE),
  list(name = "GSE41258", nm = "gse41258", sub_discovery = FALSE)
)) {
  p <- as.data.table(co[[coh_def$nm]]$pheno)[qc_outlier == FALSE]
  if (coh_def$sub_discovery) p <- p[dataset == "discovery"]
  p[, score := as.numeric(scale(score_ssgsea))]

  ep_c <- merge(p[, .(sample, score)], epic_dt[cohort == coh_def$nm], by = "sample")
  epic_cols <- c("CAFs", "Endothelial", "Macrophages", "Bcells", "CD4_Tcells", "CD8_Tcells", "NKcells", "otherCells")
  for (cc in epic_cols) {
    ct <- cor.test(ep_c$score, ep_c[[cc]], method = "pearson")
    sp <- suppressWarnings(cor.test(ep_c$score, ep_c[[cc]], method = "spearman"))
    cor_rows[[length(cor_rows) + 1]] <- data.table(
      cohort = coh_def$name, method = "EPIC", cell_type = cc, n = nrow(ep_c),
      pearson_r = as.numeric(ct$estimate), pearson_P = ct$p.value,
      spearman_rho = as.numeric(sp$estimate), spearman_P = sp$p.value
    )
  }

  xc_c <- merge(p[, .(sample, score)], xcell_dt[cohort == coh_def$nm], by = "sample")
  for (cc in intersect(xcell_key, colnames(xc_c))) {
    if (sd(xc_c[[cc]], na.rm = TRUE) == 0) next
    ct <- cor.test(xc_c$score, xc_c[[cc]], method = "pearson")
    sp <- suppressWarnings(cor.test(xc_c$score, xc_c[[cc]], method = "spearman"))
    cor_rows[[length(cor_rows) + 1]] <- data.table(
      cohort = coh_def$name, method = "xCell", cell_type = cc, n = nrow(xc_c),
      pearson_r = as.numeric(ct$estimate), pearson_P = ct$p.value,
      spearman_rho = as.numeric(sp$estimate), spearman_P = sp$p.value
    )
  }
}

cor_dt <- rbindlist(cor_rows)
cor_dt[, pearson_BH := p.adjust(pearson_P, method = "BH"), by = .(cohort, method)]
fwrite(cor_dt, file.path(PATH$results, "score_tme_cell_corr.csv"))

# ---- 2. EPIC multi-compartment adjusted N+ logistic models & variance-block decomposition ----
fit_glm_row <- function(f, d, cohort_lab, model_lab) {
  d <- d[complete.cases(d[, all.vars(f)]), , drop = FALSE]
  if (nrow(d) < 30 || length(unique(d$N)) < 2) return(NULL)
  m <- tryCatch(glm(f, family = binomial, data = d), error = function(e) NULL)
  if (is.null(m)) return(NULL)
  cf <- summary(m)$coefficients
  ll <- as.numeric(logLik(m)); ll0 <- as.numeric(logLik(update(m, . ~ 1)))
  has_score <- "score" %in% rownames(cf)
  data.table(
    cohort = cohort_lab, model = model_lab,
    n = nrow(d), n0 = sum(d$N == "N0"), n_pos = sum(d$N == "N+"),
    OR = if (has_score) exp(cf["score", "Estimate"]) else NA_real_,
    lower = if (has_score) exp(cf["score", "Estimate"] - 1.96 * cf["score", "Std. Error"]) else NA_real_,
    upper = if (has_score) exp(cf["score", "Estimate"] + 1.96 * cf["score", "Std. Error"]) else NA_real_,
    P = if (has_score) cf["score", "Pr(>|z|)"] else NA_real_,
    AIC = AIC(m), mcFadden = 1 - ll / ll0
  )
}

prep_epic_df <- function(nm, sub_dis = NULL) {
  p <- as.data.table(co[[nm]]$pheno)[qc_outlier == FALSE]
  if (!is.null(sub_dis)) p <- p[dataset == sub_dis]
  p <- merge(p, epic_dt[cohort == nm, !"cohort"], by = "sample")
  d <- as.data.frame(p)
  d$N <- factor(d$n_status, levels = c("N0", "N+"))
  d$T <- droplevels(factor(d$t_stage))
  d$CMS <- factor(d$cms_call, levels = c("CMS2", "CMS1", "CMS3", "CMS4", "Unclassified"))
  d$CRIS <- factor(d$cris_call, levels = c("CRISC", "CRISA", "CRISB", "CRISD", "CRISE", "Unclassified"))
  d$score <- as.numeric(scale(d$score_ssgsea))
  for (cc in c("CAFs", "Endothelial", "Macrophages", "CD8_Tcells", "CD4_Tcells", "Bcells")) {
    d[[paste0("z_", cc)]] <- as.numeric(scale(d[[cc]]))
  }
  d
}

d39_dis <- prep_epic_df("gse39582", "discovery"); d39_dis$MMR <- droplevels(factor(d39_dis$mmr_bin)); d39_dis$CIT <- droplevels(factor(d39_dis$cit))
d39_val <- prep_epic_df("gse39582", "validation"); d39_val$MMR <- droplevels(factor(d39_val$mmr_bin))
dtc <- prep_epic_df("tcga")
dtc$MSI_ALL <- factor(ifelse(!is.na(dtc$msi_official), dtc$msi_official,
                      ifelse(dtc$msi_pred %in% c("MSI", "MSS"), dtc$msi_pred, NA)), levels = c("MSS", "MSI"))
dtc$AGE <- as.numeric(dtc$age); dtc$SEX <- factor(dtc$gender); dtc$SITE <- factor(dtc$tissue_or_organ_of_origin)
d41 <- prep_epic_df("gse41258"); d41$MSI <- droplevels(factor(d41$msi_bin))

epic_mods <- rbindlist(list(
  fit_glm_row(N ~ score + z_CAFs + z_Endothelial + z_Macrophages, d39_dis, "GSE39582 discovery", "+EPIC stroma/myeloid"),
  fit_glm_row(N ~ score + T + MMR + CMS + z_CAFs + z_Endothelial + z_Macrophages + z_CD8_Tcells + z_CD4_Tcells + z_Bcells, d39_dis, "GSE39582 discovery", "+T+MMR+CMS+EPIC all"),
  fit_glm_row(N ~ score + T + MMR + CMS + CRIS + z_CAFs + z_Endothelial + z_Macrophages + z_CD8_Tcells + z_CD4_Tcells + z_Bcells, d39_dis, "GSE39582 discovery", "+T+MMR+CMS+CRIS+EPIC all"),
  fit_glm_row(N ~ score + T + MMR + CMS + z_CAFs + z_Endothelial + z_Macrophages, d39_val, "GSE39582 validation", "+T+MMR+CMS+EPIC stroma/myeloid"),
  fit_glm_row(N ~ score + z_CAFs + z_Endothelial + z_Macrophages, dtc, "TCGA COAD+READ", "+EPIC stroma/myeloid"),
  fit_glm_row(N ~ score + T + AGE + SEX + SITE + MSI_ALL + CMS + z_CAFs + z_Endothelial + z_Macrophages + z_CD8_Tcells + z_CD4_Tcells + z_Bcells, dtc, "TCGA COAD+READ", "+Clin+MSI+CMS+EPIC all"),
  fit_glm_row(N ~ score + T + AGE + SEX + SITE + MSI_ALL + CMS + CRIS + z_CAFs + z_Endothelial + z_Macrophages + z_CD8_Tcells + z_CD4_Tcells + z_Bcells, dtc, "TCGA COAD+READ", "+Clin+MSI+CMS+CRIS+EPIC all"),
  fit_glm_row(N ~ score + T + MSI + CMS + z_CAFs + z_Endothelial + z_Macrophages, d41, "GSE41258", "+T+MSI+CMS+EPIC stroma/myeloid")
), fill = TRUE)
fwrite(epic_mods, file.path(PATH$results, "epic_adjusted_models.csv"))

# Variance block decomposition (McFadden pseudo-R2 and nested LRT on identical complete-case subsets per cohort)
fit_block_row <- function(f, d, cohort_lab, model_lab, f_base = NULL) {
  out <- fit_glm_row(f, d, cohort_lab, model_lab)
  if (is.null(out)) return(NULL)
  lrt_chi <- NA_real_; lrt_p <- NA_real_
  if (!is.null(f_base)) {
    vars_all <- unique(c(all.vars(f), all.vars(f_base)))
    dd <- d[complete.cases(d[, vars_all]), , drop = FALSE]
    m0 <- glm(f_base, family = binomial, data = dd)
    m1 <- glm(f, family = binomial, data = dd)
    an <- anova(m0, m1, test = "LRT")
    lrt_chi <- an[2, "Deviance"]
    lrt_p   <- an[2, "Pr(>Chi)"]
  }
  out[, `:=`(LRT_chisq = lrt_chi, LRT_P = lrt_p)]
  out
}

var_blocks <- list()
# GSE39582 discovery (harmonized with Table 2 +T+MMR+CMS+CRIS+EPIC all 6 cell fractions)
cc39 <- d39_dis[complete.cases(d39_dis[, c("N","T","MMR","CMS","CRIS","z_CAFs","z_Endothelial","z_Macrophages","z_CD8_Tcells","z_CD4_Tcells","z_Bcells","score")]), ]
var_blocks[[1]] <- rbindlist(list(
  fit_block_row(N ~ T + MMR, cc39, "GSE39582 discovery", "1 Clinical (T+MMR)"),
  fit_block_row(N ~ CMS + CRIS, cc39, "GSE39582 discovery", "2 Subtypes (CMS+CRIS)"),
  fit_block_row(N ~ z_CAFs + z_Endothelial + z_Macrophages + z_CD8_Tcells + z_CD4_Tcells + z_Bcells, cc39, "GSE39582 discovery", "3 EPIC TME"),
  fit_block_row(N ~ score, cc39, "GSE39582 discovery", "4 Programme score alone", N ~ 1),
  fit_block_row(N ~ T + MMR + CMS + CRIS + z_CAFs + z_Endothelial + z_Macrophages + z_CD8_Tcells + z_CD4_Tcells + z_Bcells, cc39, "GSE39582 discovery", "5 Baseline (Clin+Subtypes+EPIC)"),
  fit_block_row(N ~ T + MMR + CMS + CRIS + z_CAFs + z_Endothelial + z_Macrophages + z_CD8_Tcells + z_CD4_Tcells + z_Bcells + score, cc39, "GSE39582 discovery", "6 Full (+Score)",
                N ~ T + MMR + CMS + CRIS + z_CAFs + z_Endothelial + z_Macrophages + z_CD8_Tcells + z_CD4_Tcells + z_Bcells)
))
# TCGA COAD+READ (harmonized with Table 2 +Clin+Site+MSI+CMS+CRIS+EPIC all 6 cell fractions)
cctc <- dtc[complete.cases(dtc[, c("N","T","AGE","SEX","SITE","MSI_ALL","CMS","CRIS","z_CAFs","z_Endothelial","z_Macrophages","z_CD8_Tcells","z_CD4_Tcells","z_Bcells","score")]), ]
var_blocks[[2]] <- rbindlist(list(
  fit_block_row(N ~ T + AGE + SEX + SITE + MSI_ALL, cctc, "TCGA COAD+READ", "1 Clinical (T+Age+Sex+Site+MSI)"),
  fit_block_row(N ~ CMS + CRIS, cctc, "TCGA COAD+READ", "2 Subtypes (CMS+CRIS)"),
  fit_block_row(N ~ z_CAFs + z_Endothelial + z_Macrophages + z_CD8_Tcells + z_CD4_Tcells + z_Bcells, cctc, "TCGA COAD+READ", "3 EPIC TME"),
  fit_block_row(N ~ score, cctc, "TCGA COAD+READ", "4 Programme score alone", N ~ 1),
  fit_block_row(N ~ T + AGE + SEX + SITE + MSI_ALL + CMS + CRIS + z_CAFs + z_Endothelial + z_Macrophages + z_CD8_Tcells + z_CD4_Tcells + z_Bcells, cctc, "TCGA COAD+READ", "5 Baseline (Clin+Subtypes+EPIC)"),
  fit_block_row(N ~ T + AGE + SEX + SITE + MSI_ALL + CMS + CRIS + z_CAFs + z_Endothelial + z_Macrophages + z_CD8_Tcells + z_CD4_Tcells + z_Bcells + score, cctc, "TCGA COAD+READ", "6 Full (+Score)",
                N ~ T + AGE + SEX + SITE + MSI_ALL + CMS + CRIS + z_CAFs + z_Endothelial + z_Macrophages + z_CD8_Tcells + z_CD4_Tcells + z_Bcells)
))
# GSE39582 validation (harmonized with Table 2 +T+MMR+CMS+EPIC stroma/myeloid)
ccv <- d39_val[complete.cases(d39_val[, c("N","T","MMR","CMS","z_CAFs","z_Endothelial","z_Macrophages","score")]), ]
var_blocks[[3]] <- rbindlist(list(
  fit_block_row(N ~ T + MMR, ccv, "GSE39582 validation", "1 Clinical (T+MMR)"),
  fit_block_row(N ~ CMS, ccv, "GSE39582 validation", "2 Subtypes (CMS)"),
  fit_block_row(N ~ z_CAFs + z_Endothelial + z_Macrophages, ccv, "GSE39582 validation", "3 EPIC TME"),
  fit_block_row(N ~ score, ccv, "GSE39582 validation", "4 Programme score alone", N ~ 1),
  fit_block_row(N ~ T + MMR + CMS + z_CAFs + z_Endothelial + z_Macrophages, ccv, "GSE39582 validation", "5 Baseline (Clin+CMS+EPIC)"),
  fit_block_row(N ~ T + MMR + CMS + z_CAFs + z_Endothelial + z_Macrophages + score, ccv, "GSE39582 validation", "6 Full (+Score)",
                N ~ T + MMR + CMS + z_CAFs + z_Endothelial + z_Macrophages)
))

vb_dt <- rbindlist(var_blocks)
fwrite(vb_dt, file.path(PATH$results, "variance_blocks.csv"))
print(vb_dt[grepl("^5 |^6 ", model), .(cohort, model, n, mcFadden = round(mcFadden, 4), P_wald = signif(P, 3), LRT_P = signif(LRT_P, 3))])

save_session("16_tme_deconvolution")
cat("U2 16_tme_deconvolution.R complete.\n")
