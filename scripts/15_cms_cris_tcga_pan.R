# ============================================================
# 15_cms_cris_tcga_pan.R — U1: Unified CMS/CRIS subtyping,
# TCGA PanCancer Atlas clinical integration (MSI, PFS, DSS, DFS),
# unified subtype-adjusted N+ models & GSE39582 clinical subgroups
# Plan: plan/upgrade_analysis_plan.md (U1)
# ============================================================
source("scripts/00_setup.R")
source("scripts/mc_trace.R")
set.seed(SEED)

suppressPackageStartupMessages({
  library(data.table)
  library(CMScaller)
  library(survival)
})

co <- readRDS(file.path(PATH$processed, "scored.rds"))
master_in <- rbindlist(lapply(names(co), function(nm) {
  d <- as.data.table(co[[nm]]$pheno)[!is.na(qc_outlier) & qc_outlier == FALSE, .(sample)]
  d[, cohort := nm]
  d
}))
master_in <- mc_checkpoint(as.data.frame(master_in), "纳入：全5队列质控后主样本表", id = "sample")
pan <- fread("data/cbioportal/coadread_tcga_pan_can_atlas_2018/files/data_clinical_patient.txt", skip = 4)
pan <- mc_checkpoint(pan, "纳入：TCGA PanCanAtlas 官方临床患者表", id = "PATIENT_ID", side = TRUE)

# ---- 1. Run CMScaller (CMS1-4, CRIS-A-E, MSI) uniformly across all 5 post-QC cohorts ----
run_subtypes <- function(emat, cohort_name, is_rnaseq = FALSE) {
  set.seed(SEED)
  m <- emat
  if (is_rnaseq) {
    # TCGA matrix is log2(TPM + 1); invert to linear TPM and drop all-zero rows
    m <- pmax(2^m - 1, 0)
    keep <- rowSums(m > 0, na.rm = TRUE) >= 10
    m <- m[keep, , drop = FALSE]
  } else {
    keep <- apply(m, 1, function(x) sum(!is.na(x)) >= 10 && sd(x, na.rm = TRUE) > 0)
    m <- m[keep, , drop = FALSE]
  }
  cms <- CMScaller::CMScaller(m, templates = CMScaller::templates.CMS, rowNames = "symbol",
                              RNAseq = is_rnaseq, nPerm = 1000, seed = SEED, FDR = 0.05,
                              doPlot = FALSE, verbose = FALSE)
  cris <- CMScaller::CMScaller(m, templates = CMScaller::templates.CRIS, rowNames = "symbol",
                               RNAseq = is_rnaseq, nPerm = 1000, seed = SEED, FDR = 0.05,
                               doPlot = FALSE, verbose = FALSE)
  msi <- CMScaller::CMScaller(m, templates = CMScaller::templates.MSI, rowNames = "symbol",
                              RNAseq = is_rnaseq, nPerm = 1000, seed = SEED, FDR = 0.05,
                              doPlot = FALSE, verbose = FALSE)
  data.table(
    cohort = cohort_name,
    sample = colnames(m),
    cms_call = ifelse(is.na(cms$prediction), "Unclassified", as.character(cms$prediction)),
    cms_fdr = cms$FDR,
    cris_call = ifelse(is.na(cris$prediction), "Unclassified", as.character(cris$prediction)),
    cris_fdr = cris$FDR,
    msi_pred = ifelse(is.na(msi$prediction), "Unclassified", as.character(msi$prediction)),
    msi_pred_fdr = msi$FDR
  )
}

calls_list <- list()
for (nm in names(co)) {
  p <- co[[nm]]$pheno
  keep_idx <- !is.na(p$qc_outlier) & !p$qc_outlier
  p_ok <- p[keep_idx, , drop = FALSE]
  p_ok <- mc_checkpoint(p_ok, sprintf("纳入：%s 质控后 I-III 期原发瘤", nm), id = "sample", side = TRUE)
  expr_ok <- co[[nm]]$expr[, p_ok$sample, drop = FALSE]
  calls_list[[nm]] <- run_subtypes(expr_ok, nm, is_rnaseq = (nm == "tcga"))
  # attach to co[[nm]]$pheno
  idx <- match(co[[nm]]$pheno$sample, calls_list[[nm]]$sample)
  co[[nm]]$pheno$cms_call <- calls_list[[nm]]$cms_call[idx]
  co[[nm]]$pheno$cms_fdr  <- calls_list[[nm]]$cms_fdr[idx]
  co[[nm]]$pheno$cris_call <- calls_list[[nm]]$cris_call[idx]
  co[[nm]]$pheno$cris_fdr  <- calls_list[[nm]]$cris_fdr[idx]
  co[[nm]]$pheno$msi_pred  <- calls_list[[nm]]$msi_pred[idx]
  cat(sprintf("[%s] CMS: %s | CRIS: %s\n", nm,
              paste(names(table(calls_list[[nm]]$cms_call)), as.integer(table(calls_list[[nm]]$cms_call)), sep = ":", collapse = ", "),
              paste(names(table(calls_list[[nm]]$cris_call)), as.integer(table(calls_list[[nm]]$cris_call)), sep = ":", collapse = ", ")))
}

cms_all <- rbindlist(calls_list)
fwrite(cms_all, file.path(PATH$results, "cms_cris_calls.csv"))

# ---- 2. Merge TCGA PanCancer Atlas clinical (SUBTYPE/MSI, PFS, DSS, DFS, neoadjuvant) ----
tc_p <- as.data.table(co$tcga$pheno)
tc_p[, pid12 := substr(barcode12, 1, 12)]
pan_sub <- pan[, .(
  PATIENT_ID,
  pan_subtype = SUBTYPE,
  pan_neoadj = HISTORY_NEOADJUVANT_TRTYN,
  pfs_status_raw = PFS_STATUS,
  pfs_months = suppressWarnings(as.numeric(PFS_MONTHS)),
  dss_status_raw = DSS_STATUS,
  dss_months = suppressWarnings(as.numeric(DSS_MONTHS)),
  dfs_status_raw = DFS_STATUS,
  dfs_months = suppressWarnings(as.numeric(DFS_MONTHS)),
  pan_os_status_raw = OS_STATUS,
  pan_os_months = suppressWarnings(as.numeric(OS_MONTHS))
)]
pan_sub[, pfs_event := ifelse(grepl("^1:", pfs_status_raw), 1L, ifelse(grepl("^0:", pfs_status_raw), 0L, NA_integer_))]
pan_sub[, dss_event := ifelse(grepl("^1:", dss_status_raw), 1L, ifelse(grepl("^0:", dss_status_raw), 0L, NA_integer_))]
pan_sub[, dfs_event := ifelse(grepl("^1:", dfs_status_raw), 1L, ifelse(grepl("^0:", dfs_status_raw), 0L, NA_integer_))]
pan_sub[, pan_os_event := ifelse(grepl("^1:", pan_os_status_raw), 1L, ifelse(grepl("^0:", pan_os_status_raw), 0L, NA_integer_))]
pan_sub[, msi_official := ifelse(grepl("_MSI$", pan_subtype), "MSI",
                          ifelse(pan_subtype %in% c("COAD_CIN", "COAD_GS", "COAD_POLE", "READ_CIN", "READ_GS", "READ_POLE"), "MSS", NA_character_))]

tc_merged <- merge(tc_p, pan_sub, by.x = "pid12", by.y = "PATIENT_ID", all.x = TRUE, sort = FALSE)
# restore exact sample order matching co$tcga$pheno
tc_merged <- tc_merged[match(co$tcga$pheno$sample, tc_merged$sample)]
co$tcga$pheno <- as.data.frame(tc_merged)

# Validate CMScaller MSI prediction vs official TCGA PanCanAtlas MSI
tc_ok <- tc_merged[qc_outlier == FALSE]
tc_ok <- mc_checkpoint(as.data.frame(tc_ok), "纳入：TCGA 质控后并入 PanCanAtlas 临床表", id = "sample", side = TRUE)
msi_val <- tc_ok[!is.na(tc_ok$msi_official) & tc_ok$msi_pred %in% c("MSI", "MSS"), ]
msi_acc <- mean(msi_val$msi_official == msi_val$msi_pred)
cat(sprintf("TCGA official MSI vs CMScaller MSI concordance: %.3f (n=%d)\n", msi_acc, nrow(msi_val)))

# Master 5-cohort post-QC checkpoint (1,460 samples) for seamless downstream continuity
master_df <- rbindlist(lapply(names(co), function(nm) {
  d <- as.data.table(co[[nm]]$pheno)[!is.na(qc_outlier) & qc_outlier == FALSE, .(sample)]
  d[, cohort := nm]
  d
}))
master_df <- mc_checkpoint(as.data.frame(master_df), "纳入：全5队列质控后统一分型总表", id = "sample")

# Save upgraded RDS
saveRDS(co, file.path(PATH$processed, "scored_upgraded.rds"))

# ---- 3. GSE39582 CIT (C1-C6) vs CMS (CMS1-CMS4 + Unclassified) concordance ----
g39 <- co$gse39582$pheno[!is.na(co$gse39582$pheno$qc_outlier) & !co$gse39582$pheno$qc_outlier, ]
tab_cit_cms <- as.data.table(table(CIT = g39$cit, CMS = g39$cms_call))
setnames(tab_cit_cms, "N", "count")
tab_cit_cms[, row_total := sum(count), by = CIT]
tab_cit_cms[, row_pct := round(100 * count / row_total, 1)]
# Cramer's V on classified calls (CMS1-CMS4)
mat_cl <- table(g39$cit[g39$cms_call != "Unclassified"], g39$cms_call[g39$cms_call != "Unclassified"])
chi_v <- suppressWarnings(chisq.test(mat_cl))
cramers_v <- sqrt(as.numeric(chi_v$statistic) / (sum(mat_cl) * (min(dim(mat_cl)) - 1)))
tab_cit_cms[, cramers_v_classified := round(cramers_v, 4)]
tab_cit_cms[, chi_p_classified := chi_v$p.value]
fwrite(tab_cit_cms, file.path(PATH$results, "cit_cms_concordance.csv"))
cat(sprintf("GSE39582 CIT vs CMS (classified n=%d/%d, %.1f%% classified): Cramer's V = %.3f\n",
            sum(mat_cl), nrow(g39), 100 * sum(mat_cl) / nrow(g39), cramers_v))

# ---- 4. Unified CMS + CRIS adjusted N+ logistic models across cohorts ----
fit_glm_score <- function(f, d, cohort_lab, model_lab) {
  d <- d[complete.cases(d[, all.vars(f)]), , drop = FALSE]
  if (nrow(d) < 30 || length(unique(d$N)) < 2) return(NULL)
  m <- tryCatch(glm(f, family = binomial, data = d), error = function(e) NULL)
  if (is.null(m)) return(NULL)
  cf <- summary(m)$coefficients
  if (!"score" %in% rownames(cf)) return(NULL)
  b <- cf["score", "Estimate"]; se <- cf["score", "Std. Error"]
  ll <- as.numeric(logLik(m)); ll0 <- as.numeric(logLik(update(m, . ~ 1)))
  data.table(
    cohort = cohort_lab, model = model_lab,
    n = nrow(d), n0 = sum(d$N == "N0"), n_pos = sum(d$N == "N+"),
    OR = exp(b), lower = exp(b - 1.96 * se), upper = exp(b + 1.96 * se),
    P = cf["score", "Pr(>|z|)"], AIC = AIC(m), mcFadden = 1 - ll / ll0
  )
}

prep_std <- function(df) {
  d <- as.data.frame(df)
  d <- d[!is.na(d$qc_outlier) & !d$qc_outlier, , drop = FALSE]
  d$N <- factor(d$n_status, levels = c("N0", "N+"))
  d$T <- droplevels(factor(d$t_stage))
  d$CMS <- factor(d$cms_call, levels = c("CMS2", "CMS1", "CMS3", "CMS4", "Unclassified"))
  d$CRIS <- factor(d$cris_call, levels = c("CRISC", "CRISA", "CRISB", "CRISD", "CRISE", "Unclassified"))
  d$score <- as.numeric(scale(d$score_ssgsea))
  d$STROMA <- as.numeric(scale(d$stromal))
  d$IMMUNE <- as.numeric(scale(d$immune))
  d
}

g39_dis_raw <- co$gse39582$pheno[co$gse39582$pheno$dataset == "discovery", , drop = FALSE]
g39_val_raw <- co$gse39582$pheno[co$gse39582$pheno$dataset == "validation", , drop = FALSE]
dis39 <- prep_std(g39_dis_raw)
dis39$MMR <- droplevels(factor(dis39$mmr_bin))
dis39$CIT <- droplevels(factor(dis39$cit))
val39 <- prep_std(g39_val_raw)
val39$MMR <- droplevels(factor(val39$mmr_bin))
val39$CIT <- droplevels(factor(val39$cit))

dtc <- prep_std(co$tcga$pheno)
dtc$MSI <- factor(dtc$msi_official, levels = c("MSS", "MSI"))
dtc$MSI_ALL <- factor(ifelse(!is.na(dtc$msi_official), dtc$msi_official,
                      ifelse(dtc$msi_pred %in% c("MSI", "MSS"), dtc$msi_pred, NA)), levels = c("MSS", "MSI"))
dtc$SEX <- factor(dtc$gender)
dtc$SITE <- factor(dtc$tissue_or_organ_of_origin)
dtc$AGE <- as.numeric(dtc$age)
dtc_no_neo <- dtc[is.na(dtc$pan_neoadj) | dtc$pan_neoadj != "Yes", ]

d41 <- prep_std(co$gse41258$pheno)
d41$MSI <- droplevels(factor(d41$msi_bin))

ind_u <- rbindlist(list(
  fit_glm_score(N ~ score + T + MMR + CMS, dis39, "GSE39582 discovery", "+T+MMR+CMS"),
  fit_glm_score(N ~ score + T + MMR + CMS + CRIS, dis39, "GSE39582 discovery", "+T+MMR+CMS+CRIS"),
  fit_glm_score(N ~ score + T + MMR + CMS + CRIS + STROMA + IMMUNE, dis39, "GSE39582 discovery", "+T+MMR+CMS+CRIS+stromal+immune"),
  fit_glm_score(N ~ score + T + MMR + CMS, val39, "GSE39582 validation", "+T+MMR+CMS"),
  fit_glm_score(N ~ score + T + MMR + CMS + CRIS, val39, "GSE39582 validation", "+T+MMR+CMS+CRIS"),
  fit_glm_score(N ~ score + T + MMR + CMS + STROMA + IMMUNE, val39, "GSE39582 validation", "+T+MMR+CMS+stromal+immune"),
  fit_glm_score(N ~ score, dtc, "TCGA COAD+READ", "Unadjusted"),
  fit_glm_score(N ~ score + T + AGE + SEX + SITE, dtc, "TCGA COAD+READ", "+Clinical"),
  fit_glm_score(N ~ score + T + AGE + SEX + SITE + MSI, dtc, "TCGA COAD+READ", "+Clinical+Official_MSI"),
  fit_glm_score(N ~ score + T + AGE + SEX + SITE + MSI_ALL + CMS, dtc, "TCGA COAD+READ", "+Clinical+MSI+CMS"),
  fit_glm_score(N ~ score + T + AGE + SEX + SITE + MSI_ALL + CMS + CRIS, dtc, "TCGA COAD+READ", "+Clinical+MSI+CMS+CRIS"),
  fit_glm_score(N ~ score + T + AGE + SEX + SITE + MSI_ALL + CMS + STROMA + IMMUNE, dtc, "TCGA COAD+READ", "+Clinical+MSI+CMS+stromal+immune"),
  fit_glm_score(N ~ score + T + AGE + SEX + SITE + MSI_ALL + CMS + CRIS + STROMA + IMMUNE, dtc_no_neo, "TCGA COAD+READ (no neoadj)", "+Full_CMS_CRIS_MSI_stroma"),
  fit_glm_score(N ~ score, d41, "GSE41258", "Unadjusted"),
  fit_glm_score(N ~ score + T + MSI + CMS, d41, "GSE41258", "+T+MSI+CMS"),
  fit_glm_score(N ~ score + T + MSI + CMS + CRIS, d41, "GSE41258", "+T+MSI+CMS+CRIS"),
  fit_glm_score(N ~ score + T + MSI + CMS + STROMA + IMMUNE, d41, "GSE41258", "+T+MSI+CMS+stromal+immune")
), fill = TRUE)
fwrite(ind_u, file.path(PATH$results, "independence_cms_cris.csv"))

# Within CMS strata across GSE39582 discovery and TCGA (auto-drop single-level covariates such as MMR in pMMR-only CMS2)
within_cms <- list()
for (coh_pair in list(list(name = "GSE39582 discovery", df = dis39, cov_vec = c("T", "MMR")),
                      list(name = "TCGA COAD+READ", df = dtc, cov_vec = c("T", "AGE", "SEX")))) {
  for (sub in c("CMS1", "CMS2", "CMS3", "CMS4")) {
    dd <- coh_pair$df[coh_pair$df$cms_call == sub, , drop = FALSE]
    if (sum(dd$N == "N0", na.rm = TRUE) >= 10 && sum(dd$N == "N+", na.rm = TRUE) >= 10) {
      # 逐协变量核验完整病例有效水平数；剔除单一水平因子（如 discovery CMS2 全为 pMMR）
      dd_cc <- dd[complete.cases(dd[, c("N", "score", coh_pair$cov_vec), drop = FALSE]), , drop = FALSE]
      dropped <- character(0)
      kept_cov <- character(0)
      for (cv in coh_pair$cov_vec) {
        v_sub <- dd_cc[[cv]]
        if (is.factor(v_sub) || is.character(v_sub)) {
          if (nlevels(droplevels(factor(v_sub))) >= 2) kept_cov <- c(kept_cov, cv) else dropped <- c(dropped, cv)
        } else {
          if (length(unique(v_sub[!is.na(v_sub)])) >= 2) kept_cov <- c(kept_cov, cv) else dropped <- c(dropped, cv)
        }
      }
      if (length(dropped) > 0) {
        dd_use <- dd[complete.cases(dd[, c("N", "score", kept_cov), drop = FALSE]), , drop = FALSE]
        note_str <- paste0("dropped single-level covariate(s): ", paste(dropped, collapse = ", "))
      } else {
        dd_use <- dd_cc
        note_str <- "full stratum covariates"
      }
      for (cv in kept_cov) {
        if (is.factor(dd_use[[cv]])) dd_use[[cv]] <- droplevels(dd_use[[cv]])
      }
      f_sub <- reformulate(c("score", kept_cov), response = "N")
      res_sub <- fit_glm_score(f_sub, dd_use, coh_pair$name, sub)
      if (!is.null(res_sub)) {
        res_sub[, covariates := paste(c("score", kept_cov), collapse = " + ")]
        res_sub[, note := note_str]
        within_cms[[length(within_cms) + 1]] <- res_sub
      }
    }
  }
}
within_cms_dt <- rbindlist(within_cms)
within_cms_dt[, P_BH := p.adjust(P, method = "BH"), by = cohort]
fwrite(within_cms_dt, file.path(PATH$results, "within_cms_cohorts.csv"))

# ---- 5. TCGA PanCanAtlas PFS (95 events), DSS (35 events), DFS (27 events) & OS nested Cox ----
run_nested_cox <- function(df, time_col, event_col, base_terms, label) {
  d <- df[!is.na(df[[time_col]]) & df[[time_col]] > 0 & !is.na(df[[event_col]]), , drop = FALSE]
  vars_need <- unique(c(time_col, event_col, "score", all.vars(as.formula(paste("~", base_terms)))))
  d <- d[complete.cases(d[, vars_need]), , drop = FALSE]
  f_uni <- as.formula(sprintf("Surv(%s, %s) ~ score", time_col, event_col))
  f0 <- as.formula(sprintf("Surv(%s, %s) ~ %s", time_col, event_col, base_terms))
  f1 <- as.formula(sprintf("Surv(%s, %s) ~ %s + score", time_col, event_col, base_terms))
  mu <- coxph(f_uni, data = d)
  m0 <- coxph(f0, data = d)
  m1 <- coxph(f1, data = d)
  an <- anova(m0, m1, test = "LRT")
  lrt_p <- an[2, ncol(an)]
  lrt_chi <- an[2, 2]
  cu <- summary(mu)$coefficients["score", ]
  c1 <- summary(m1)$coefficients["score", ]
  zph_p <- tryCatch(cox.zph(m1)$table["GLOBAL", "p"], error = function(e) NA_real_)
  data.table(
    endpoint = label, n = nrow(d), events = sum(d[[event_col]] == 1),
    df_M0 = length(coef(m0)), df_M1 = length(coef(m1)),
    EPV = round(sum(d[[event_col]] == 1) / length(coef(m1)), 2),
    HR_uni = exp(cu["coef"]), lower_uni = exp(cu["coef"] - 1.96 * cu["se(coef)"]),
    upper_uni = exp(cu["coef"] + 1.96 * cu["se(coef)"]), P_uni = cu["Pr(>|z|)"],
    HR_adj = exp(c1["coef"]), lower_adj = exp(c1["coef"] - 1.96 * c1["se(coef)"]),
    upper_adj = exp(c1["coef"] + 1.96 * c1["se(coef)"]), P_adj = c1["Pr(>|z|)"],
    AIC_M0 = AIC(m0), AIC_M1 = AIC(m1), dAIC = AIC(m1) - AIC(m0),
    Cindex_M0 = as.numeric(concordance(m0)$concordance),
    Cindex_M1 = as.numeric(concordance(m1)$concordance),
    LRT_chisq = lrt_chi, LRT_P = lrt_p, zph_global_P = zph_p
  )
}

dtc$STAGE <- factor(dtc$stage_num)
dis39$STAGE <- factor(dis39$stage)

cox_u <- rbindlist(list(
  run_nested_cox(dtc, "pfs_months", "pfs_event", "STAGE + AGE + SEX + MSI_ALL + CMS + STROMA + IMMUNE", "TCGA PFS (full CMS+MSI+stroma)"),
  run_nested_cox(dtc, "pfs_months", "pfs_event", "STAGE + AGE + SEX", "TCGA PFS (clinical baseline)"),
  run_nested_cox(dtc, "dss_months", "dss_event", "STAGE + AGE + SEX", "TCGA DSS (clinical baseline)"),
  run_nested_cox(dtc, "dfs_months", "dfs_event", "STAGE + AGE + SEX", "TCGA DFS (clinical baseline)"),
  run_nested_cox(dtc, "pan_os_months", "pan_os_event", "STAGE + AGE + SEX + MSI_ALL + CMS + STROMA + IMMUNE", "TCGA OS (full CMS+MSI+stroma)"),
  run_nested_cox(dis39, "rfs_time", "rfs_event", "STAGE + MMR + CMS + STROMA + IMMUNE", "GSE39582 discovery RFS (CMS model)"),
  run_nested_cox(dis39, "os_time", "os_event", "STAGE + MMR + CIT + STROMA + IMMUNE", "GSE39582 discovery OS (CIT model)"),
  run_nested_cox(dis39, "os_time", "os_event", "STAGE + MMR + CMS + STROMA + IMMUNE", "GSE39582 discovery OS (CMS model)")
), fill = TRUE)
fwrite(cox_u, file.path(PATH$results, "tcga_pfs_dss_cox.csv"))
print(cox_u[, .(endpoint, n, events, HR_uni = round(HR_uni, 2), P_uni = signif(P_uni, 3),
                HR_adj = round(HR_adj, 2), LRT_P = signif(LRT_P, 3),
                C0 = round(Cindex_M0, 4), C1 = round(Cindex_M1, 4))])

# ---- 6. GSE39582 previously unused clinical/molecular subgroups (location, KRAS, BRAF, TP53) ----
sub_rows <- list()
for (sdef in list(
  list(var = "location", vals = c("proximal", "distal")),
  list(var = "kras", vals = c("WT", "M")),
  list(var = "braf", vals = c("WT", "M")),
  list(var = "tp53", vals = c("WT", "M"))
)) {
  for (v in sdef$vals) {
    dd <- dis39[!is.na(dis39[[sdef$var]]) & dis39[[sdef$var]] == v, ]
    r <- fit_glm_score(N ~ score + T + MMR, dd, "GSE39582 discovery", sprintf("%s=%s (+T+MMR)", sdef$var, v))
    if (!is.null(r)) {
      r[, subgroup_var := sdef$var]
      r[, subgroup_val := v]
      sub_rows[[length(sub_rows) + 1]] <- r
    }
  }
}
# Also colon vs rectum sensitivity in TCGA
dtc$anat_group <- ifelse(dtc$project_id == "TCGA-READ", "Rectum", "Colon")
for (v in c("Colon", "Rectum")) {
  dd <- dtc[dtc$anat_group == v, ]
  r <- fit_glm_score(N ~ score + T + AGE + SEX + STROMA + IMMUNE, dd, "TCGA COAD+READ", sprintf("Site=%s (+Clin+Stroma)", v))
  if (!is.null(r)) {
    r[, subgroup_var := "anat_group"]
    r[, subgroup_val := v]
    sub_rows[[length(sub_rows) + 1]] <- r
  }
}
sub_dt <- rbindlist(sub_rows, fill = TRUE)
sub_dt[, P_BH := p.adjust(P, method = "BH")]
fwrite(sub_dt, file.path(PATH$results, "gse39582_subgroups_os.csv"))

save_session("15_cms_cris_tcga_pan")
cat("U1 15_cms_cris_tcga_pan.R complete.\n")
