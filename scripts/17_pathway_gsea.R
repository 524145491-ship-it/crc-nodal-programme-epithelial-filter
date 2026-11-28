# ============================================================
# 17_pathway_gsea.R — U3: Pre- vs Post-Adjustment MSigDB Hallmark
# pathway attenuation across GSE39582, TCGA, and GSE41258
# Plan: plan/upgrade_analysis_plan.md (U3)
# ============================================================
source("scripts/00_setup.R")
source("scripts/mc_trace.R")
set.seed(SEED)

suppressPackageStartupMessages({
  library(data.table)
  library(limma)
  library(msigdbr)
  library(fgsea)
})

co <- readRDS(file.path(PATH$processed, "scored_upgraded.rds"))
epic_dt <- fread(file.path(PATH$results, "epic_fractions.csv"))
master_df <- rbindlist(lapply(names(co), function(nm) {
  d <- as.data.table(co[[nm]]$pheno)[!is.na(qc_outlier) & qc_outlier == FALSE, .(sample)]
  d[, cohort := nm]
  d
}))
master_df <- mc_checkpoint(as.data.frame(master_df), "纳入：读入全5队列质控后统一分型总表", id = "sample")

# Load MSigDB Hallmark (50 curated gene sets)
hm <- as.data.table(msigdbr::msigdbr(species = "Homo sapiens", collection = "H"))
pathways <- split(hm$gene_symbol, hm$gs_name)
cat(sprintf("MSigDB Hallmark loaded: %d pathways (msigdbr v%s)\n",
            length(pathways), as.character(packageVersion("msigdbr"))))

run_limma_fgsea <- function(expr, pheno, formula_str, cohort_lab, model_lab) {
  vars <- all.vars(as.formula(formula_str))
  d <- pheno[complete.cases(pheno[, vars, drop = FALSE]), , drop = FALSE]
  for (v in vars) {
    if (is.factor(d[[v]]) || is.character(d[[v]])) d[[v]] <- droplevels(factor(d[[v]]))
  }
  d$N <- factor(d$N, levels = c("N0", "N+"))
  em <- expr[, d$sample, drop = FALSE]
  # Keep expressed genes with variance > 0
  keep <- apply(em, 1, function(x) sum(!is.na(x)) >= 10 && sd(x, na.rm = TRUE) > 1e-6)
  em <- em[keep, , drop = FALSE]
  design <- model.matrix(as.formula(formula_str), data = d)
  fit <- limma::eBayes(limma::lmFit(em, design))
  coef_name <- grep("^NN\\+", colnames(design), value = TRUE)[1]
  tt <- limma::topTable(fit, coef = coef_name, number = Inf, sort.by = "none")
  ranks <- tt$t
  names(ranks) <- rownames(tt)
  ranks <- sort(ranks[!is.na(ranks)], decreasing = TRUE)
  n_deg05 <- sum(tt$adj.P.Val < 0.05, na.rm = TRUE)
  min_adjp <- min(tt$adj.P.Val, na.rm = TRUE)
  set.seed(SEED)
  fg <- fgsea::fgseaMultilevel(pathways = pathways, stats = ranks, minSize = 15, maxSize = 500)
  fg_dt <- as.data.table(fg)[, .(
    cohort = cohort_lab, model = model_lab,
    n = nrow(d), n_genes = length(ranks), n_deg_fdr05 = n_deg05, min_gene_adjP = min_adjp,
    pathway, pval, padj, ES, NES, size
  )]
  fg_dt
}

# ---- 1. GSE39582 discovery sequential pathway attenuation ----
p39 <- as.data.table(co$gse39582$pheno)[qc_outlier == FALSE & dataset == "discovery"]
p39 <- merge(p39, epic_dt[cohort == "gse39582", !"cohort"], by = "sample")
p39 <- mc_checkpoint(as.data.frame(p39), "纳入：GSE39582 discovery 通路富集衰减队列", id = "sample", side = TRUE)
p39$N <- factor(p39$n_status, levels = c("N0", "N+"))
p39$T <- factor(p39$t_stage)
p39$MMR <- factor(p39$mmr_bin)
p39$CIT <- factor(p39$cit)
p39$CMS <- factor(p39$cms_call)
p39$CRIS <- factor(p39$cris_call)
p39$CHT <- factor(ifelse(p39$chemo == "Y", "Y", ifelse(p39$chemo == "N", "N", NA)))
p39$STROMA <- as.numeric(scale(p39$stromal))
p39$IMMUNE <- as.numeric(scale(p39$immune))
p39$z_CAF <- as.numeric(scale(p39$CAFs))
p39$z_ENDO <- as.numeric(scale(p39$Endothelial))
p39$z_MAC <- as.numeric(scale(p39$Macrophages))

gsea_39 <- rbindlist(list(
  run_limma_fgsea(co$gse39582$expr, p39, "~ N", "GSE39582 discovery", "1 Unadjusted"),
  run_limma_fgsea(co$gse39582$expr, p39, "~ N + T + MMR", "GSE39582 discovery", "2 +T+MMR"),
  run_limma_fgsea(co$gse39582$expr, p39, "~ N + T + MMR + CIT", "GSE39582 discovery", "3 +T+MMR+CIT"),
  run_limma_fgsea(co$gse39582$expr, p39, "~ N + T + MMR + CMS", "GSE39582 discovery", "4 +T+MMR+CMS"),
  run_limma_fgsea(co$gse39582$expr, p39, "~ N + T + MMR + CIT + STROMA + IMMUNE + CHT", "GSE39582 discovery", "5 Full (+CIT+Stroma+Immune+Chemo)"),
  run_limma_fgsea(co$gse39582$expr, p39, "~ N + T + MMR + CMS + CRIS + z_CAF + z_ENDO + z_MAC", "GSE39582 discovery", "6 +CMS+CRIS+EPIC TME")
))
fwrite(gsea_39, file.path(PATH$results, "gsea_hallmark_attenuation.csv"))

# ---- 2. TCGA & GSE41258 external cohort pathway attenuation ----
ptc <- as.data.table(co$tcga$pheno)[qc_outlier == FALSE]
ptc <- merge(ptc, epic_dt[cohort == "tcga", !"cohort"], by = "sample")
ptc <- mc_checkpoint(as.data.frame(ptc), "纳入：TCGA 通路富集衰减队列", id = "sample", side = TRUE)
ptc$N <- factor(ptc$n_status, levels = c("N0", "N+"))
ptc$T <- factor(ptc$t_stage)
ptc$MSI_ALL <- factor(ifelse(!is.na(ptc$msi_official), ptc$msi_official,
                      ifelse(ptc$msi_pred %in% c("MSI", "MSS"), ptc$msi_pred, NA)))
ptc$CMS <- factor(ptc$cms_call)
ptc$STROMA <- as.numeric(scale(ptc$stromal))
ptc$IMMUNE <- as.numeric(scale(ptc$immune))
ptc$z_CAF <- as.numeric(scale(ptc$CAFs))
ptc$z_ENDO <- as.numeric(scale(ptc$Endothelial))
ptc$z_MAC <- as.numeric(scale(ptc$Macrophages))

p41 <- as.data.table(co$gse41258$pheno)[qc_outlier == FALSE]
p41 <- merge(p41, epic_dt[cohort == "gse41258", !"cohort"], by = "sample")
p41 <- mc_checkpoint(as.data.frame(p41), "纳入：GSE41258 通路富集衰减队列", id = "sample", side = TRUE)
p41$N <- factor(p41$n_status, levels = c("N0", "N+"))
p41$T <- factor(p41$t_stage)
p41$MSI <- factor(p41$msi_bin)
p41$CMS <- factor(p41$cms_call)
p41$STROMA <- as.numeric(scale(p41$stromal))
p41$IMMUNE <- as.numeric(scale(p41$immune))

gsea_ext <- rbindlist(list(
  run_limma_fgsea(co$tcga$expr, ptc, "~ N", "TCGA COAD+READ", "1 Unadjusted"),
  run_limma_fgsea(co$tcga$expr, ptc, "~ N + T + MSI_ALL", "TCGA COAD+READ", "2 +T+MSI"),
  run_limma_fgsea(co$tcga$expr, ptc, "~ N + T + MSI_ALL + CMS", "TCGA COAD+READ", "3 +T+MSI+CMS"),
  run_limma_fgsea(co$tcga$expr, ptc, "~ N + T + MSI_ALL + CMS + STROMA + IMMUNE", "TCGA COAD+READ", "4 +T+MSI+CMS+Stroma+Immune"),
  run_limma_fgsea(co$tcga$expr, ptc, "~ N + T + MSI_ALL + CMS + z_CAF + z_ENDO + z_MAC", "TCGA COAD+READ", "5 +T+MSI+CMS+EPIC TME"),
  run_limma_fgsea(co$gse41258$expr, p41, "~ N", "GSE41258", "1 Unadjusted"),
  run_limma_fgsea(co$gse41258$expr, p41, "~ N + T + MSI", "GSE41258", "2 +T+MSI"),
  run_limma_fgsea(co$gse41258$expr, p41, "~ N + T + MSI + CMS + STROMA + IMMUNE", "GSE41258", "4 +T+MSI+CMS+Stroma+Immune")
))
fwrite(gsea_ext, file.path(PATH$results, "gsea_tcga_attenuation.csv"))

# Print summary of key pathway attenuation
key_pw <- c("HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION", "HALLMARK_ANGIOGENESIS",
            "HALLMARK_MYOGENESIS", "HALLMARK_TGF_BETA_SIGNALING", "HALLMARK_COAGULATION",
            "HALLMARK_INFLAMMATORY_RESPONSE", "HALLMARK_INTERFERON_GAMMA_RESPONSE",
            "HALLMARK_E2F_TARGETS", "HALLMARK_MYC_TARGETS_V1")
cat("\n=== Hallmark attenuation summary (GSE39582 discovery) ===\n")
print(dcast(gsea_39[pathway %in% key_pw], pathway ~ model, value.var = "NES"))
cat("\n=== Significant Hallmark count (padj < 0.05) per model ===\n")
print(rbind(gsea_39, gsea_ext)[, .(n_sig_padj05 = sum(padj < 0.05, na.rm = TRUE),
                                   n_pos_sig = sum(padj < 0.05 & NES > 0, na.rm = TRUE),
                                   n_neg_sig = sum(padj < 0.05 & NES < 0, na.rm = TRUE),
                                   n_deg_fdr05 = n_deg_fdr05[1]), by = .(cohort, model)])

save_session("17_pathway_gsea")
cat("U3 17_pathway_gsea.R complete.\n")
