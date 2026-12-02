# ============================================================
# 18_single_cell_dissection.R — U4: Dual-atlas single-cell
# cellular-origin dissection (GSE166555 66,050 cells / 12 pts;
# E-MTAB-8107 34,284 cells / 7 pts), compartment sub-scores,
# in silico single-cell epithelial filtering & CCI overlap
# Plan: plan/upgrade_analysis_plan.md (U4)
# ============================================================
source("scripts/00_setup.R")
source("scripts/mc_trace.R")
set.seed(SEED)

suppressPackageStartupMessages({
  library(data.table)
  library(limma)
  library(GSVA)
  library(survival)
})

co <- readRDS(file.path(PATH$processed, "scored_upgraded.rds"))
prog <- fread(file.path(PATH$results, "program_genes.csv"))
epic_dt <- fread(file.path(PATH$results, "epic_fractions.csv"))

# ---- 1. Load both TISCH2 CRC scRNA-seq atlases ----
master_df <- rbindlist(lapply(names(co), function(nm) {
  d <- as.data.table(co[[nm]]$pheno)[!is.na(qc_outlier) & qc_outlier == FALSE, .(sample)]
  d[, cohort := nm]
  d
}))
master_df <- mc_checkpoint(as.data.frame(master_df), "纳入：读入全5队列质控后统一分型总表", id = "sample")
m1 <- fread("data/archives/tisch/CRC_GSE166555/current/CRC_GSE166555_CellMetainfo_table.tsv")
d1 <- fread("data/archives/tisch/CRC_GSE166555/current/CRC_GSE166555_AllDiffGenes_table.tsv")
c1 <- fread("data/archives/tisch/CRC_GSE166555/current/CRC_GSE166555_CCI_LR.tsv")

m2 <- fread("data/archives/tisch/CRC_EMTAB8107/current/CRC_EMTAB8107_CellMetainfo_table.tsv")
d2 <- fread("data/archives/tisch/CRC_EMTAB8107/current/CRC_EMTAB8107_AllDiffGenes_table.tsv")
c2 <- fread("data/archives/tisch/CRC_EMTAB8107/current/CRC_EMTAB8107_CCI_LR.tsv")

m1 <- mc_checkpoint(as.data.frame(m1), "纳入：单细胞图谱1 CRC_GSE166555（12例患者，66,050细胞）", id = "Cell", side = TRUE)
m2 <- mc_checkpoint(as.data.frame(m2), "纳入：单细胞图谱2 CRC_EMTAB8107（7例患者，34,284细胞）", id = "Cell", side = TRUE)
m1 <- as.data.table(m1); m2 <- as.data.table(m2)

# Biologically exact compartment mapping from major-lineage (separating normal Epithelial from Stromal!)
map_compartment <- function(lin) {
  fifelse(lin == "Malignant", "Malignant",
  fifelse(lin == "Epithelial", "Normal_Epithelial",
  fifelse(lin %in% c("Fibroblasts", "Myofibroblasts", "Endothelial", "Enteric glial"), "Stromal_Vascular",
  fifelse(lin %in% c("Mono/Macro", "DC", "Mast"), "Myeloid",
  fifelse(lin %in% c("CD4Tconv", "CD8T", "CD8Tex", "Tprolif", "B", "Plasma"), "Lymphoid", "Other")))))
}

d1[, compartment := map_compartment(`Celltype (major-lineage)`)]
d2[, compartment := map_compartment(`Celltype (major-lineage)`)]
m1[, compartment := map_compartment(`Celltype (major-lineage)`)]
m2[, compartment := map_compartment(`Celltype (major-lineage)`)]

# ---- 2. Cellular-origin attribution of the 100 nodal program genes ----
assign_top <- function(de_dt, atlas_name) {
  sig <- de_dt[log2FC > 0.25 & `Adjusted p-value` < 0.05]
  top <- sig[order(-log2FC), .SD[1], by = Gene]
  top[, .(
    gene = Gene,
    lineage = `Celltype (major-lineage)`,
    compartment = compartment,
    sc_log2FC = log2FC,
    sc_pct = `Percentage (%)`,
    sc_padj = `Adjusted p-value`,
    atlas = atlas_name
  )]
}

t1 <- assign_top(d1, "GSE166555")
t2 <- assign_top(d2, "EMTAB8107")

origin_dt <- merge(prog[, .(gene, direction, logFC_full = logFC, adjP_full = adj.P.Val, t_tmmr)],
                   t1[, .(gene, gse166555_lineage = lineage, gse166555_comp = compartment, gse166555_log2FC = sc_log2FC, gse166555_pct = sc_pct)],
                   by = "gene", all.x = TRUE)
origin_dt <- merge(origin_dt,
                   t2[, .(gene, emtab8107_lineage = lineage, emtab8107_comp = compartment, emtab8107_log2FC = sc_log2FC, emtab8107_pct = sc_pct)],
                   by = "gene", all.x = TRUE)
origin_dt[is.na(gse166555_comp), gse166555_comp := "Non_specific"]
origin_dt[is.na(emtab8107_comp), emtab8107_comp := "Non_specific"]

# Consensus cellular origin across both independent scRNA-seq atlases
origin_dt[, consensus_origin := fifelse(
  gse166555_comp == "Stromal_Vascular" | emtab8107_comp == "Stromal_Vascular",
    fifelse(gse166555_comp == "Malignant" | emtab8107_comp == "Malignant", "Mixed", "Stromal_Vascular"),
  fifelse(gse166555_comp == "Myeloid" | emtab8107_comp == "Myeloid",
    fifelse(gse166555_comp == "Malignant" | emtab8107_comp == "Malignant", "Mixed", "Myeloid"),
  fifelse(gse166555_comp == "Lymphoid" | emtab8107_comp == "Lymphoid", "Lymphoid",
  fifelse(gse166555_comp %in% c("Malignant", "Normal_Epithelial") | emtab8107_comp %in% c("Malignant", "Normal_Epithelial"),
          "Epithelial_Malignant", "Non_specific"))))]
fwrite(origin_dt, file.path(PATH$results, "sc_gene_origin.csv"))

# Cross-atlas concordance for genes assigned in both atlases
both_assigned <- origin_dt[gse166555_comp != "Non_specific" & emtab8107_comp != "Non_specific"]
cat(sprintf("Cross-atlas compartment concordance (genes assigned in both, n=%d): %.1f%%\n",
            nrow(both_assigned), 100 * mean(both_assigned$gse166555_comp == both_assigned$emtab8107_comp)))

# ---- 3. Formal Fisher's exact enrichment of N+ up & down genes per compartment (background = GSE39582 21,755 genes) ----
bg_genes <- rownames(co$gse39582$expr)
enr_rows <- list()
for (atlas_info in list(list(name = "CRC_GSE166555", top = t1), list(name = "CRC_EMTAB8107", top = t2))) {
  top_bg <- atlas_info$top[gene %in% bg_genes]
  for (dir_lab in c("up_in_Npos", "down_in_Npos")) {
    gset <- prog[direction == dir_lab]$gene
    for (comp in c("Stromal_Vascular", "Myeloid", "Lymphoid", "Malignant", "Normal_Epithelial")) {
      comp_genes <- top_bg[compartment == comp]$gene
      a <- sum(gset %in% comp_genes)
      b <- length(gset) - a
      c_val <- length(comp_genes) - a
      d_val <- length(bg_genes) - a - b - c_val
      ft <- fisher.test(matrix(c(a, b, c_val, d_val), nrow = 2))
      enr_rows[[length(enr_rows) + 1]] <- data.table(
        atlas = atlas_info$name, direction = dir_lab, compartment = comp,
        n_overlap = a, n_set = length(gset), pct_set = round(100 * a / length(gset), 1),
        n_comp_bg = length(comp_genes), pct_bg = round(100 * length(comp_genes) / length(bg_genes), 2),
        OR = as.numeric(ft$estimate), lower = ft$conf.int[1], upper = ft$conf.int[2], P = ft$p.value
      )
    }
  }
}
enr_dt <- rbindlist(enr_rows)
enr_dt[, P_BH := p.adjust(P, method = "BH"), by = .(atlas, direction)]
fwrite(enr_dt, file.path(PATH$results, "sc_lineage_enrichment.csv"))
print(enr_dt[direction == "up_in_Npos", .(atlas, compartment, n_overlap, pct_set, pct_bg, OR = round(OR, 2), P_BH = signif(P_BH, 3))])

# Patient-level paired Tumor vs Normal cell-type proportions in GSE166555 (11 paired patients)
pt_props <- m1[, .(n_cells = .N), by = .(Patient, Tissue, compartment)]
pt_props[, total := sum(n_cells), by = .(Patient, Tissue)]
pt_props[, prop := n_cells / total]
paired_pts <- intersect(pt_props[Tissue == "Tumor", unique(Patient)], pt_props[Tissue == "Normal", unique(Patient)])
pt_shift <- rbindlist(lapply(c("Malignant", "Normal_Epithelial", "Stromal_Vascular", "Myeloid", "Lymphoid"), function(comp) {
  wide <- dcast(pt_props[Patient %in% paired_pts & compartment == comp], Patient ~ Tissue, value.var = "prop", fill = 0)
  wt <- suppressWarnings(wilcox.test(wide$Tumor, wide$Normal, paired = TRUE))
  data.table(atlas = "CRC_GSE166555", n_paired_patients = nrow(wide), compartment = comp,
             median_normal = median(wide$Normal), median_tumor = median(wide$Tumor), paired_wilcox_P = wt$p.value)
}))
pt_shift[, P_BH := p.adjust(paired_wilcox_P, method = "BH")]
fwrite(pt_shift, file.path(PATH$results, "sc_patient_tissue_shift.csv"))

# ---- 4. Compartment sub-scores of the frozen 100-gene program across all 5 bulk cohorts ----
score_set_ssgsea <- function(expr, up_g, dn_g = character(0)) {
  up_use <- intersect(up_g, rownames(expr))
  dn_use <- intersect(dn_g, rownames(expr))
  gsets <- list()
  if (length(up_use) >= 3) gsets$up <- up_use
  if (length(dn_use) >= 3) gsets$dn <- dn_use
  if (length(gsets) == 0) return(rep(NA_real_, ncol(expr)))
  set.seed(SEED)
  res <- GSVA::gsva(GSVA::ssgseaParam(expr, gsets, normalize = TRUE), verbose = FALSE)
  if ("up" %in% rownames(res) && "dn" %in% rownames(res)) {
    as.numeric(scale(res["up", ])) - as.numeric(scale(res["dn", ]))
  } else if ("up" %in% rownames(res)) {
    as.numeric(scale(res["up", ]))
  } else {
    -as.numeric(scale(res["dn", ]))
  }
}

up_stromal <- origin_dt[direction == "up_in_Npos" & consensus_origin == "Stromal_Vascular"]$gene
up_myeloid <- origin_dt[direction == "up_in_Npos" & consensus_origin %in% c("Myeloid", "Lymphoid")]$gene
up_nontme  <- origin_dt[direction == "up_in_Npos" & consensus_origin %in% c("Epithelial_Malignant", "Non_specific")]$gene
dn_all     <- origin_dt[direction == "down_in_Npos"]$gene
cat(sprintf("Partition of 53 N+ up-genes: Stromal/Vascular=%d, Immune(Myeloid/Lymphoid)=%d, Epithelial/Non_specific=%d\n",
            length(up_stromal), length(up_myeloid), length(up_nontme)))

# ---- 5. DECISIVE MECHANISTIC TEST: In silico single-cell epithelial filtering before discovery ----
# Exclude ALL consensus Stromal_Vascular, Myeloid, Lymphoid marker genes (from either atlas) unless highest log2FC is in Malignant
tme_markers_1 <- unique(d1[log2FC > 0.25 & `Adjusted p-value` < 0.05 & compartment %in% c("Stromal_Vascular", "Myeloid", "Lymphoid")]$Gene)
tme_markers_2 <- unique(d2[log2FC > 0.25 & `Adjusted p-value` < 0.05 & compartment %in% c("Stromal_Vascular", "Myeloid", "Lymphoid")]$Gene)
tme_union <- union(tme_markers_1, tme_markers_2)
mal_top_1 <- t1[compartment == "Malignant"]$gene
mal_top_2 <- t2[compartment == "Malignant"]$gene
mal_override <- union(mal_top_1, mal_top_2)
tme_exclude <- setdiff(tme_union, mal_override)

epi_universe <- setdiff(bg_genes, tme_exclude)
strict_mal_universe <- intersect(bg_genes, setdiff(union(
  d1[log2FC > 0.25 & `Adjusted p-value` < 0.05 & compartment == "Malignant"]$Gene,
  d2[log2FC > 0.25 & `Adjusted p-value` < 0.05 & compartment == "Malignant"]$Gene
), tme_exclude))
cat(sprintf("In silico scRNA-seq filtering: bg=%d | TME excluded=%d | Non-TME universe=%d | Strict Malignant universe=%d\n",
            length(bg_genes), length(tme_exclude), length(epi_universe), length(strict_mal_universe)))

# Re-run discovery limma on Non-TME universe AND Strict Malignant universe
p39_dis <- as.data.table(co$gse39582$pheno)[qc_outlier == FALSE & dataset == "discovery"]
p39_dis <- as.data.frame(p39_dis)
p39_dis$N <- factor(p39_dis$n_status, levels = c("N0", "N+"))
p39_dis$T <- factor(p39_dis$t_stage)
p39_dis$MMR <- factor(p39_dis$mmr_bin)
p39_dis$CIT <- factor(p39_dis$cit)
p39_dis$CHT <- factor(ifelse(p39_dis$chemo == "Y", "Y", ifelse(p39_dis$chemo == "N", "N", NA)))
p39_dis$STROMA <- as.numeric(scale(p39_dis$stromal))
p39_dis$IMMUNE <- as.numeric(scale(p39_dis$immune))

run_filtered_discovery <- function(gene_sub, label) {
  d_full <- p39_dis[complete.cases(p39_dis[, c("N","T","MMR","CIT","STROMA","IMMUNE","CHT")]), ]
  em_full <- co$gse39582$expr[intersect(gene_sub, rownames(co$gse39582$expr)), d_full$sample, drop = FALSE]
  des_full <- model.matrix(~ N + T + MMR + CIT + STROMA + IMMUNE + CHT, data = d_full)
  fit_full <- limma::eBayes(limma::lmFit(em_full, des_full))
  tt_full <- limma::topTable(fit_full, coef = "NN+", number = Inf, sort.by = "P")
  tt_full$gene <- rownames(tt_full)

  d_tm <- p39_dis[complete.cases(p39_dis[, c("N","T","MMR")]), ]
  em_tm <- co$gse39582$expr[intersect(gene_sub, rownames(co$gse39582$expr)), d_tm$sample, drop = FALSE]
  des_tm <- model.matrix(~ N + T + MMR, data = d_tm)
  fit_tm <- limma::eBayes(limma::lmFit(em_tm, des_tm))
  tt_tm <- limma::topTable(fit_tm, coef = "NN+", number = Inf, sort.by = "P")
  tt_tm$gene <- rownames(tt_tm)

  top100 <- head(tt_tm, min(100, nrow(tt_tm)))
  list(
    summary = data.table(
      universe = label, n_genes_tested = nrow(em_full),
      full_n_FDR005 = sum(tt_full$adj.P.Val < 0.05),
      full_n_FDR010_FC05 = sum(tt_full$adj.P.Val < 0.10 & abs(tt_full$logFC) >= 0.5),
      full_min_adjP = min(tt_full$adj.P.Val),
      tmmr_n_FDR005 = sum(tt_tm$adj.P.Val < 0.05),
      top100_up = sum(top100$logFC > 0), top100_down = sum(top100$logFC < 0)
    ),
    up = top100$gene[top100$logFC > 0],
    dn = top100$gene[top100$logFC < 0],
    top100 = top100
  )
}

res_epi <- run_filtered_discovery(epi_universe, "Non-TME epithelial universe (sc-filtered)")
res_mal <- run_filtered_discovery(strict_mal_universe, "Strict Malignant-marker universe")
disc_filt_dt <- rbind(res_epi$summary, res_mal$summary)
fwrite(disc_filt_dt, file.path(PATH$results, "sc_epithelial_filtered_discovery.csv"))
print(disc_filt_dt)

# ---- 6. Evaluate all compartment sub-scores & sc-filtered epithelial score across ALL 5 bulk cohorts ----
score_specs <- list(
  "Original bulk 100-gene"      = list(up = prog[direction == "up_in_Npos"]$gene, dn = prog[direction == "down_in_Npos"]$gene),
  "sc-Stromal/Vascular sub"     = list(up = up_stromal, dn = character(0)),
  "sc-Immune/Myeloid sub"       = list(up = up_myeloid, dn = character(0)),
  "sc-NonTME sub (original)"    = list(up = up_nontme, dn = dn_all),
  "sc-Filtered Epithelial 100"  = list(up = res_epi$up, dn = res_epi$dn),
  "sc-Strict Malignant 100"     = list(up = res_mal$up, dn = res_mal$dn)
)

rep_rows <- list()
for (nm in c("gse39582", "tcga", "gse41258", "gse14333", "gse17536")) {
  p <- as.data.table(co[[nm]]$pheno)[qc_outlier == FALSE]
  p <- merge(p, epic_dt[cohort == nm, .(sample, CAFs, Endothelial, Macrophages)], by = "sample", all.x = TRUE)
  # Phase 1 benchmark bulk score standardized per post-QC cohort (identical to Table 2 / 15_cms_cris_tcga_pan.R)
  p[, bulk_bench_std := as.numeric(scale(score_ssgsea))]

  sub_list <- if (nm == "gse39582") list("GSE39582 discovery" = p[dataset == "discovery"],
                                         "GSE39582 validation" = p[dataset == "validation"]) else
              setNames(list(p), switch(nm, tcga = "TCGA COAD+READ", gse41258 = "GSE41258",
                                       gse14333 = "GSE14333", gse17536 = "GSE17536"))

  for (slab in names(sub_list)) {
    dd <- as.data.frame(sub_list[[slab]])
    em_sub <- co[[nm]]$expr[, dd$sample, drop = FALSE]
    # Compute all newly derived single-cell sub-scores and epithelial-filtered scores strictly within each post-QC arm
    sc_arm_mat <- sapply(score_specs, function(sp) as.numeric(scale(score_set_ssgsea(em_sub, sp$up, sp$dn))))
    sc_arm_df <- as.data.frame(sc_arm_mat)
    rownames(sc_arm_df) <- dd$sample
    # Sensitivity audit: correlation between Phase 1 frozen bulk benchmark and strictly arm-independent ssGSEA
    cat(sprintf("[Scoring audit] %s: cor(Phase1_bulk_bench, arm_independent_ssGSEA) = %.6f (n=%d)\n",
                slab, cor(dd$bulk_bench_std, sc_arm_df[dd$sample, "Original bulk 100-gene"]), nrow(dd)))

    for (snm in names(score_specs)) {
      # Original bulk 100-gene uses exact Phase 1 cohort-standardized benchmark for Table 2 / Table 3 harmonization;
      # all single-cell sub-scores and epithelial-filtered scores use strictly arm-independent ssGSEA + z-scaling.
      dd$sc <- if (snm == "Original bulk 100-gene") dd$bulk_bench_std else sc_arm_df[dd$sample, snm]
      r_stroma <- cor(dd$sc, dd$stromal, use = "complete.obs")
      r_caf    <- cor(dd$sc, dd$CAFs, use = "complete.obs")

      # N+ association
      if (nm %in% c("gse39582", "tcga", "gse41258")) {
        dd$N <- factor(dd$n_status, levels = c("N0", "N+"))
        dd$T <- droplevels(factor(dd$t_stage))
        dd$CMS <- factor(dd$cms_call, levels = c("CMS2", "CMS1", "CMS3", "CMS4", "Unclassified"))
        dd$STROMA <- as.numeric(scale(dd$stromal))
        dd$IMMUNE <- as.numeric(scale(dd$immune))

        # Unadjusted OR
        mu <- glm(N ~ sc, family = binomial, data = dd)
        cu <- summary(mu)$coefficients["sc", ]

        # Adjusted OR (harmonized identically with Table 2 / 15_cms_cris_tcga_pan.R and deep TCGA section 6b)
        if (nm == "gse39582") {
          dd$MMR <- droplevels(factor(dd$mmr_bin))
          f_adj <- if (slab == "GSE39582 discovery") N ~ sc + T + MMR + CMS else N ~ sc + T + MMR
          f_st  <- N ~ sc + T + MMR + CMS + STROMA + IMMUNE
        } else if (nm == "tcga") {
          dd$MSI_ALL <- factor(ifelse(!is.na(dd$msi_official), dd$msi_official,
                               ifelse(dd$msi_pred %in% c("MSI", "MSS"), dd$msi_pred, NA)), levels = c("MSS", "MSI"))
          dd$AGE <- as.numeric(dd$age); dd$SEX <- factor(dd$gender)
          dd$SITE <- factor(dd$tissue_or_organ_of_origin)
          f_adj <- N ~ sc + T + AGE + SEX + SITE + MSI_ALL + CMS
          f_st  <- N ~ sc + T + AGE + SEX + SITE + MSI_ALL + CMS + STROMA + IMMUNE
        } else {
          dd$MSI <- droplevels(factor(dd$msi_bin))
          f_adj <- N ~ sc + T + MSI + CMS
          f_st  <- N ~ sc + T + MSI + CMS + STROMA + IMMUNE
        }
        da <- dd[complete.cases(dd[, all.vars(f_adj)]), ]
        ma <- tryCatch(glm(f_adj, family = binomial, data = da), error = function(e) NULL)
        ca <- if (!is.null(ma) && "sc" %in% rownames(summary(ma)$coefficients)) summary(ma)$coefficients["sc", ] else c(Estimate=NA, `Std. Error`=NA, `Pr(>|z|)`=NA)

        ds <- dd[complete.cases(dd[, all.vars(f_st)]), ]
        ms <- tryCatch(glm(f_st, family = binomial, data = ds), error = function(e) NULL)
        cs_c <- if (!is.null(ms) && "sc" %in% rownames(summary(ms)$coefficients)) summary(ms)$coefficients["sc", ] else c(Estimate=NA, `Std. Error`=NA, `Pr(>|z|)`=NA)

        # Survival (GSE39582 discovery RFS; TCGA PFS)
        # Primary survival model omits collinear ESTIMATE STROMA/IMMUNE to avoid suppression inflation;
        # +STROMA+IMMUNE sensitivity is also recorded for transparent collinearity contrast.
        hr_surv <- NA_real_; lo_surv <- NA_real_; hi_surv <- NA_real_; p_surv <- NA_real_
        hr_surv_st <- NA_real_; p_surv_st <- NA_real_
        if (slab == "GSE39582 discovery") {
          dd$STAGE <- factor(dd$stage)
          dsurv <- dd[!is.na(dd$rfs_time) & dd$rfs_time > 0 & !is.na(dd$rfs_event) & complete.cases(dd[, c("STAGE","MMR","CMS","STROMA","IMMUNE","sc")]), ]
          mx0 <- coxph(Surv(rfs_time, rfs_event) ~ STAGE + MMR + CMS + sc, data = dsurv)
          cx0 <- summary(mx0)$coefficients["sc", ]
          hr_surv <- exp(cx0["coef"]); lo_surv <- exp(cx0["coef"] - 1.96 * cx0["se(coef)"]); hi_surv <- exp(cx0["coef"] + 1.96 * cx0["se(coef)"]); p_surv <- cx0["Pr(>|z|)"]
          mx1 <- coxph(Surv(rfs_time, rfs_event) ~ STAGE + MMR + CMS + STROMA + IMMUNE + sc, data = dsurv)
          cx1 <- summary(mx1)$coefficients["sc", ]
          hr_surv_st <- exp(cx1["coef"]); p_surv_st <- cx1["Pr(>|z|)"]
        } else if (nm == "tcga") {
          dd$STAGE <- factor(dd$stage_num)
          dsurv <- dd[!is.na(dd$pfs_months) & dd$pfs_months > 0 & !is.na(dd$pfs_event) & complete.cases(dd[, c("STAGE","AGE","SEX","MSI_ALL","CMS","STROMA","IMMUNE","sc")]), ]
          mx0 <- coxph(Surv(pfs_months, pfs_event) ~ STAGE + AGE + SEX + MSI_ALL + CMS + sc, data = dsurv)
          cx0 <- summary(mx0)$coefficients["sc", ]
          hr_surv <- exp(cx0["coef"]); lo_surv <- exp(cx0["coef"] - 1.96 * cx0["se(coef)"]); hi_surv <- exp(cx0["coef"] + 1.96 * cx0["se(coef)"]); p_surv <- cx0["Pr(>|z|)"]
          mx1 <- coxph(Surv(pfs_months, pfs_event) ~ STAGE + AGE + SEX + MSI_ALL + CMS + STROMA + IMMUNE + sc, data = dsurv)
          cx1 <- summary(mx1)$coefficients["sc", ]
          hr_surv_st <- exp(cx1["coef"]); p_surv_st <- cx1["Pr(>|z|)"]
        }

        rep_rows[[length(rep_rows) + 1]] <- data.table(
          cohort = slab, score_type = snm, n = nrow(dd),
          r_stromal = r_stroma, r_epic_caf = r_caf,
          OR_unadj = exp(cu["Estimate"]), lower_unadj = exp(cu["Estimate"] - 1.96 * cu["Std. Error"]),
          upper_unadj = exp(cu["Estimate"] + 1.96 * cu["Std. Error"]), P_unadj = cu["Pr(>|z|)"],
          OR_adj_subtype = exp(ca["Estimate"]), lower_adj = exp(ca["Estimate"] - 1.96 * ca["Std. Error"]),
          upper_adj = exp(ca["Estimate"] + 1.96 * ca["Std. Error"]), P_adj = ca["Pr(>|z|)"],
          OR_adj_stroma = exp(cs_c["Estimate"]), P_adj_stroma = cs_c["Pr(>|z|)"],
          HR_surv_adj = hr_surv, lower_surv_adj = lo_surv, upper_surv_adj = hi_surv, P_surv_adj = p_surv,
          HR_surv_with_stroma = hr_surv_st, P_surv_with_stroma = p_surv_st,
          median_diff = median(dd$sc[dd$N == "N+"], na.rm = TRUE) - median(dd$sc[dd$N == "N0"], na.rm = TRUE)
        )
      } else {
        # Proxy cohorts GSE14333 / GSE17536
        npos_flag <- if (nm == "gse14333") dd$dukes == "C" else dd$stage == "3"
        wt <- wilcox.test(dd$sc[npos_flag], dd$sc[!npos_flag])
        rep_rows[[length(rep_rows) + 1]] <- data.table(
          cohort = slab, score_type = snm, n = nrow(dd),
          r_stromal = r_stroma, r_epic_caf = r_caf,
          OR_unadj = NA_real_, lower_unadj = NA_real_, upper_unadj = NA_real_, P_unadj = wt$p.value,
          OR_adj_subtype = NA_real_, lower_adj = NA_real_, upper_adj = NA_real_, P_adj = NA_real_,
          OR_adj_stroma = NA_real_, P_adj_stroma = NA_real_,
          HR_surv_adj = NA_real_, lower_surv_adj = NA_real_, upper_surv_adj = NA_real_, P_surv_adj = NA_real_,
          HR_surv_with_stroma = NA_real_, P_surv_with_stroma = NA_real_,
          median_diff = median(dd$sc[npos_flag], na.rm = TRUE) - median(dd$sc[!npos_flag], na.rm = TRUE)
        )
      }
    }
  }
}

rep_dt <- rbindlist(rep_rows)
fwrite(rep_dt, file.path(PATH$results, "sc_subscores_replication.csv"))
fwrite(rep_dt[score_type %in% c("Original bulk 100-gene", "sc-Filtered Epithelial 100", "sc-Strict Malignant 100")],
       file.path(PATH$results, "sc_epithelial_replication.csv"))

# ---- 6b. Deep validation of sc-Strict Malignant 100 in TCGA (+CMS+CRIS+EPIC all & within TCGA CMS1-4) ----
ptc <- as.data.table(co$tcga$pheno)[qc_outlier == FALSE]
ptc <- merge(ptc, epic_dt[cohort == "tcga", !"cohort"], by = "sample", sort = FALSE)
em_tc <- co$tcga$expr[, ptc$sample, drop = FALSE]
ptc <- as.data.frame(ptc)
ptc$sc_strict <- as.numeric(scale(score_set_ssgsea(em_tc, res_mal$up, res_mal$dn)))
ptc$N <- factor(ptc$n_status, levels = c("N0", "N+"))
ptc$T <- droplevels(factor(ptc$t_stage))
ptc$AGE <- as.numeric(ptc$age)
ptc$SEX <- factor(ptc$gender)
ptc$SITE <- factor(ptc$tissue_or_organ_of_origin)
ptc$CMS <- factor(ptc$cms_call, levels = c("CMS2", "CMS1", "CMS3", "CMS4", "Unclassified"))
ptc$CRIS <- factor(ptc$cris_call, levels = c("CRISC", "CRISA", "CRISB", "CRISD", "CRISE", "Unclassified"))
ptc$MSI_ALL <- factor(ifelse(!is.na(ptc$msi_official), ptc$msi_official,
                      ifelse(ptc$msi_pred %in% c("MSI", "MSS"), ptc$msi_pred, NA)), levels = c("MSS", "MSI"))
for (cc in c("CAFs", "Endothelial", "Macrophages", "CD8_Tcells", "CD4_Tcells", "Bcells")) {
  ptc[[paste0("z_", cc)]] <- as.numeric(scale(ptc[[cc]]))
}

deep_rows <- list()
fit_deep <- function(f, df, label) {
  d <- df[complete.cases(df[, all.vars(f)]), ]
  m <- glm(f, family = binomial, data = d)
  cf <- summary(m)$coefficients["sc_strict", ]
  data.table(cohort = "TCGA COAD+READ", model = label,
             n = nrow(d), n0 = sum(d$N == "N0"), n_pos = sum(d$N == "N+"),
             OR = exp(cf["Estimate"]),
             lower = exp(cf["Estimate"] - 1.96 * cf["Std. Error"]),
             upper = exp(cf["Estimate"] + 1.96 * cf["Std. Error"]),
             P = cf["Pr(>|z|)"])
}
deep_rows[[1]] <- fit_deep(N ~ sc_strict + T + AGE + SEX + SITE + MSI_ALL + CMS, ptc, "+Clin+MSI+CMS")
deep_rows[[2]] <- fit_deep(N ~ sc_strict + T + AGE + SEX + SITE + MSI_ALL + CMS + CRIS, ptc, "+Clin+MSI+CMS+CRIS")
deep_rows[[3]] <- fit_deep(N ~ sc_strict + T + AGE + SEX + SITE + MSI_ALL + CMS + CRIS + z_CAFs + z_Endothelial + z_Macrophages + z_CD8_Tcells + z_CD4_Tcells + z_Bcells, ptc, "+Clin+MSI+CMS+CRIS+EPIC all")
for (sub in c("CMS1", "CMS2", "CMS3", "CMS4")) {
  ds <- ptc[ptc$cms_call == sub, ]
  deep_rows[[length(deep_rows) + 1]] <- fit_deep(N ~ sc_strict + T + AGE + SEX, ds, paste0("Within TCGA ", sub))
}
deep_dt <- rbindlist(deep_rows)
deep_dt[grepl("^Within TCGA", model), P_BH := p.adjust(P, method = "BH")]
fwrite(deep_dt, file.path(PATH$results, "sc_strict_malignant_deep_tcga.csv"))
cat("\n=== Deep validation of sc-Strict Malignant 100 in TCGA ===\n")
print(deep_dt)

# ---- 7. Overlap of nodal program genes with TISCH2 ligand-receptor pathways ----
cci_all <- rbind(cbind(atlas = "CRC_GSE166555", c1), cbind(atlas = "CRC_EMTAB8107", c2))
cci_hit <- cci_all[ligand %in% prog$gene | receptor %in% prog$gene]
cci_hit[, matched_gene := fifelse(ligand %in% prog$gene, ligand, receptor)]
cci_hit[, matched_role := fifelse(ligand %in% prog$gene & receptor %in% prog$gene, "both",
                          fifelse(ligand %in% prog$gene, "ligand", "receptor"))]
cci_hit <- merge(cci_hit, origin_dt[, .(gene, direction, consensus_origin)],
                 by.x = "matched_gene", by.y = "gene", all.x = TRUE)
fwrite(cci_hit, file.path(PATH$results, "sc_cci_overlap.csv"))

cat("\n=== Key replication summary across score types ===\n")
print(rep_dt[cohort %in% c("GSE39582 discovery", "GSE39582 validation", "TCGA COAD+READ", "GSE41258"),
             .(cohort, score_type, r_str = round(r_stromal, 2), r_caf = round(r_epic_caf, 2),
               OR_u = round(OR_unadj, 2), P_u = signif(P_unadj, 2),
               OR_adj = round(OR_adj_subtype, 2), P_adj = signif(P_adj, 2),
               HR_s = round(HR_surv_adj, 2), P_s = signif(P_surv_adj, 2))])

save_session("18_single_cell_dissection")
cat("U4 18_single_cell_dissection.R complete.\n")
