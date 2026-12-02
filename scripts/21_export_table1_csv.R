# ============================================================
# 21_export_table1_csv.R — Export reproducible CSV backing Table 1
# (cohort sample sizes, MSI/dMMR%, CMS1-4%, events, median observed time)
# ============================================================
source("scripts/00_setup.R")
source("scripts/mc_trace.R")
set.seed(SEED)
suppressPackageStartupMessages({ library(data.table) })

co <- readRDS(file.path(PATH$processed, "scored_upgraded.rds"))
master_df <- rbindlist(lapply(names(co), function(nm) {
  d <- as.data.table(co[[nm]]$pheno)[!is.na(qc_outlier) & qc_outlier == FALSE, .(sample)]
  d[, cohort := nm]
  d
}))
master_df <- mc_checkpoint(as.data.frame(master_df), "纳入：读入全5队列质控后统一分型总表", id = "sample")

g39 <- co$gse39582$pheno[!is.na(co$gse39582$pheno$qc_outlier) & !co$gse39582$pheno$qc_outlier, ]
dis <- g39[g39$dataset == "discovery", ]
val <- g39[g39$dataset == "validation", ]
tc  <- co$tcga$pheno[!is.na(co$tcga$pheno$qc_outlier) & !co$tcga$pheno$qc_outlier, ]
p41 <- co$gse41258$pheno[!is.na(co$gse41258$pheno$qc_outlier) & !co$gse41258$pheno$qc_outlier, ]
p14 <- co$gse14333$pheno[!is.na(co$gse14333$pheno$qc_outlier) & !co$gse14333$pheno$qc_outlier, ]
p17 <- co$gse17536$pheno[!is.na(co$gse17536$pheno$qc_outlier) & !co$gse17536$pheno$qc_outlier, ]

cms_pct <- function(x, cls) round(100 * sum(x == cls, na.rm = TRUE) / length(x), 1)
t1_csv <- data.table(
  cohort = c("GSE39582 discovery", "GSE39582 validation", "TCGA COAD+READ", "GSE41258", "GSE14333", "GSE17536"),
  platform = c("GPL570", "GPL570", "RNA-seq", "GPL96", "GPL570", "GPL570"),
  n = c(nrow(dis), nrow(val), nrow(tc), nrow(p41), nrow(p14), nrow(p17)),
  n0 = c(sum(dis$n_status == "N0"), sum(val$n_status == "N0"), sum(tc$n_status == "N0"),
         sum(p41$n_status == "N0"), sum(p14$dukes != "C"), sum(p17$stage != "3")),
  n_pos = c(sum(dis$n_status == "N+"), sum(val$n_status == "N+"), sum(tc$n_status == "N+"),
            sum(p41$n_status == "N+"), sum(p14$dukes == "C"), sum(p17$stage == "3")),
  msi_nonmissing_n = c(sum(!is.na(dis$mmr_bin)), sum(!is.na(val$mmr_bin)),
                       sum(!is.na(tc$msi_official)), sum(!is.na(p41$msi_bin)), 0L, 0L),
  dmmr_msi_pct = c(
    round(100 * sum(dis$mmr_bin == "dMMR", na.rm = TRUE) / sum(!is.na(dis$mmr_bin)), 1),
    round(100 * sum(val$mmr_bin == "dMMR", na.rm = TRUE) / sum(!is.na(val$mmr_bin)), 1),
    round(100 * sum(tc$msi_official == "MSI", na.rm = TRUE) / sum(!is.na(tc$msi_official)), 1),
    round(100 * sum(p41$msi_bin == "MSI-H", na.rm = TRUE) / sum(!is.na(p41$msi_bin)), 1),
    NA_real_, NA_real_
  ),
  cms1_pct = c(cms_pct(dis$cms_call, "CMS1"), cms_pct(val$cms_call, "CMS1"), cms_pct(tc$cms_call, "CMS1"),
               cms_pct(p41$cms_call, "CMS1"), cms_pct(p14$cms_call, "CMS1"), cms_pct(p17$cms_call, "CMS1")),
  cms2_pct = c(cms_pct(dis$cms_call, "CMS2"), cms_pct(val$cms_call, "CMS2"), cms_pct(tc$cms_call, "CMS2"),
               cms_pct(p41$cms_call, "CMS2"), cms_pct(p14$cms_call, "CMS2"), cms_pct(p17$cms_call, "CMS2")),
  cms3_pct = c(cms_pct(dis$cms_call, "CMS3"), cms_pct(val$cms_call, "CMS3"), cms_pct(tc$cms_call, "CMS3"),
               cms_pct(p41$cms_call, "CMS3"), cms_pct(p14$cms_call, "CMS3"), cms_pct(p17$cms_call, "CMS3")),
  cms4_pct = c(cms_pct(dis$cms_call, "CMS4"), cms_pct(val$cms_call, "CMS4"), cms_pct(tc$cms_call, "CMS4"),
               cms_pct(p41$cms_call, "CMS4"), cms_pct(p14$cms_call, "CMS4"), cms_pct(p17$cms_call, "CMS4")),
  events_primary = c(sum(dis$rfs_event == 1, na.rm = TRUE), sum(val$rfs_event == 1, na.rm = TRUE),
                     sum(tc$pfs_event == 1, na.rm = TRUE), sum(p41$recur_event == 1, na.rm = TRUE),
                     sum(p14$dfs_event == 1, na.rm = TRUE), sum(p17$dfs_event == 1, na.rm = TRUE)),
  events_os_gdc = c(NA_integer_, NA_integer_, sum(tc$os_event == 1, na.rm = TRUE), NA_integer_, NA_integer_, NA_integer_),
  events_os_pancan = c(NA_integer_, NA_integer_, sum(grepl("^1:", tc$pan_os_status_raw), na.rm = TRUE), NA_integer_, NA_integer_, NA_integer_),
  time_nonmissing_n = c(sum(!is.na(dis$rfs_time)), sum(!is.na(val$rfs_time)),
                        sum(!is.na(tc$pfs_months)), sum(!is.na(p41$fup_time)),
                        sum(!is.na(p14$dfs_time)), sum(!is.na(p17$dfs_time))),
  median_observed_months = c(
    round(median(dis$rfs_time, na.rm = TRUE), 1),
    round(median(val$rfs_time, na.rm = TRUE), 1),
    round(median(tc$pfs_months, na.rm = TRUE), 1),
    round(median(p41$fup_time, na.rm = TRUE), 1),
    round(median(p14$dfs_time, na.rm = TRUE), 1),
    round(median(p17$dfs_time, na.rm = TRUE), 1)
  )
)
fwrite(t1_csv, file.path(PATH$results, "table1_cohorts.csv"))
print(t1_csv)
