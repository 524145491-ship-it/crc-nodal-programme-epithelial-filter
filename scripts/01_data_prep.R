# ============================================================
# 01_data_prep.R  —  S1 数据读取与统一整理
# 输出：data/processed/{gse39582,gse41258,gse14333,gse17536,tcga}.rds
#       results/cohorts.csv（各队列入组与事件数）
#       results/probe_mapping.csv（探针映射率）
# ============================================================
source("scripts/00_setup.R")

log_step <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")

cnt <- function(x) sum(!is.na(x) & x %in% c("Y", "1", 1, TRUE, "Yes"))

# ---------------- GSE39582（GPL570，发现 + 内部验证）----------------
log_step("read GSE39582")
g <- read_series_matrix(file.path(PATH$geo, "GSE39582", "GSE39582_series_matrix.txt.gz"))
p <- g$pheno
cat("samples:", nrow(p), " probes:", nrow(g$expr), "\n")

keep <- grepl("primary", p$source, ignore.case = TRUE)
p <- p[keep, ]; ex <- g$expr[, keep, drop = FALSE]

p39 <- data.frame(
  sample    = p$sample,
  dataset   = ifelse(grepl("discovery", p$dataset, ignore.case = TRUE), "discovery", "validation"),
  stage     = suppressWarnings(as.integer(p$`tnm.stage`)),
  t_stage   = sub("^T", "", p$`tnm.t`),
  n_raw     = p$`tnm.n`,
  m_stage   = sub("^M", "", p$`tnm.m`),
  sex       = p$Sex,
  age       = suppressWarnings(as.numeric(p$`age.at.diagnosis (year)`)),
  location  = p$`tumor.location`,
  mmr       = p$`mmr.status`,
  cit       = p$`cit.molecularsubtype`,
  chemo     = p$`chemotherapy.adjuvant`,
  kras      = p$`kras.mutation`,
  braf      = p$`braf.mutation`,
  tp53      = p$`tp53.mutation`,
  rfs_time  = suppressWarnings(as.numeric(p$`rfs.delay`)),
  rfs_event = suppressWarnings(as.integer(p$`rfs.event`)),
  os_time   = suppressWarnings(as.numeric(p$`os.delay (months)`)),
  os_event  = suppressWarnings(as.integer(p$`os.event`)),
  stringsAsFactors = FALSE
)
# N0 与 N+（N1/N2 及原始标注为 N3、N+ 者按阳性计）
p39$n_status <- ifelse(p39$n_raw == "N0", "N0",
                ifelse(p39$n_raw %in% c("N1", "N2", "N3", "N+"), "N+", NA))
p39$n_stage  <- ifelse(p39$n_raw %in% c("N1", "N2"), p39$n_raw, NA)
p39$t_stage  <- factor(p39$t_stage, levels = c("1", "2", "3", "4"))
p39$mmr_bin  <- ifelse(p39$mmr == "dMMR", "dMMR", ifelse(p39$mmr == "pMMR", "pMMR", NA))

# 入排：I–III 期（按 TNM 分期定义即 M0；仅显式排除 M1）、N 可判
sel <- !is.na(p39$stage) & p39$stage %in% 1:3 & !(p39$m_stage %in% "1") & !is.na(p39$n_status)
sel[is.na(sel)] <- FALSE
p39s <- p39[sel, ]; ex39 <- ex[, sel, drop = FALSE]
cat("GSE39582 I-III primary:", nrow(p39s), " N0/N+:", sum(p39s$n_status == "N0"), "/", sum(p39s$n_status == "N+"), "\n")

map39 <- collapse_probes(ex39, "GPL570", "GSE39582")
gse39582 <- list(expr = map39, pheno = p39s, mapping = attr(map39, "mapping"),
                 all_primary = p39)
saveRDS(gse39582, file.path(PATH$processed, "gse39582.rds"))

# ---------------- GSE41258（GPL96，外部重演）----------------
log_step("read GSE41258")
g <- read_series_matrix(file.path(PATH$geo, "GSE41258", "GSE41258_series_matrix.txt.gz"))
p <- g$pheno
fup_key  <- grep("^fup status", names(p), value = TRUE)[1]
p41 <- data.frame(
  sample   = p$sample,
  tissue   = p$tissue,
  stage    = p$`group stage`,
  t_stage  = p$t,
  n_raw    = p$n,
  m_stage  = p$m,
  age      = suppressWarnings(as.numeric(p$age)),
  sex      = p$gender,
  location = p$`anatomic location`,
  msi      = p$`microsattelite instability`,
  p53      = p$`p53 mutation status`,
  fup_status = if (length(fup_key)) p[[fup_key]] else NA,
  fup_time = suppressWarnings(as.numeric(p$`fup interval`)),
  recurrence = p$recurrence,
  rec_time = suppressWarnings(as.numeric(p$`recurrence interval`)),
  stringsAsFactors = FALSE
)
p41$n_status <- ifelse(p41$n_raw == "0", "N0", ifelse(p41$n_raw %in% c("1", "2"), "N+", NA))
p41$t_stage  <- factor(p41$t_stage, levels = c("1", "2", "3", "4"))
p41$m_stage  <- as.character(p41$m_stage)
p41$msi_bin  <- ifelse(grepl("MSI-high", p41$msi), "MSI-H",
                ifelse(grepl("MSS", p41$msi), "MSS",
                ifelse(grepl("MSI-low", p41$msi), "MSI-L", NA)))
p41$recur_event <- ifelse(p41$recurrence == "Yes", 1L, ifelse(p41$recurrence == "No", 0L, NA))

sel41 <- p41$tissue == "Primary Tumor" & p41$stage %in% c("I", "II", "III") &
         !(p41$m_stage %in% "1") & !is.na(p41$n_status)
sel41[is.na(sel41)] <- FALSE
p41s <- p41[sel41, ]
ex41 <- g$expr[, p41s$sample, drop = FALSE]
# 原始信号 -> log2 -> quantile
ex41 <- log2(ex41 + 1)
ex41[!is.finite(ex41)] <- NA
ex41 <- normalizeBetweenArrays(ex41, method = "quantile")
cat("GSE41258 I-III primary:", nrow(p41s), " N0/N+:", sum(p41s$n_status == "N0"), "/", sum(p41s$n_status == "N+"),
    " recurrence events:", sum(p41s$recur_event == 1, na.rm = TRUE), "\n")
map41 <- collapse_probes(ex41, "GPL96", "GSE41258")
gse41258 <- list(expr = map41, pheno = p41s, mapping = attr(map41, "mapping"))
saveRDS(gse41258, file.path(PATH$processed, "gse41258.rds"))

# ---------------- GSE14333（GPL570，方向一致性）----------------
log_step("read GSE14333")
g <- read_series_matrix(file.path(PATH$geo, "GSE14333", "GSE14333_series_matrix.txt.gz"))
p <- g$pheno
p14 <- data.frame(
  sample = p$sample, dukes = p$DukesStage,
  age = suppressWarnings(as.numeric(p$Age_Diag)), sex = p$Gender,
  location = p$Location,
  dfs_time = suppressWarnings(as.numeric(p$DFS_Time)),
  dfs_cens = suppressWarnings(as.numeric(p$DFS_Cens)),
  ctx = p$AdjCTX, xrt = p$AdjXRT, stringsAsFactors = FALSE)
p14$dfs_event <- ifelse(is.na(p14$dfs_cens), NA, 1L - as.integer(p14$dfs_cens))
sel14 <- p14$dukes %in% c("A", "B", "C")
p14s <- p14[sel14, ]
ex14 <- collapse_probes(g$expr[, sel14, drop = FALSE], "GPL570", "GSE14333")
saveRDS(list(expr = ex14, pheno = p14s, mapping = attr(ex14, "mapping")),
        file.path(PATH$processed, "gse14333.rds"))
cat("GSE14333 A-C:", nrow(p14s), "\n")

# ---------------- GSE17536（GPL570，方向一致性）----------------
log_step("read GSE17536")
g <- read_series_matrix(file.path(PATH$geo, "GSE17536", "GSE17536_series_matrix.txt.gz"))
p <- g$pheno
p17 <- data.frame(
  sample = p$sample,
  stage = suppressWarnings(as.integer(p$ajcc_stage)),
  age = suppressWarnings(as.numeric(p$age)), sex = p$gender,
  dfs_time = suppressWarnings(as.numeric(p$dfs_time)),
  dfs_event = ifelse(grepl("^recurrence", p$`dfs_event (disease free survival; cancer recurrence)`), 1L,
                     ifelse(grepl("no recurrence", p$`dfs_event (disease free survival; cancer recurrence)`), 0L, NA)),
  stringsAsFactors = FALSE)
sel17 <- !is.na(p17$stage) & p17$stage %in% 1:3
p17s <- p17[sel17, ]
ex17 <- collapse_probes(g$expr[, sel17, drop = FALSE], "GPL570", "GSE17536")
saveRDS(list(expr = ex17, pheno = p17s, mapping = attr(ex17, "mapping")),
        file.path(PATH$processed, "gse17536.rds"))
cat("GSE17536 I-III:", nrow(p17s), "\n")

# ---------------- TCGA COAD + READ ----------------
log_step("read TCGA")
read_tcga <- function(proj_dir, clin_file, proj) {
  ex <- fread(file.path(PATH$tcga, proj_dir, "tpms01A_log2.txt"), data.table = FALSE, check.names = FALSE)
  rn <- ex[[1]]; ex <- as.matrix(ex[, -1, drop = FALSE]); rownames(ex) <- rn
  cl <- fread(file.path(PATH$tcga, clin_file), data.table = FALSE, check.names = FALSE)
  cl$barcode12 <- substr(cl$submitter_id, 1, 12)
  cl <- cl[!duplicated(cl$barcode12), ]   # 同一患者多诊断行只保留首行
  col12 <- substr(colnames(ex), 1, 12)
  m <- match(col12, cl$barcode12)
  keep <- !is.na(m)
  ex <- ex[, keep, drop = FALSE]; cl <- cl[m[keep], ]
  cl$sample <- colnames(ex); cl$cohort <- proj
  list(expr = ex, clin = cl)
}
coad <- read_tcga("结肠癌COAD", "结肠腺癌_clinical.csv", "COAD")
read_ <- read_tcga("直肠癌READ", "直肠腺癌_clinical.csv", "READ")
shared <- intersect(rownames(coad$expr), rownames(read_$expr))
ex_t <- cbind(coad$expr[shared, , drop = FALSE], read_$expr[shared, , drop = FALSE])
common_clin <- intersect(names(coad$clin), names(read_$clin))
cl_t <- rbind(coad$clin[, common_clin, drop = FALSE], read_$clin[, common_clin, drop = FALSE])
cl_t$stage_num <- NA_integer_
for (s in c("I", "II", "III", "IV")) cl_t$stage_num[grepl(paste0("^Stage ", s, "$|^Stage ", s, "[A-C]$"), cl_t$ajcc_pathologic_stage)] <- match(s, c("I", "II", "III", "IV"))
cl_t$n_raw <- cl_t$ajcc_pathologic_n
cl_t$n_status <- ifelse(grepl("^N0", cl_t$n_raw), "N0", ifelse(grepl("^N[12]", cl_t$n_raw), "N+", NA))
cl_t$t_stage <- factor(sub("[a-c]$", "", cl_t$ajcc_pathologic_t), levels = c("T1", "T2", "T3", "T4"))
cl_t$m_stage <- sub("[a-c]$", "", cl_t$ajcc_pathologic_m)
cl_t$age <- cl_t$age_at_diagnosis / 365.25
cl_t$os_time <- ifelse(cl_t$vital_status == "Dead", cl_t$days_to_death, cl_t$days_to_last_follow_up)
cl_t$os_event <- ifelse(cl_t$vital_status == "Dead", 1L, ifelse(cl_t$vital_status == "Alive", 0L, NA))
cl_t$location <- ifelse(cl_t$cohort == "READ", "rectum", tolower(cl_t$laterality))
sel_t <- cl_t$stage_num %in% 1:3 & cl_t$m_stage != "M1" & !is.na(cl_t$n_status)
sel_t[is.na(sel_t)] <- FALSE
cl_ts <- cl_t[sel_t, ]; ex_ts <- ex_t[, sel_t, drop = FALSE]
# 基因符号去重（取平均表达最高）
mu <- rowMeans(ex_ts, na.rm = TRUE); ord <- order(-mu)
ex_ts <- ex_ts[ord, ]; ex_ts <- ex_ts[!duplicated(rownames(ex_ts)), ]
cat("TCGA I-III:", nrow(cl_ts), " N0/N+:", sum(cl_ts$n_status == "N0"), "/", sum(cl_ts$n_status == "N+"),
    " deaths:", sum(cl_ts$os_event == 1, na.rm = TRUE), "\n")
tcga <- list(expr = ex_ts, pheno = cl_ts, mapping = data.frame(
  cohort = "TCGA", platform = "RNA-seq", probes_total = nrow(ex_t),
  probes_with_symbol = nrow(ex_t), genes_unique = nrow(ex_ts), mapping_rate = NA))
saveRDS(tcga, file.path(PATH$processed, "tcga.rds"))

# ---------------- 汇总表 ----------------
maps <- rbind(gse39582$mapping, gse41258$mapping,
              attr(ex14, "mapping"), attr(ex17, "mapping"), tcga$mapping)
fwrite(maps, file.path(PATH$results, "probe_mapping.csv"))

cohorts <- data.frame(
  cohort = c("GSE39582-discovery", "GSE39582-validation", "TCGA COAD+READ", "GSE41258", "GSE14333", "GSE17536"),
  platform = c("GPL570", "GPL570", "RNA-seq", "GPL96", "GPL570", "GPL570"),
  n = c(sum(p39s$dataset == "discovery"), sum(p39s$dataset == "validation"),
        nrow(cl_ts), nrow(p41s), nrow(p14s), nrow(p17s)),
  n0 = c(sum(p39s$dataset == "discovery" & p39s$n_status == "N0"),
         sum(p39s$dataset == "validation" & p39s$n_status == "N0"),
         sum(cl_ts$n_status == "N0"), sum(p41s$n_status == "N0"),
         sum(p14s$dukes %in% c("A", "B")), sum(p17s$stage < 3)),
  npos = c(sum(p39s$dataset == "discovery" & p39s$n_status == "N+"),
           sum(p39s$dataset == "validation" & p39s$n_status == "N+"),
           sum(cl_ts$n_status == "N+"), sum(p41s$n_status == "N+"),
           sum(p14s$dukes == "C"), sum(p17s$stage == 3)),
  stringsAsFactors = FALSE)
cohorts$events <- c(
  sum(p39s$rfs_event == 1 & p39s$dataset == "discovery", na.rm = TRUE),
  sum(p39s$rfs_event == 1 & p39s$dataset == "validation", na.rm = TRUE),
  sum(cl_ts$os_event == 1, na.rm = TRUE),
  sum(p41s$recur_event == 1, na.rm = TRUE),
  sum(p14s$dfs_event == 1, na.rm = TRUE),
  sum(p17s$dfs_event == 1, na.rm = TRUE))
cohorts$event_type <- c("RFS", "RFS", "OS", "recurrence", "DFS", "DFS")
fwrite(cohorts, file.path(PATH$results, "cohorts.csv"))

print(cohorts)
save_session("01_data_prep")
log_step("done")
