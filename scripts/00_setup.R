# ============================================================
# 00_setup.R  —  公共设置、路径与辅助函数
# 方案：plan/analysis_plan.md  S1
# 随机种子 20261121（全流程统一）
# ============================================================
suppressPackageStartupMessages({
  library(data.table)
  library(limma)
})

SEED <- 20261121
set.seed(SEED)

ROOT <- normalizePath(file.path(dirname(sys.frame(1)$ofile %||% "."), ".."), mustWork = FALSE)
if (!dir.exists(file.path(ROOT, "scripts"))) ROOT <- normalizePath(".")

PATH <- list(
  geo        = file.path(ROOT, "结直肠癌数据", "GEO"),
  platform   = file.path(ROOT, "结直肠癌数据", "GEO", "platforms"),
  tcga       = file.path(ROOT, "结直肠癌数据", "TCGA 结直肠癌数据"),
  processed  = file.path(ROOT, "data", "processed"),
  results    = file.path(ROOT, "results"),
  figures    = file.path(ROOT, "figures"),
  logs       = file.path(ROOT, "logs")
)
for (p in PATH) dir.create(p, showWarnings = FALSE, recursive = TRUE)

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a

# ---- 读取 GEO series matrix ---------------------------------
read_series_matrix <- function(gz_path) {
  con <- gzfile(gz_path, "rt")
  on.exit(close(con))
  lines <- readLines(con, warn = FALSE)

  get_row <- function(pattern) {
    i <- grep(pattern, lines, fixed = FALSE)[1]
    if (is.na(i)) return(NULL)
    v <- strsplit(lines[i], "\t", fixed = TRUE)[[1]][-1]
    gsub('^"|"$', "", v)
  }
  gsm   <- get_row("^!Sample_geo_accession")
  title <- get_row("^!Sample_title")
  source <- get_row("^!Sample_source_name_ch1")

  chr_idx <- grep("^!Sample_characteristics_ch1", lines)
  chr_list <- lapply(chr_idx, function(i) {
    v <- strsplit(lines[i], "\t", fixed = TRUE)[[1]][-1]
    gsub('^"|"$', "", v)
  })
  n <- length(gsm)
  pheno <- data.frame(sample = gsm, title = title, source = source,
                      stringsAsFactors = FALSE)
  # 每个样本把若干条 "key: value" 展开成列
  kv_all <- lapply(seq_len(n), function(j) {
    kv <- character(0)
    for (v in chr_list) {
      cell <- v[j]
      if (is.na(cell) || !nzchar(cell)) next
      # 单行多条 "Key: val; Key: val" 的情形（如 GSE14333）
      parts <- if (grepl(";", cell) && lengths(regmatches(cell, gregexpr(":", cell))) >= 2) {
        strsplit(cell, ";\\s*")[[1]]
      } else cell
      for (p in parts) {
        key <- sub(":.*$", "", p)
        val <- sub("^[^:]*: ?", "", p)
        kv[key] <- val
      }
    }
    kv
  })
  keys <- unique(unlist(lapply(kv_all, names)))
  for (k in keys) {
    pheno[[k]] <- vapply(kv_all, function(x) if (k %in% names(x)) x[[k]] else NA_character_, character(1))
  }

  begin <- grep("^!series_matrix_table_begin", lines)[1]
  end   <- grep("^!series_matrix_table_end", lines)[1]
  expr <- fread(gz_path, skip = begin, nrows = end - begin - 2, header = TRUE,
                data.table = FALSE, check.names = FALSE)
  rn <- expr[[1]]
  expr <- as.matrix(expr[, -1, drop = FALSE])
  rownames(expr) <- rn
  colnames(expr) <- sub('^"|"$', "", colnames(expr))
  list(expr = expr, pheno = pheno)
}

# ---- 平台注释：探针 -> 基因符号（取第一个非空符号）----------
read_platform_genes <- function(gpl) {
  f <- file.path(PATH$platform, gpl, "annot", paste0(gpl, ".annot.gz"))
  con <- gzfile(f, "rt"); on.exit(close(con))
  lines <- readLines(con, warn = FALSE)
  b <- grep("^!platform_table_begin", lines)[1]
  e <- grep("^!platform_table_end", lines)[1]
  hdr <- strsplit(lines[b + 1], "\t", fixed = TRUE)[[1]]
  col_sym <- grep("^Gene symbol", hdr, value = FALSE)[1]
  if (is.na(col_sym)) stop("no Gene symbol column in ", gpl)
  tab <- fread(f, skip = b + 1, nrows = e - b - 2, header = TRUE,
               sep = "\t", data.table = FALSE, check.names = FALSE,
               fill = TRUE, quote = "")
  id <- tab[[1]]
  sym <- tab[[col_sym]]
  sym <- sub(" ?///.*$", "", as.character(sym))
  sym <- trimws(sym)
  sym[sym %in% c("", "---", "NA")] <- NA
  data.frame(probe = id, symbol = sym, stringsAsFactors = FALSE)
}

# ---- 探针折叠到基因：每个基因保留平均表达最高的探针 --------
collapse_probes <- function(expr, platform, tag = "") {
  ann <- read_platform_genes(platform)
  ann <- ann[!is.na(ann$symbol) & ann$probe %in% rownames(expr), ]
  m <- match(ann$probe, rownames(expr))
  e <- expr[m, , drop = FALSE]
  mu <- rowMeans(e, na.rm = TRUE)
  iqr <- apply(e, 1, IQR, na.rm = TRUE)
  ord <- order(ann$symbol, -mu, -iqr)
  ann <- ann[ord, ]; e <- e[ord, , drop = FALSE]
  keep <- !duplicated(ann$symbol)
  out <- e[keep, , drop = FALSE]
  rownames(out) <- ann$symbol[keep]
  attr(out, "mapping") <- data.frame(
    cohort = tag, platform = platform,
    probes_total = nrow(expr),
    probes_with_symbol = nrow(ann),
    genes_unique = nrow(out),
    mapping_rate = round(nrow(ann) / nrow(expr), 4),
    stringsAsFactors = FALSE)
  out
}

save_session <- function(tag) {
  f <- file.path(PATH$logs, paste0("session_", tag, ".txt"))
  capture.output(sessionInfo(), file = f)
}
