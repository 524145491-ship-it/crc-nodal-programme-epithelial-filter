# ============================================================
# 23_reorder_supplementary_tables.R — Reorder Supplementary
# Tables S1–S16 strictly by order of first appearance in
# manuscript/main.md Results (contents unchanged; S3 and
# S12–S16 remain unchanged; S1, S2, S4–S11 cleanly remapped)
# ============================================================
source("scripts/00_setup.R")
source("scripts/mc_trace.R")
set.seed(SEED)

sup <- file.path(ROOT, "manuscript", "supplementary")
dir.create(sup, showWarnings = FALSE, recursive = TRUE)

# Remove obsolete pre-reordering filenames for the remapped tables
old_files <- c(
  "tableS1_program_genes.csv",
  "tableS2_robustness.csv",
  "tableS4_external.csv",
  "tableS5_permutation.csv",
  "tableS6_random_genesets.csv",
  "tableS7_extraction_batch.csv",
  "tableS8_extraction_sensitivity.csv",
  "tableS9_external_missingness.csv",
  "tableS10_cit_cms_concordance.csv",
  "tableS11_tcga_pfs_dss_cox.csv"
)
for (f in old_files) {
  fp <- file.path(sup, f)
  if (file.exists(fp)) file.remove(fp)
}

# Copy tables S1-S11 in exact order of first appearance in Results (including refreshed S3)
mapping <- list(
  c("cit_cms_concordance.csv",     "tableS1_cit_cms_concordance.csv"),
  c("program_genes.csv",           "tableS2_program_genes.csv"),
  c("within_cit.csv",              "tableS3_within_cit.csv"),
  c("robust_permutation_main.csv", "tableS4_permutation.csv"),
  c("tcga_pfs_dss_cox.csv",        "tableS5_tcga_pfs_dss_cox.csv"),
  c("external.csv",                "tableS6_external.csv"),
  c("external_missingness.csv",    "tableS7_external_missingness.csv"),
  c("robust_score_variants.csv",   "tableS8_robustness.csv"),
  c("robust_random_main.csv",      "tableS9_random_genesets.csv"),
  c("extraction_batch.csv",        "tableS10_extraction_batch.csv"),
  c("extraction_sensitivity.csv",  "tableS11_extraction_sensitivity.csv")
)

for (m in mapping) {
  src <- file.path(PATH$results, m[1])
  dst <- file.path(sup, m[2])
  stopifnot(file.exists(src))
  ok <- file.copy(src, dst, overwrite = TRUE)
  stopifnot(ok)
}

# Verify exactly 16 supplementary tables S1..S16 exist on disk
present <- sort(list.files(sup, pattern = "^tableS[0-9]+_.*\\.csv$"))
cat(sprintf("Supplementary CSV count: %d\n", length(present)))
stopifnot(length(present) == 16L)
for (i in 1:16) {
  hits <- grep(sprintf("^tableS%d_", i), present, value = TRUE)
  stopifnot(length(hits) == 1L)
  cat(sprintf("  S%-2d -> %s\n", i, hits[1]))
}
cat("23_reorder_supplementary_tables.R complete.\n")
