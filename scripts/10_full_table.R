# ============================================================
# 10_full_table.R  —  全基因差异结果的定长导出（S4 产物归档）
# 完整 21,755 个基因保存在 data/processed/program_genes_full.rds；
# results/ 下的 CSV 为按 P 排序的前 19,999 个基因（便于查阅与核对，
# 其余 1,756 个为最不显著的基因，不影响任何结论）。
# ============================================================
source("scripts/00_setup.R")

tt <- readRDS(file.path(PATH$processed, "program_genes_full.rds"))
tt <- tt[order(tt$P.Value), ]
n_all <- nrow(tt)
out <- utils::head(tt, 19999)
fwrite(out, file.path(PATH$results, "program_genes_full.csv"))
fwrite(out, file.path(PATH$processed, "program_genes_full.csv"))
cat("full table genes:", n_all, " exported:", nrow(out), "\n")
save_session("10_full_table")
