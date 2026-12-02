# 14_external_cox_finalize.R
# Install the guarded external Cox table as the final results file.
# The guard itself is documented in 13_external_cox_guard.R (GSE41258
# recurrence has no censored observations and is not estimable).

checked <- read.csv("results/external_cox_checked.csv", stringsAsFactors = FALSE)
write.csv(checked, "results/external_cox.csv", row.names = FALSE)
print(checked[, c("set", "outcome", "n", "events", "HR", "P", "note")])
