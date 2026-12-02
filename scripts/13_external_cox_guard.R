# 13_external_cox_guard.R
# A Cox model with no censored observations (events == n) has no estimable
# baseline hazard and its hazard ratio is not interpretable. Write a checked
# copy of the external Cox table with such rows masked.

p <- read.csv(".archive/superseded/external_cox_before_guard.csv", stringsAsFactors = FALSE)
bad <- !is.na(p$n) & !is.na(p$events) & p$events >= p$n
p$HR[bad] <- NA_real_
p$lower[bad] <- NA_real_
p$upper[bad] <- NA_real_
p$P[bad] <- NA_real_
if (!"note" %in% names(p)) p$note <- NA_character_
p$note[bad] <- "not estimable: no censored observations"

write.csv(p, "results/external_cox_checked.csv", row.names = FALSE)
print(p[, c("set", "outcome", "n", "events", "HR", "P", "note")])
