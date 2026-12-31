# Run with Rscript --vanilla replication/quickstart.R after installation.
# Source this file in an interactive R session to see the paired gain plot.
library(IntegrativeITR)

# Study 1 compares A with B. Study 2 compares B with C.
# Seed 1249 is a deliberately favorable teaching example. Only 2 of the
# 200 pairs gained at least 0.001 at each sharing step in both trials
# under the known simulation model. We evaluate on fresh data below.
make_pair <- function(n, seed) {
  d <- simulate_itr(n, rho = 0.9, seed = seed, distribution = "uniform")
  names(d) <- c("study1", "study2")
  d$study1$A <- ifelse(d$study1$A == 1, "B", "A")
  d$study2$A <- ifelse(d$study2$A == 1, "B", "C")
  d
}
train <- make_pair(c(100, 100), seed = 1249)
test <- make_pair(100000, seed = 103001)
model <- Y ~ X1 + X2 + X3 + X4 + X5 + X6 + X7 + X8 + X9 + X10
fit <- fit_itr(train, formula = model, shared_treatment = "B", seed = 1249)
penalties <- summary(fit)[c("study", "method", "parameter", "selected")]
penalties$selected <- sprintf("%.3f", penalties$selected)
print(penalties, row.names = FALSE)

# Apply each trial's rule to the first six patients in Study 1.
patients <- test$study1[1:6, paste0("X", 1:10)]
arms <- data.frame(study1 = predict(fit, patients, study = "study1"),
                   study2 = predict(fit, patients, study = "study2"))
print(arms)
stopifnot(all(arms$study1 %in% c("A", "B")), all(arms$study2 %in% c("B", "C")))

# Keep the other trial's rule at SepL and compare decisions about B.
baseline <- lapply(test, function(d) d[paste0("X", 1:10)])
agreement <- agreement_itr(fit, baseline)
agreement$agreement <- sprintf("%.1f%%", 100 * agreement$agreement)
print(agreement[c("study", "method", "both_shared", "target_only",
                  "donor_only", "neither_shared", "agreement")], row.names = FALSE)

# Estimate gains within each trial on its own independent participants.
gains <- gain_itr(fit, test, reference = "all")
gains$changes <- round(gains$n * gains$changed)
estimates <- c("gain", "gain_lower", "gain_upper")
out <- gains[c("study", "method", "reference", "changes", estimates, "status")]
out[estimates] <- lapply(out[estimates], function(x) sprintf("%.3f", x))
print(out, row.names = FALSE)

# Verify each contrast directly. With equal allocation, each estimated
# value is the mean outcome among matches to the randomized treatment.
stopifnot(nrow(gains) == 6L, all(gains$comparisons == 6L))
for (i in seq_len(nrow(gains))) {
  study <- gains$study[i]
  held <- test[[study]]
  rule <- predict(fit, held, study = study, method = gains$method[i])
  ref <- predict(fit, held, study = study, method = gains$reference[i])
  difference <- mean(held$Y[rule == held$A]) - mean(held$Y[ref == held$A])
  stopifnot(abs(gains$gain[i] - difference) < 1e-10,
            gains$changes[i] == sum(rule != ref))
}

if (interactive()) {
  plot_itr(fit, "gain", newdata = test, reference = "all")
}
