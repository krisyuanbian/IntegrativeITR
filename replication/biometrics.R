# Bian et al. (2026), Biometrics, https://doi.org/10.1093/biomtc/ujag083
# Web Table C.1, linear model, rho = 0.9, 100 participants in each trial.
# Historical replication only. Both samples retain the original X3 transformation.
# The package tutorial instead draws every covariate uniformly in both samples.
#
# Rscript --vanilla replication/biometrics.R --quick   # one simulated pair
# Rscript --vanilla replication/biometrics.R           # all 200 pairs
library(IntegrativeITR)

methods <- c("SepL", "IntLS", "IntLF")
quick <- "--quick" %in% commandArgs(trailingOnly = TRUE)

one_pair <- function(seed) {
  # The simulation driver uses normal training covariates and the same
  # replicate seed for generating the two trials and setting the CV folds.
  trials <- simulate_itr(n = c(100L, 100L), rho = 0.9, seed = seed,
                         distribution = "normal")
  fit <- fit_itr(trials, seed = seed)
  stopifnot(identical(fit$protocol, "biometrics"))
  if (quick) print(fit)

  # Reproduce the original test population. Draw only covariates, one
  # trial after the other, with no intervening treatment or outcome draws.
  set.seed(seed + 5678L, "Mersenne-Twister", "Inversion", "Rejection")
  bias <- lapply(1:2, function(j) {
    x <- matrix(runif(100000L * 10L, -1, 1), ncol = 10L)
    x[, 3] <- 0.8 * x[, 3] + 0.2 * x[, 1]
    colnames(x) <- paste0("X", 1:10)
    profiles <- as.data.frame(x)
    effect <- 0.2 - x[, 1] - c(2, 1.8)[j] * x[, 2]
    # With signed arms, the conditional mean is baseline + arm * effect.
    # The common baseline cancels in value(rule) - value(optimal).
    vapply(methods, function(m) {
      rule <- predict(fit, profiles, study = j, method = m, type = "rule")
      mean(rule * effect - abs(effect))
    }, numeric(1))
  })
  unlist(bias, use.names = FALSE)
}

seeds <- if (quick) 1235L else 1235:1434
values <- vapply(seeds, one_pair, numeric(6))
labels <- data.frame(trial = rep(1:2, each = 3), method = rep(methods, 2))
if (quick) {
  cat("One simulated pair. Value differences use 100,000 fresh profiles per trial.\n")
  print(data.frame(labels, value_minus_optimal = values[, 1]), row.names = FALSE)
} else {
  # The quantiles summarize variation across training replicates.
  estimates <- t(apply(values, 1, function(v)
    c(mean_bias = mean(v), sd = sd(v), q025 = quantile(v, 0.025, names = FALSE),
      q975 = quantile(v, 0.975, names = FALSE))))
  published <- rbind(
    c(-0.112, 0.087, -0.360, -0.022),
    c(-0.095, 0.067, -0.281, -0.022),
    c(-0.092, 0.064, -0.266, -0.020),
    c(-0.188, 0.131, -0.490, -0.038),
    c(-0.154, 0.110, -0.402, -0.031),
    c(-0.142, 0.102, -0.399, -0.028)
  )
  print(data.frame(labels, round(estimates, 3)), row.names = FALSE)
  if (!all(round(estimates, 3) == published))
    stop("The six Web Table C.1 rows did not all match at three decimals.")
  cat("All six checked rows of Web Table C.1 matched at three decimals.\n")
}
