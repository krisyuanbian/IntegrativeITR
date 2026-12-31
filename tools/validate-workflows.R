# Rscript tools/validate-workflows.R 30
# Retain the normal training and evaluation design of the archived benchmark.
library(IntegrativeITR)
args <- commandArgs(trailingOnly = TRUE)
B <- if (length(args)) as.integer(args[1]) else 30L
one <- function(seed, scenario) {
  curved <- scenario == "nonlinear"
  gen <- function(n, i) {
    if (curved) return(simulate_itr(n, p = 5, seed = i, scenario = "nonlinear",
                                    distribution = "normal"))
    simulate_itr(n, p = 5, seed = i, distribution = "normal",
                 rho = switch(scenario, aligned = 1, weak = .1, opposed = -1))
  }
  train <- gen(c(100, 140), seed)
  test <- gen(500, 100000L + seed)
  f <- fit_itr(train, standardize = TRUE, kernel = if (curved) "rbf" else "linear",
               lambda = c(.02, .05, .1), kappa = c(0, .2, 1), seed = seed)
  diag <- borrowing_itr(f, test)
  diag$seed <- seed
  diag$scenario <- scenario
  diag$regret <- diag$accuracy <- NA_real_
  for (j in 1:2) {
    d <- test[[j]]
    rho <- if (j == 1) 1 else switch(scenario, aligned = 1, weak = .1, opposed = -1)
    effect <- if (curved) exp(d$X1) + exp(d$X2) - c(2.2, 2.3)[j] else
      0.2 - d$X1 - 2 * rho * d$X2
    for (m in f$methods) {
      rows <- diag$study == names(train)[j] & diag$method == m
      err <- (predict(f, d, j, type = "score", method = m) > 0) != (effect > 0)
      diag$regret[rows] <- mean(2 * abs(effect) * err)
      diag$accuracy[rows] <- mean(!err)
    }
    if (!curved) {
      # Only a remote linear summary crosses to the target trial.
      g <- fit_itr(train[j], donor = export_itr(f, 3 - j), standardize = TRUE,
                   folds = f$folds[j], lambda = c(.02, .05, .1), kappa = c(0, .2, 1))
      stopifnot(identical(coef(g)[, 1], coef(f, "IntLS")[, j]))
    }
  }
  diag
}
scenarios <- c("aligned", "weak", "opposed", "nonlinear")
out <- do.call(rbind, lapply(scenarios, function(scenario)
  do.call(rbind, lapply(3000L + seq_len(B), one, scenario = scenario))))
stopifnot(nrow(out) == 24L * B, all(is.finite(out$gain)))
print(aggregate(cbind(accuracy, regret, gain, changed) ~ scenario + method,
                data = out, FUN = mean), digits = 5)
cat(B * 4L, "study pairs,", B * 6L, "summary checks,",
    sum(out$n), "held-out recommendations\n")
