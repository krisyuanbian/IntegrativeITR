# Reproduces the published simulation results of Bian et al. (2026) with the package. Adapted from the independent review.
# Needs IntegrativeITR only. All data are synthetic. Seeds, folds, grids and test draws follow the author's run.R files.
#
#   (no option)  linear, rho = 0.9, n1 = n2 = 100: matches Web Table C.1 to three decimals (under a minute)
#   --all        every published linear setting (a few minutes)
#   --nonlinear  Gaussian SepL, tau = 2.3, n1 = n2 = 100, original SK1-1 test design
library(IntegrativeITR)
args <- commandArgs(TRUE)
reps <- 200L
methods <- c("SepL", "IntLS", "IntLF")

original_folds <- function(seed, n) lapply(1:2, function(j) {
  set.seed(seed + c(666, 6666)[j])
  sample(3, n[j], replace = TRUE)
})
original_tests <- function(seed, draw, size) {   # Study 1 is drawn first, then Study 2, as in run.R
  set.seed(seed + 5678)
  lapply(1:2, function(j) {
    x <- matrix(draw(size * 10), size, dimnames = list(NULL, paste0("X", 1:10)))
    x[, 3] <- .8 * x[, 3] + .2 * x[, 1]
    x
  })
}
value_lost <- function(score, effect) colMeans(2 * abs(effect) * ((as.matrix(score) > 0) != (effect > 0)))
show <- function(x) sprintf("-%.3f %.3f -%.3f -%.3f", mean(x), sd(x), quantile(x, .975), quantile(x, .025))
uniform <- function(n) runif(n, -1, 1)

if ("--nonlinear" %in% args) {
  published <- c("0.374 (0.187)", "0.526 (0.208)")
  profiles <- 100000L
  batches <- split(seq_len(profiles), ceiling(seq_len(profiles) / 10000L))
  # Count the original 100-iteration stops across final and tuning fits.
  limits <- 0L
  lost <- sapply(seq_len(reps), function(i) {
    seed <- 1234L + i
    d <- simulate_itr(c(100, 100), seed = seed, scenario = "nonlinear",
                      distribution = "normal")
    f <- withCallingHandlers(fit_itr(d, method = "SepL", kernel = "rbf", seed = seed),
      warning = function(w) {
        if (grepl("BFGS fit(s) reached maxit", conditionMessage(w), fixed = TRUE))
          invokeRestart("muffleWarning")
      })
    limits <<- limits + f$iteration_limits
    stopifnot(f$protocol == "biometrics", f$maxit == 100L,
              identical(unname(f$folds), original_folds(seed, c(100, 100))))
    test <- original_tests(seed, rnorm, profiles)
    vapply(1:2, function(j) {
      effect <- exp(test[[j]][, 1]) + exp(test[[j]][, 2]) - c(2.2, 2.3)[j]
      # Batch scoring only after drawing both matrices in their original order.
      score <- unlist(lapply(batches, function(rows)
        predict(f, as.data.frame(test[[j]][rows, ]), j, "score")), use.names = FALSE)
      value_lost(score, effect)
    }, numeric(1))
  })
  cat("Nonlinear, tau = 2.3, SepL. Mean loss of value (SD)\n")
  observed <- sprintf("%.3f (%.3f)", rowMeans(lost), apply(lost, 1L, sd))
  for (j in 1:2) cat(sprintf("  Study %d   Biometrics defaults %s | published %s\n",
                            j, observed[j], published[j]))
  cat("Matching summaries to three decimals:", sum(observed == published), "of 2\n")
  cat("BFGS fits reaching the original iteration limit (including tuning):", limits, "\n")
  stopifnot(all(is.finite(lost)), all(observed == published))
  quit(save = "no")
}

settings <- data.frame(rho = .9, n2 = 100)
if ("--all" %in% args) settings <- rbind(expand.grid(n2 = c(100, 200, 300), rho = c(.9, .7, .5))[2:1], data.frame(rho = .3, n2 = 100))
draws <- list("U(-1,1)" = uniform, "N(0,1)" = rnorm)
lost <- array(NA_real_, c(nrow(settings), 2, 2, 3, reps))   # setting, test draw, study, method, replicate
for (i in seq_len(reps)) {
  seed <- 1234 + i
  tests <- lapply(draws, function(draw) original_tests(seed, draw, 1e5))
  for (s in seq_len(nrow(settings))) {
    n <- c(100, settings$n2[s])
    rho <- settings$rho[s]
    f <- fit_itr(simulate_itr(n, rho = rho, seed = seed,
                              distribution = "normal"), folds = original_folds(seed, n))
    for (j in 1:2) {
      b <- sapply(f$models[[j]], function(m) m$beta)
      for (k in 1:2) {
        x <- tests[[k]][[j]]
        effect <- .2 - x[, 1] - 2 * (if (j == 1) 1 else rho) * x[, 2]
        lost[s, k, j, , i] <- value_lost(cbind(1, x) %*% b, effect)
      }
    }
  }
}
published <- c("-0.112 0.087 -0.360 -0.022", "-0.095 0.067 -0.281 -0.022", "-0.092 0.064 -0.266 -0.020",
               "-0.188 0.131 -0.490 -0.038", "-0.154 0.110 -0.402 -0.031", "-0.142 0.102 -0.399 -0.028")
for (s in seq_len(nrow(settings))) {
  cat(sprintf("\nLinear, rho = %.1f, n1 = 100, n2 = %d. Mean bias, SD, 2.5%% and 97.5%% quantiles, then RMSE\n", settings$rho[s], settings$n2[s]))
  for (j in 1:2) for (m in 1:3) {
    r <- lapply(1:2, function(k) lost[s, k, j, m, ])
    cat(sprintf("  V%d %-5s  U(-1,1) test: %s  [%.3f]   N(0,1) test: %s  [%.3f]\n", j, methods[m],
      show(r[[1]]), sqrt(mean(r[[1]]^2)), show(r[[2]]), sqrt(mean(r[[2]]^2))))
  }
  if (s == 1) {
    same <- sapply(1:6, function(q) show(lost[1, 1, (q - 1) %/% 3 + 1, (q - 1) %% 3 + 1, ]) == published[q])
    stopifnot(all(same))
    cat("  Rows identical to Web Table C.1 with U(-1,1) test data:", sum(same), "of 6\n")
  }
}
