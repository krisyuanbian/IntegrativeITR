# Gao, Wang and Zeng (2024), supplementary Table A.3, linear FITR-IntL.
# Run with the installed version of IntegrativeITR from this source tree:
# Rscript --vanilla replication/gao.R gao-comparison.csv
# Arguments: optional summary CSV, number of repetitions, per-repetition CSV.
# Use 400 as the second argument to match the authors' repetition count.
# On macOS/Linux, set MC_CORES to run independent repetitions in parallel.
#
# Settings follow the authors' public simulation code where it and the paper
# differ. See https://github.com/DqGao/Fused-Individualized-Treatment-Rule
# (Code/FITRLinear.py). This is an independent R implementation. R's random
# number stream and optimization tolerances differ from NumPy and SciPy.
library(IntegrativeITR)
args <- commandArgs(trailingOnly = TRUE)
runs <- if (length(args) >= 2L) as.integer(args[2]) else 200L
cores <- if (.Platform$OS.type == "windows") 1L else as.integer(Sys.getenv("MC_CORES", "1"))
stopifnot(runs >= 1L, cores >= 1L)
n <- 200L
external_n <- 4L * n
test_n <- 100000L
rho <- (4:10) / 10
lambda_grid <- c(0.005, 0.01, 0.02, 0.05, 0.1, 0.2)
mu_grid <- c(0.1, 0.2, 0.5, 1, 2)
vars <- paste0("X", 1:10)

profiles <- function(size) {
  x <- matrix(runif(size * 10L, -1, 1), size, dimnames = list(NULL, vars))
  x[, 3] <- 0.8 * x[, 3] + 0.2 * x[, 1]
  x
}

# Vary only the slope for X2 in the secondary outcome across settings.
# The same patients, treatment assignments and errors are used for all rho.
training <- function(size) {
  x <- profiles(size)
  a <- sample(c(-1, 1), size, replace = TRUE)
  e <- matrix(rnorm(size * 2L), size) %*% chol(matrix(c(0.5, 0.2, 0.2, 0.5), 2))
  x1 <- x[, 1]
  x2 <- x[, 2]
  main1 <- 1 + 2 * x1 + x2^2 + x1 * x2
  main2 <- 1 + 2 * x1^2 + 1.5 * x2 + 0.5 * x1 * x2
  y1 <- main1 + 0.5 * a * (0.2 - x1 - 2 * x2) + e[, 1]
  y2 <- main2 + 0.8 * a * (0.2 - x1 - 2 * outer(x2, rho)) + e[, 2]
  list(x = x, a = a, y = y1, secondary = y2)
}

# The original cv_lam uses the primary sample size to index BOTH datasets.
# For fidelity, tune the auxiliary penalty on the first 200 of 800 records,
# then refit the secondary rule using the full external sample.
# This is specific to reproducing the released benchmark.
solver <- getFromNamespace(".gao_intl", "IntegrativeITR")
tune <- function(folds, d, lambda, mu = 0, score = rep(0, n), omega = 0) {
  k <- max(length(lambda), length(mu))
  lambda <- rep_len(lambda, k)
  mu <- rep_len(mu, k)
  fold_value <- vapply(1:4, function(fold) {
    i <- which(folds != fold)
    j <- which(folds == fold)
    x <- d$x[i, , drop = FALSE]
    a <- d$a[i]
    y <- d$y[i]
    p <- rep(0.5, length(i))
    secondary <- score[i]
    # Reuse the same solver as fit_gao_itr() inside tuning splits.
    b <- vapply(seq_len(k), function(l) {
      solver(x, a, y, p, secondary, omega, mu[l], lambda[l],
             intercept = TRUE)$coefficients
    }, numeric(ncol(x) + 1L))
    # At 1:1 randomization normalized IPW is the mean among matches.
    matches <- d$a[j] * (cbind(1, d$x[j, , drop = FALSE]) %*% b) > 0
    colSums(d$y[j] * matches) / colSums(matches)
  }, numeric(k))
  stopifnot(all(is.finite(fold_value)))
  which.max(rowMeans(fold_value))
}

# Following FITRLinear.py, the optimal, separate and fused rules are scored
# on three fresh samples of 100,000 patients. Only primary rewards are needed.
test_sample <- function() {
  x <- profiles(test_n)
  x1 <- x[, 1]
  x2 <- x[, 2]
  base <- 1 + 2 * x1 + x2^2 + x1 * x2 + rnorm(test_n, sd = sqrt(0.5))
  list(x = x, base = base, effect = 0.5 * (0.2 - x1 - 2 * x2))
}

evaluate <- function(beta, optimum, method) {
  dat <- test_sample()
  x <- dat$x
  primary <- dat$effect > 0
  predicted <- cbind(1, x) %*% beta > 0
  value <- colMeans(dat$base + (2 * predicted - 1) * dat$effect)
  accuracy <- colMeans(predicted == primary)
  agreement <- vapply(seq_along(rho), function(k) {
    secondary <- (0.2 - x[, 1] - 2 * rho[k] * x[, 2]) > 0
    mean(predicted[, if (ncol(predicted) == 1L) 1L else k] == secondary)
  }, numeric(1))
  # The published script truncates negative gaps before squaring.
  data.frame(rho, method, value, squared_gap = pmax(optimum - value, 0)^2,
             accuracy, agreement)
}

one_run <- function(id) {
  set.seed(seeds[id])
  d <- training(n)
  ext <- training(external_n)
  primary <- data.frame(d$x, A = d$a, p = 0.5, Y = d$y)
  secondary <- data.frame(ext$x, A = ext$a, p = 0.5)
  folds <- function() sample.int(4L, n, replace = TRUE)
  idx <- tune(folds(), d, lambda_grid)
  lambda <- lambda_grid[idx]
  alone <- fit_gao_itr(primary, vars, rep(0, n), omega = 0, mu = 0,
                       lambda = lambda, intercept = TRUE)
  residuals <- lm.fit(cbind(1, d$x), cbind(d$y, d$secondary))$residuals
  w <- cor(residuals)[1, -1]
  external_folds <- folds()
  fusion_folds <- folds()
  beta <- vapply(seq_along(rho), function(k) {
    ext$y <- ext$secondary[, k]
    secondary$Y <- ext$y
    idx2 <- tune(external_folds, ext, lambda_grid)
    rule <- fit_gao_itr(secondary, vars, rep(0, external_n), omega = 0, mu = 0,
                        lambda = lambda_grid[idx2], intercept = TRUE)
    # With a negative correlation, reversing the secondary score gives the
    # same signed adjustment while keeping the API's omega nonnegative.
    score <- sign(w[k]) * predict(rule, primary)
    omega <- abs(w[k])
    idx_mu <- tune(fusion_folds, d, lambda, mu_grid, score, omega)
    combined <- fit_gao_itr(primary, vars, score, omega, mu_grid[idx_mu],
                            lambda = lambda, intercept = TRUE)
    coef(combined)
  }, numeric(length(vars) + 1L))
  ref <- test_sample()
  optimum <- mean(ref$base + abs(ref$effect))
  out <- rbind(evaluate(coef(alone), optimum, "SepL"),
               evaluate(beta, optimum, "FITR-IntL"))
  data.frame(run = id, out)
}

set.seed(2022)
seeds <- sample.int(.Machine$integer.max, runs, replace = FALSE)
pieces <- parallel::mclapply(seq_len(runs), one_run, mc.cores = min(runs, cores),
                             mc.set.seed = FALSE)
stopifnot(all(vapply(pieces, is.data.frame, logical(1))))
raw <- do.call(rbind, pieces)
stopifnot(nrow(raw) == 2L * runs * length(rho),
          all(is.finite(as.matrix(raw[c("value", "squared_gap", "accuracy", "agreement")]))))
if (length(args) >= 3L) write.csv(raw, args[3], row.names = FALSE)
results <- aggregate(cbind(value, squared_gap, accuracy, agreement) ~ rho + method,
                     raw, mean)
results <- results[order(results$rho, results$method == "FITR-IntL"), ]
summary_table <- data.frame(rho = results$rho, n_primary = n, n_secondary = external_n,
                            replicates = runs, n_test = test_n, method = results$method,
                            value = results$value, rmse = sqrt(results$squared_gap),
                            accuracy = results$accuracy, agreement = results$agreement)
if (length(args)) write.csv(summary_table, args[1], row.names = FALSE)
print(summary_table, row.names = FALSE)
