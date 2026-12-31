# Rscript --vanilla tools/compare-reference.R /path/to/Simulation/func.R 200
# Read the submitted simulation functions unchanged. Use the protocol and
# folds chosen by the installed package when given only the simulation seed.
library(IntegrativeITR)
args <- commandArgs(trailingOnly = TRUE)
if (!length(args)) stop("Supply the path to code_submission/Simulation/func.R")
ref <- new.env(parent = globalenv())
sys.source(args[1], envir = ref)

reference_fit <- function(data, seed) {
  r <- ref
  lambda <- c(.005, .01, .02, .05, .1, .2)
  grid <- c(0, .005, .01, .02, .05, .1, .2, .5, 1, 2)
  init <- numeric(11L)
  run_seed <- seed + c(666L, 6666L)
  sep <- lapply(1:2, function(j) {
    z <- data[[j]]
    set.seed(run_seed[j])
    lam <- r$cv_SepL(init, z, 3, lambda, 14, 12, 13, 1:11, 1)
    b <- r$solve_SepL(init, z, lam, 14, 12, 13, 1:11, 1)
    list(lam = lam, b = b)
  })
  lapply(1:2, function(j) {
    z <- data[[j]]
    other <- data[[3-j]]
    lam <- sep[[j]]$lam
    b <- sep[[j]]$b
    donor <- sep[[3-j]]$b
    set.seed(run_seed[j])
    s <- r$cv_IntLS(b, z, lam, 3, grid, 14, 12, 13, 1:11, 1, donor)
    ls <- r$solve_IntLS(b, z, lam, s, 14, 12, 13, 1:11, 1, donor)
    set.seed(run_seed[j])
    h <- r$cv_IntLF(ls, z, lam, s, 3, grid, 14, 12, 13, 1:11, 1, donor, other)
    lf <- r$solve_IntLF(ls, z, lam, s, h, 14, 12, 13, 1:11, 1, donor, other)
    list(beta = cbind(b, ls, lf), tuning = c(lam, s, h))
  })
}

compare <- function(seed, sizes = c(100, 100)) {
  set.seed(seed)
  x <- list(ref$gen_data(sizes[1], 11, 1, 1), ref$gen_data(sizes[2], 11, 2, 1))
  trials <- simulate_itr(sizes, seed = seed, distribution = "normal")
  for (j in 1:2)
    stopifnot(max(abs(x[[j]][, c(2:11, 13, 14)] - as.matrix(trials[[j]]))) < 1e-12)
  id <- lapply(1:2, function(j) {
    set.seed(seed + c(666, 6666)[j])
    sample(3, sizes[j], replace = TRUE)
  })
  old <- system.time(native <- reference_fit(x, seed))[["elapsed"]]
  new <- system.time(fit <- fit_itr(trials, seed = seed))[["elapsed"]]
  stopifnot(identical(fit$protocol, "biometrics"),
            identical(unname(fit$folds), id))
  # Check the decision boundary on fresh normal profiles. The historical
  # test draws for Web Table C.1 are reproduced by replication/biometrics.R.
  test <- simulate_itr(1000, seed = seed + 5678, distribution = "normal")
  err <- differences <- 0
  methods <- c("SepL", "IntLS", "IntLF")
  for (j in 1:2) {
    est <- fit$models[[j]]
    beta <- do.call(cbind, lapply(est, function(m) m$beta))
    tune <- vapply(est, function(m) m$penalty, numeric(1))
    stopifnot(identical(names(est), methods), identical(unname(tune), native[[j]]$tuning))
    err <- max(err, abs(beta - native[[j]]$beta))
    X <- cbind(1, as.matrix(test[[j]][, 1:10]))
    rules <- vapply(methods, function(m)
      predict(fit, test[[j]], study = j, type = "rule", method = m),
      numeric(nrow(X)))
    reference <- ifelse(X %*% native[[j]]$beta > 0, 1, -1)
    differences <- differences + sum(rules != reference)
  }
  if (err >= 1e-6 || differences > 0)
    stop(sprintf("Seed %d had maximum coefficient error %.3g and %d changed decisions.",
                 seed, err, differences))
  data.frame(seed = seed, n1 = sizes[1], n2 = sizes[2], max_abs_error = err,
             decisions = sum(vapply(test, nrow, integer(1))) * length(methods),
             changes = differences,
             reference_sec = old, package_sec = new)
}

# Warm up both implementations before timing. Set a second command-line
# argument to choose the number of matched, balanced comparisons.
reps <- if (length(args) > 1L) as.integer(args[2]) else 20L
stopifnot(reps >= 1L)
invisible(compare(1235))
results <- do.call(rbind, lapply(1234L + seq_len(reps), compare))
print(results, row.names = FALSE)
print(c(matched_penalties = 6L * nrow(results), decisions = sum(results$decisions),
        changes = sum(results$changes), max_error = max(results$max_abs_error),
        reference_median = median(results$reference_sec),
        package_median = median(results$package_sec),
        speed_ratio = median(results$reference_sec) / median(results$package_sec)))
print(compare(1238, c(100, 200)), row.names = FALSE)
