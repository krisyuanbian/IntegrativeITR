# Run against the existing nonlinear simulation code, never the data driver.
library(IntegrativeITR)
library(kernlab)
args <- commandArgs(trailingOnly = TRUE)
if (!length(args)) stop("Supply the path to Simulation/SK1-1/ITC.R")
ref <- new.env(parent = globalenv())
sys.source(args[1], envir = ref)
# Record the original BFGS status without changing the iteration budget.
limits <- 0L
ref$optim <- function(...) {
  out <- stats::optim(...)
  stopifnot(out$convergence %in% c(0L, 1L), all(is.finite(out$par)), is.finite(out$value))
  if (out$convergence == 1L) limits <<- limits + 1L
  out
}

check_kernel <- function(seed, n = c(60L, 80L)) {
  set.seed(seed)
  d <- list(ref$gen_data(n[1], 10, 1, 1), ref$gen_data(n[2], 10, 2, 1))
  train <- simulate_itr(n, seed = seed, scenario = "nonlinear", distribution = "normal")
  test <- simulate_itr(1000L, seed = seed + 819, scenario = "nonlinear",
                       distribution = "normal")
  X <- lapply(d, function(z) z[, 1:10])
  width <- vapply(X, ref$median_heuristic_sigma, numeric(1))
  K <- lapply(1:2, function(j) ref$KM(X[[j]], width[j]))
  lambda <- 0.05
  kappa <- 0.2
  kappa2 <- 0.1
  fit <- fit_itr(train, kernel = "rbf", lambda = lambda, kappa = kappa, kappa2 = kappa2)
  stopifnot(fit$protocol == "biometrics", fit$maxit == 100L,
            max(abs(fit$bandwidth - width)) < 1e-12)
  sep <- lapply(1:2, function(j)
    ref$solve_SepL(numeric(n[j]+1L), d[[j]], lambda, 13, 11, 12, 1:10, K[[j]]))
  do.call(rbind, lapply(1:2, function(j) {
    stopifnot(max(abs(d[[j]][, c(1:10,12,13)] - as.matrix(train[[j]]))) < 1e-12)
    other <- 3L - j
    ls <- ref$solve_IntLS(sep[[j]], d[[j]], lambda, kappa, 13, 11, 12, 1:10,
                          sep[[other]], K[[j]], d[[other]], width[other])
    lf <- ref$solve_IntLF(ls, d[[j]], lambda, kappa, kappa2, 13, 11, 12, 1:10,
                          sep[[other]], d[[other]], K[[j]], K[[other]],
                          width[j], width[other])
    G <- kernelMatrix(rbfdot(sigma = 1 / width[j]^2), as.matrix(test[[j]][, 1:10]), X[[j]])
    original <- cbind(1, G) %*% cbind(sep[[j]], ls, lf)
    current <- sapply(fit$methods, function(m)
      predict(fit, test[[j]], j, type = "score", method = m))
    # Evaluate the original loss formula at the package coefficients,
    # fixing the donor to the same package SepL solution for both.
    donor <- coef(fit, "SepL")[[other]]
    cross <- kernelMatrix(rbfdot(sigma = 1 / width[other]^2), X[[j]], X[[other]])
    donor_score <- drop(cbind(1, cross) %*% donor)
    same_point <- vapply(fit$methods, function(method) {
      z <- d[[j]]
      y <- z[, 13]
      if (method != "SepL")
        y <- y + kappa * z[, 11] * sign(z[, 12] * donor_score)
      r <- lm.wfit(cbind(1, X[[j]]), y, (1 - z[, 11]) / z[, 11])$residuals
      z[, 13] <- abs(r)
      z[, 12] <- z[, 12] * sign(r)
      b <- unname(coef(fit, method)[[j]])
      loss <- if (method == "IntLF") {
        ref$obj_func_IntLF(b, z, lambda, 13, 11, 12, 1:10, donor,
                           d[[other]], kappa2, K[[j]], K[[other]], width[j])
      } else ref$obj_func_SepL(b, z, lambda, 13, 11, 12, K[[j]])
      abs(as.numeric(loss) - fit$models[[j]][[method]]$objective)
    }, numeric(1))
    different <- (original > 0) != (current > 0)
    data.frame(seed = seed, study = j, method = fit$methods,
               agreement = 1 - colMeans(different), objective_error = same_point,
               max_changed_score = apply(abs(current) * different, 2, max),
               rmse = sqrt(colMeans((original - current)^2)))
  }))
}
result <- do.call(rbind, lapply(1235:1239, check_kernel))
print(result, row.names = FALSE)
print(aggregate(cbind(agreement, rmse) ~ method, result, mean))
print(c(max_objective_error = max(result$objective_error),
        max_abs_changed_score = max(result$max_changed_score)))
stopifnot(max(result$objective_error) < 1e-8, all(result$agreement == 1))

# Optional full tuning comparison with the original SK1-1 driver settings.
if ("--tune" %in% args) {
  tune_pair <- function(seed) {
    n <- 100L
    set.seed(seed)
    d <- lapply(1:2, function(j) ref$gen_data(n, 10, j, 1))
    train <- simulate_itr(n, seed = seed, scenario = "nonlinear",
                          distribution = "normal")
    test <- simulate_itr(1000, seed = seed + 5678L, scenario = "nonlinear",
                         distribution = "normal")
    X <- lapply(d, function(z) z[, 1:10])
    s <- vapply(X, ref$median_heuristic_sigma, numeric(1))
    K <- Map(ref$KM, X, s)
    lam <- c(.0001, .001, .01, .1, .2)
    kap <- c(0, .05, .1, .2, .5, 1, 1.5)
    seeds <- seed + c(666L, 6666L)
    ids <- lapply(seeds, function(i) { set.seed(i); sample(3, n, replace = TRUE) })
    fit <- fit_itr(train, kernel = "rbf", seed = seed)
    stopifnot(fit$protocol == "biometrics", fit$maxit == 100L,
              identical(unname(fit$folds), ids), max(abs(fit$bandwidth - s)) < 1e-12,
              all(vapply(fit$models, function(m)
                identical(m$SepL$grid, lam) && identical(m$IntLS$grid, kap) &&
                  identical(m$IntLF$grid, kap), logical(1))))
    sep <- lapply(1:2, function(j) {
      stopifnot(max(abs(d[[j]][, c(1:10, 12, 13)] - as.matrix(train[[j]]))) < 1e-12)
      set.seed(seeds[j])
      l <- ref$cv_SepL(d[[j]], 3, lam, 13, 11, 12, 1:10, s[j])
      list(l = l, b = ref$solve_SepL(numeric(n+1), d[[j]], l, 13, 11, 12, 1:10, K[[j]]))
    })
    do.call(rbind, lapply(1:2, function(j) {
      m <- 3L - j
      l <- sep[[j]]$l
      b <- sep[[j]]$b
      donor <- sep[[m]]$b
      set.seed(seeds[j])
      k <- ref$cv_IntLS(b, d[[j]], l, 3, kap, 13, 11, 12, 1:10, donor,
                        d[[m]], s[j], s[m])
      ls <- ref$solve_IntLS(b, d[[j]], l, k, 13, 11, 12, 1:10, donor,
                            K[[j]], d[[m]], s[m])
      set.seed(seeds[j])
      h <- ref$cv_IntLF(ls, d[[j]], l, k, 3, kap, 13, 11, 12, 1:10, donor,
                        d[[m]], K[[j]], K[[m]], s[j], s[m])
      lf <- ref$solve_IntLF(ls, d[[j]], l, k, h, 13, 11, 12, 1:10, donor,
                            d[[m]], K[[j]], K[[m]], s[j], s[m])
      G <- kernelMatrix(rbfdot(sigma = 1 / s[j]^2), as.matrix(test[[j]][, 1:10]), X[[j]])
      previous <- cbind(1, G) %*% cbind(b, ls, lf)
      current <- sapply(fit$methods, function(stage)
        predict(fit, test[[j]], j, type = "score", method = stage))
      data.frame(seed = seed, study = j, stage = fit$methods,
                 penalty_match = vapply(fit$models[[j]], function(x) x$penalty,
                                         numeric(1)) == c(l, k, h),
                 agreement = colMeans((previous > 0) == (current > 0)),
                 max_score_error = apply(abs(previous - current), 2L, max))
    }))
  }
  count <- if (length(args) >= 3L) as.integer(args[3L]) else 5L
  stopifnot(count > 0L)
  tuned <- do.call(rbind, lapply(1234L + seq_len(count), tune_pair))
  print(aggregate(cbind(penalty_match, agreement) ~ stage, tuned, mean))
  print(c(max_score_error = max(tuned$max_score_error),
          changed = sum(round(1000 * (1 - tuned$agreement))),
          total = 1000 * nrow(tuned)))
  stopifnot(all(tuned$penalty_match), all(tuned$agreement == 1))
}
cat("Reference fits reaching the original iteration limit (including tuning):", limits, "\n")
