library(IntegrativeITR)
fails <- function(x) inherits(try(force(x), silent = TRUE), "try-error")
warns <- function(expr, pattern) {
  hit <- FALSE
  withCallingHandlers(expr, warning = function(w) {
    if (grepl(pattern, conditionMessage(w))) {
      hit <<- TRUE
      invokeRestart("muffleWarning")
    }
  })
  hit
}
d <- lapply(simulate_itr(100, p = 3, seed = 4), function(x) {
  x$rare <- rep(0:1, c(98, 2))
  x
})
f <- fit_itr(d, lambda = .05, kappa = .1, maxit = 5000L)
b <- bootstrap_itr(f, d, B = 12)
stopifnot(b$successful == 12L, b$maxit == 5000L,
          any(b$coefficients["rare", , ] == 0), all(is.finite(b$se)))
bad <- d
bad[[1]]$Y[1] <- bad[[1]]$Y[1] + 1
stopifnot(fails(bootstrap_itr(f, bad, B = 2)),
          fails(bootstrap_itr(f, lapply(d, function(x) x[100:1, ]), B = 2)))
cv <- cv_itr(d, outer = 3, inner = 2, folds = 2, lambda = .05, kappa = .1)
stopifnot(all(is.finite(cv$predictions$score)))
# The donor may have a category absent from the target. Its indicator
# cannot affect the target score even under the IntLF agreement penalty.
fac <- lapply(d, function(x) transform(x, group = factor(rare, levels = 0:2)))
fac[[2]]$group[1] <- "2"
for (kernel in c("linear", "rbf")) {
  fit <- fit_itr(fac, Y ~ X1 + X2 + group, standardize = TRUE, kernel = kernel,
                 lambda = .05, kappa = .1)
  twin <- fac[[1]][c(1,1), ]
  twin$group[2] <- "2"
  if (kernel == "linear") stopifnot(coef(fit)["group=2",1] == 0)
  stopifnot(abs(diff(predict(fit, twin, 1, "score"))) < 1e-10)
}
stopifnot(fails(fit_itr(transform(d[[1]], rare = 0))))
wrong <- transform(d[[1]], prob = .75)
stopifnot(warns(fit_itr(wrong, probability = "prob", lambda = .1), "observed-arm"),
          identical(observed_probability(c(1,-1), .75), c(.75,.25)),
          isTRUE(all.equal(observed_probability(c("a","b"), c(.25,.6), "b"), c(.75,.6))),
          fails(observed_probability(c(1,2,3), .5)))
# A local seed fixes both generator and sample kind. Restore the caller.
check_rng <- function() {
  kinds <- RNGkind()
  on.exit(do.call(RNGkind, as.list(kinds)))
  a <- fit_itr(d, lambda = c(.05,.1), kappa = .1)
  suppressWarnings(RNGkind("L'Ecuyer-CMRG", "Box-Muller", "Rounding"))
  suppressWarnings(set.seed(21))
  old <- .Random.seed
  z <- fit_itr(d, lambda = c(.05,.1), kappa = .1)
  stopifnot(identical(old, .Random.seed), identical(a$folds,z$folds))
}
check_rng()
a <- simulate_itr(50, seed = 12, scenario = "nonlinear")
z <- simulate_itr(50, seed = 12, scenario = "nonlinear", tau = 2.5)
stopifnot(identical(a[[1]], z[[1]]),
          max(abs(z[[2]]$Y - a[[2]]$Y + .2*a[[2]]$A)) < 1e-10,
          warns(simulate_itr(10, rho = .7, scenario = "nonlinear"), "rho"),
          all(abs(simulate_itr(60, p = 3, seed = 23, distribution = "uniform")[[1]][,1:3]) <= 1))

# Verify each training and test draw, including the common X3 transformation.
check_uniform <- function(n, seed) {
  p <- 10L
  d <- simulate_itr(n, p = p, seed = seed)
  stopifnot(identical(d, simulate_itr(n, p = p, seed = seed, distribution = "uniform")))
  set.seed(seed, "Mersenne-Twister", "Inversion", "Rejection")
  for (j in 1:2) {
    x <- matrix(runif(n[j] * p, -1, 1), nrow = n[j])
    x[, 3L] <- 0.8 * x[, 3L] + 0.2 * x[, 1L]
    stopifnot(identical(unname(as.matrix(d[[j]][paste0("X", seq_len(p))])), x))
    # Advance through assignments and outcome noise before drawing study 2.
    rbinom(n[j], 1, 0.5)
    rnorm(n[j])
  }
}
check_uniform(c(100L, 300L), 1236L)
check_uniform(c(700L, 800L), 103001L)
