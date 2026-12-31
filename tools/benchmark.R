# Run from the repository root after installation. Workers are local.
library(IntegrativeITR)
options(warn = 2)
d <- simulate_itr(c(110, 140), p = 5, seed = 721)
settings <- list(studies = d, standardize = TRUE, lambda = c(.02, .05, .1),
                 kappa = c(0, .1, .5), seed = 425)
f <- do.call(fit_itr, settings)
measure <- function(label, fun, reps = 3L) {
  invisible(fun())
  elapsed <- replicate(reps, unname(system.time(fun(), gcFirst = TRUE)["elapsed"]))
  cat(sprintf("%s median %.3f s, range %.3f to %.3f s\n",
              label, median(elapsed), min(elapsed), max(elapsed)))
}
fit <- function() do.call(fit_itr, settings)
gaussian <- function() do.call(fit_itr, c(settings, list(kernel = "rbf")))
nested <- function(workers = 1L) do.call(cv_itr, c(settings, list(
  candidates = list(separate = list(method = "SepL"), full = list(),
                    sparse = list(loss = "logit.lasso")),
  outer = 4L, inner = 2L, folds = 2L, workers = workers)))
boot <- function(workers = 1L) bootstrap_itr(f, d, B = 20L, seed = 47,
                                            profiles = d, workers = workers)
cat(R.version.string, R.version$platform, "\n")
measure("Linear fit", fit)
measure("Gaussian fit", gaussian)
measure("Nested CV", nested)
measure("Bootstrap B=20", boot)
if ("--parallel" %in% commandArgs(trailingOnly = TRUE)) {
  set.seed(41)
  state <- .Random.seed
  for (fn in list(nested, boot)) {
    serial <- fn()
    parallel_run <- fn(2L)
    stopifnot(identical(serial, parallel_run), identical(state, .Random.seed))
  }
  old <- RNGkind()
  RNGkind("L'Ecuyer-CMRG")
  set.seed(23)
  before <- .Random.seed
  stopifnot(identical(nested(), nested(2L)), identical(before, .Random.seed))
  do.call(RNGkind, as.list(old))
  cat("One- and two-worker outputs identical. RNG restored.\n")
  measure("Nested CV (2 workers)", function() nested(2L))
  measure("Bootstrap B=20 (2 workers)", function() boot(2L))
  # A larger workload includes worker startup and repeated eigendecompositions.
  nonlinear <- gaussian()
  timed <- function(workers) {
    sec <- system.time(ans <- bootstrap_itr(nonlinear, d, B = 40L, seed = 92,
                                            workers = workers))[["elapsed"]]
    cat(sprintf("Gaussian bootstrap B=40 (%d workers) %.3f s\n", workers, sec))
    ans
  }
  stopifnot(identical(timed(1L), timed(2L)))
}
