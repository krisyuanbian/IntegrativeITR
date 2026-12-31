# Force all Gaussian fits to their iteration limit. Serial and parallel
# calls should each issue a single warning with the full count.
library(IntegrativeITR)
d <- simulate_itr(64, p=3, seed=329, distribution = "normal")
f <- suppressWarnings(fit_itr(d, kernel='rbf', lambda=.03, kappa=.3, maxit=1L))
run <- function(workers) {
  wrns <- character()
  out <- withCallingHandlers({
    b <- bootstrap_itr(f, d, B=4, workers=workers)
    a <- cv_itr(d, candidates=list(base=list(method="SepL")), kernel='rbf',
                lambda=.03, maxit=1L, refit=TRUE, outer=2, inner=2,
                folds=2, workers=workers)
    list(a=a, b=b)
  },warning=function(w) {
    if (grepl("BFGS fit(s) reached maxit",conditionMessage(w),fixed=TRUE)) {
      wrns <<- c(wrns,conditionMessage(w))
      invokeRestart('muffleWarning')
    } else stop(conditionMessage(w))
  })
  print(wrns)
  stopifnot(length(wrns)==2L, out$b$iteration_limits==24L, out$a$iteration_limits==18L)
  out
}
stopifnot(identical(run(1L),run(2L)))
cat('Serial and two-worker results and aggregate counts match\n')
