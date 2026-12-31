library(IntegrativeITR)
with_limit <- function(expr, n) {
  messages <- character()
  out <- withCallingHandlers(expr, warning = function(w) {
    if (grepl("BFGS fit(s) reached maxit", conditionMessage(w), fixed = TRUE)) {
      messages <<- c(messages, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  })
  stopifnot(length(messages) == 1L, startsWith(messages, paste(n, "BFGS")),
            out$iteration_limits == n)
  out
}
# Deliberately stop each fit at its first iteration.
d <- simulate_itr(64, p = 3, seed = 329, distribution = "normal")
fit <- with_limit(fit_itr(d, kernel = "rbf", lambda = .03, kappa = .3,
                          maxit = 1L), 6L)
boot <- with_limit(bootstrap_itr(fit, d, B = 3), 18L)
stopifnot(boot$successful == 3L, all(boot$draw_iteration_limits == 6))
# Each split fits both trials twice for candidate selection and once
# more to refit the winning procedure. Full-sample selection repeats it.
run <- function(refit) cv_itr(d, candidates = list(base = list(method = "SepL")),
   kernel = "rbf", lambda = .03, maxit = 1L, outer = 2, inner = 2,
   folds = 2, refit = refit)
a <- with_limit(run(TRUE), 18L)
b <- with_limit(run(FALSE), 12L)
stopifnot(identical(a$predictions, b$predictions),
          identical(a$fold_iteration_limits, b$fold_iteration_limits),
          all(a$fold_iteration_limits == 6),
          a$final$iteration_limits == 6, is.null(b$final))
