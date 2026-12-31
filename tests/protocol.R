library(IntegrativeITR)
data <- simulate_itr(c(93, 117), p = 4, seed = 78)
fails <- function(x) inherits(try(force(x), silent = TRUE), "try-error")
stopifnot(fails(fit_itr(data, protocol = "application", kernel = "rbf")),
          fails(fit_itr(data, protocol = "biometrics", standardize = TRUE)),
          fails(fit_itr(data, protocol = "biometrics", loss = "l2")),
          fails(fit_itr(data, protocol = "application", seed = NULL)),
          fails(fit_itr(data, protocol = "invalid")))
for (model in list(fit_itr(data, standardize = TRUE),
                   fit_itr(data, crossfit = 2), fit_itr(data, loss = "l2"),
                   fit_itr(data, protocol = "enhanced"))) {
  stopifnot(model$protocol == "enhanced", model$maxit == 1000L)
}
fit <- fit_itr(data, seed = 78)
stopifnot(fit$iteration_limits == 0, fit$maxit == 100L,
          fit$protocol == "biometrics", identical(fit$folds, fit$sharing_folds))
for (trial in fit$models) for (model in trial)
  stopifnot(model$convergence == 0L, is.finite(model$gradient_max),
            model$gradient_max >= 0)
refit <- fit_itr(data, folds = fit$folds, seed = NULL)
stopifnot(identical(coef(fit), coef(refit)))
bt <- bootstrap_itr(refit, data, B = 2)
stopifnot(bt$protocol == fit$protocol)
