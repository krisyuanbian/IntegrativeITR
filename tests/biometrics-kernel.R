library(IntegrativeITR)

# Reference scores from SK1-1/ITC.R, run.R settings and the original
# 100 BFGS iterations. No reference package or external records required.
d <- simulate_itr(100L, seed = 1235L, scenario = "nonlinear", distribution = "normal")
fit <- withCallingHandlers(fit_itr(d, kernel = "rbf", seed = 1235L),
  warning = function(w) {
    if (grepl("BFGS fit(s) reached maxit", conditionMessage(w), fixed = TRUE))
      invokeRestart("muffleWarning")
  })
stopifnot(identical(fit$protocol, "biometrics"), fit$maxit == 100L,
          fit$iteration_limits > 0L,
          identical(fit$models[[1]]$SepL$grid, c(.0001, .001, .01, .1, .2)),
          identical(fit$models[[2]]$IntLS$grid, c(0, .05, .1, .2, .5, 1, 1.5)),
          identical(summary(fit)$selected, c(.01, 1.5, 1, .01, .5, 1)))
reference <- list(
  matrix(c(1.003947168, .853592664, .126897236,
           1.087858590, .852603945, .286862653,
           1.132820407, .842267994, .288839042), nrow = 3L),
  matrix(c(.833774768, -.606184679, .923712230,
           .861485421, -.575695397, .994818740,
           .899405549, -.592884012, 1.043367796), nrow = 3L))
for (j in 1:2) {
  width <- median(dist(d[[j]][, 1:10]))
  stopifnot(abs(fit$bandwidth[j] - width) < 1e-12)
  scores <- sapply(c("SepL", "IntLS", "IntLF"), function(method)
    predict(fit, d[[j]][c(1, 31, 61), ], j, type = "score", method = method))
  stopifnot(max(abs(scores - reference[[j]])) < 1e-4)

  # Repeat a fold by hand. Its centers use only training participants,
  # but the bandwidth uses the whole trial, as in the published simulation.
  held <- fit$folds[[j]] == 1L
  train <- d[[j]][!held, ]
  test <- d[[j]][held, ]
  model <- fit_itr(train, kernel = "rbf", lambda = .2, bandwidth = width)
  direct <- evaluate_itr(model, test)$value
  stopifnot(abs(direct - fit$models[[j]]$SepL$fold_values[1, "0.2"]) < 1e-10)
}
