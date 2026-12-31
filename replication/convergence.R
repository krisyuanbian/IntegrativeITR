# Sensitivity to the BFGS iteration budget under the Biometrics SK1-1 design.
# The penalty grids, folds, profiles and kernel coordinates stay fixed.
library(IntegrativeITR)
run_one <- function(seed) {
  data <- simulate_itr(100L, scenario = "nonlinear", seed = seed,
                       distribution = "normal")
  test <- simulate_itr(1000L, scenario = "nonlinear", seed = seed + 5678L,
                       distribution = "normal")
  run <- function(budget) {
    withCallingHandlers(
      fit_itr(data, kernel = "rbf", seed = seed, maxit = budget),
      warning = function(w) {
        # Count these stops in the output instead of repeating the warning.
        if (grepl("BFGS fit(s) reached maxit", conditionMessage(w), fixed = TRUE))
          invokeRestart("muffleWarning")
      })
  }
  a <- run(100L)
  b <- run(1000L)
  stopifnot(identical(a$folds, b$folds), identical(a$bandwidth, b$bandwidth))
  do.call(rbind, lapply(1:2, function(j) {
    do.call(rbind, lapply(a$methods, function(m) {
      x <- a$models[[j]][[m]]
      y <- b$models[[j]][[m]]
      stopifnot(identical(x$grid, y$grid))
      rule <- function(fit) predict(fit, test[[j]], j, type = "rule", method = m)
      data.frame(seed, trial = j, stage = m, selected100 = x$penalty,
        selected1000 = y$penalty, stops100 = x$iteration_limits,
        stops1000 = y$iteration_limits, gradient100 = x$gradient_max,
        gradient1000 = y$gradient_max, changes = sum(rule(a) != rule(b)))
    }))
  }))
}
results <- do.call(rbind, lapply(1235:1239, run_one))
stopifnot(nrow(results) == 30L, all(is.finite(as.matrix(results[c("gradient100","gradient1000")]))))
print(results, row.names = FALSE, digits = 5)
print(colSums(results[c("stops100", "stops1000", "changes")]))
cat("Different selected penalties", sum(results$selected100 != results$selected1000),
    "of", nrow(results), "\n")
