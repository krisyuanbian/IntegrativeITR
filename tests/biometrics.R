library(IntegrativeITR)

# Only synthetic data. These penalties and recommendation counts were
# generated directly by the submitted Simulation/func.R on fresh profiles.
check_linear <- function(seed, penalties, counts) {
  d <- simulate_itr(100L, seed = seed, distribution = "normal")
  test <- simulate_itr(1000L, seed = seed + 5678L, distribution = "normal")
  ids <- lapply(c(666L, 6666L), function(offset) {
    set.seed(seed + offset, "Mersenne-Twister", "Inversion", "Rejection")
    sample(3, 100L, replace = TRUE)
  })
  rng <- .Random.seed
  fit <- fit_itr(d, seed = seed)
  stopifnot(identical(rng, .Random.seed), identical(fit$protocol, "biometrics"),
            identical(unname(fit$folds), ids), fit$maxit == 100L,
            identical(summary(fit)$selected, penalties))
  observed <- unlist(lapply(1:2, function(j) {
    vapply(c("SepL", "IntLS", "IntLF"), function(m)
      sum(predict(fit, test[[j]], j, method = m, type = "rule") == 1), integer(1))
  }), use.names = FALSE)
  stopifnot(all(observed == counts))
  fit
}

invisible(check_linear(1239L, c(.01, 2, 2, .005, 2, 2),
                       c(550, 588, 592, 559, 528, 519)))

# At this seed, kappa = 0 in trial 1. The submitted solver refitted at
# zero, moving one score across the boundary. Exact reuse is opt-in.
fit <- check_linear(1307L, c(.2, 0, 1, .2, 2, 2),
                    c(563, 564, 565, 544, 567, 582))
probe <- simulate_itr(1000L, seed = 1307L + 5678L,
                      distribution = "normal")[[1]][360, , drop = FALSE]
scores <- vapply(c("SepL", "IntLS"), function(m)
  predict(fit, probe, 1, type = "score", method = m), numeric(1))
stopifnot(max(abs(scores - c(-0.000036349657, 0.000142172727))) < 1e-6)

legacy <- fit_itr(simulate_itr(100L, seed = 1307L,
                               distribution = "normal"), folds = fit$folds,
                  protocol = "enhanced")
stopifnot(identical(legacy$protocol, "enhanced"),
          identical(legacy$models[[1]]$SepL$beta, legacy$models[[1]]$IntLS$beta),
          predict(legacy, probe, 1, type = "rule", method = "IntLS") == -1)

# Both penalties make identical decisions on every held-out fold. The
# submitted which.max() takes the first candidate, even on a descending grid.
tied <- fit_itr(simulate_itr(100L, seed = 1307L,
                             distribution = "normal"), method = "IntLS",
                seed = 1307L, lambda = .2, kappa = c(1e-14, 0))
for (models in tied$models) {
  values <- models$IntLS$fold_values
  stopifnot(all(values[, 1] == values[, 2]), models$IntLS$penalty == 1e-14)
}
