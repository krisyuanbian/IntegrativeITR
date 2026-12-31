# Run Rscript --vanilla tools/benchmark-pair.R from the source project.
# The shared arm B has the same conditional mean in both trials.
library(IntegrativeITR)
message(R.version.string, " / IntegrativeITR ", packageVersion("IntegrativeITR"))

profiles <- function(n) {
  x <- matrix(rnorm(8L * n), n, dimnames = list(NULL, paste0("X", 1:8)))
  list(x = as.data.frame(x), B = 4 + .5 * (x[, 5] + x[, 6]),
       U = (x[, 1] - .5 * x[, 2]) / sqrt(1.25),
       V = (x[, 3] - .5 * x[, 4]) / sqrt(1.25))
}

# Conditional mean of B minus that of the trial-specific alternative.
contrast <- function(d, rho) rho * d$U + sqrt(1 - rho^2) * d$V

trial <- function(n, q, alternative, rho) {
  d <- profiles(n)
  shared <- runif(n) < q
  data.frame(d$x, A = ifelse(shared, "B", alternative),
             Y = d$B - (!shared) * contrast(d, rho) + rnorm(n),
             p = ifelse(shared, q, 1 - q))
}

# Independent check on the test-profile average. For a linear score b0+b'X
# and standardized normal predictors, E[X I(score > 0)] = b*phi(b0/|b|)/|b|.
population_value <- function(b, rho) {
  direction <- c(rho, -.5*rho, sqrt(1-rho^2), -.5*sqrt(1-rho^2), rep(0, 4)) /
    sqrt(1.25)
  scale <- sqrt(sum(b[-1L]^2))
  if (scale == 0) return(4)
  4 + sum(b[-1L] * direction) * dnorm(b[1L] / scale) / scale
}

evaluate_pair <- function(seed, rho) {
  # Common random numbers across alignments. Only the C-arm mean varies.
  set.seed(seed, "Mersenne-Twister", "Inversion", "Rejection")
  train <- list(small = trial(100L, .6, "A", 1),
                large = trial(300L, .4, "C", rho))
  test <- profiles(100000L)
  # Use stratified folds and reuse the preceding solution at zero sharing.
  fit <- fit_itr(train, protocol = "enhanced", shared_treatment = "B", probability = "p",
                 seed = seed + 10000L)
  evaluate <- function(study) {
    effect <- if (study == "small") test$U else contrast(test, rho)
    oracle <- mean(test$B + pmax(-effect, 0))
    rules <- lapply(fit$methods, function(m)
      predict(fit, test$x, study = study, method = m, type = "treatment") == "B")
    names(rules) <- fit$methods
    # Integrate out test outcomes and assignments for each observed profile.
    values <- vapply(rules, function(b) mean(test$B - (!b) * effect), numeric(1))
    exact <- vapply(fit$methods, function(m)
      population_value(coef(fit, method = m)[, study],
                       if (study == "small") 1 else rho), numeric(1))
    penalties <- vapply(fit$models[[study]], function(m) m$penalty, numeric(1))
    compare <- function(method, reference) {
      gain <- values[[method]] - values[[reference]]
      changed <- mean(rules[[method]] != rules[[reference]])
      stopifnot(all(values <= oracle + 1e-12), changed > 0 || gain == 0)
      data.frame(seed, rho, study, method, reference,
                 value = values[[method]], reference_value = values[[reference]],
                 oracle_value = oracle, regret = oracle - values[[method]],
                 gain, changed, lambda = penalties[["SepL"]],
                 kappa = penalties[["IntLS"]],
                 kappa2 = if (method == "IntLF") penalties[["IntLF"]] else 0,
                 check_error = gain - (exact[[method]] - exact[[reference]]))
    }
    rbind(compare("IntLS", "SepL"), compare("IntLF", "SepL"),
          compare("IntLF", "IntLS"))
  }
  do.call(rbind, lapply(names(train), evaluate))
}

seeds <- 901:1100
alignments <- c(1, .5, 0, -1)
out <- do.call(rbind, lapply(alignments, function(rho) {
  message("Effect correlation ", rho)
  do.call(rbind, lapply(seeds, evaluate_pair, rho = rho))
}))
stopifnot(nrow(out) == 6L * length(alignments) * length(seeds),
          !anyNA(out), !anyDuplicated(out[c("seed", "rho", "study", "method", "reference")]),
          all(abs(out$gain[out$reference == "IntLS"] + out$gain[out$method == "IntLS"] -
                  out$gain[out$method == "IntLF" & out$reference == "SepL"]) < 1e-12))
check <- aggregate(check_error ~ study + rho + method + reference, out, mean)
stopifnot(all(out$changed[out$method == "IntLS" & out$kappa == 0] == 0),
          all(out$changed[out$reference == "IntLS" & out$kappa2 == 0] == 0))
message("Largest absolute difference in mean gain vs Gaussian integral is ",
        signif(max(abs(check$check_error)), 6L))
out$check_error <- NULL
write.csv(out, "tools/pair-results.csv", row.names = FALSE)

# Count ties separately and calculate uncertainty over independent seeds.
summarize_gain <- function(y) {
  c(gain = mean(y), mcse = sd(y) / sqrt(length(y)), better = mean(y > 0),
    worse = mean(y < 0), tied = mean(y == 0))
}
print(aggregate(gain ~ study + rho + method + reference, out, summarize_gain),
      digits = 4)
print(aggregate(cbind(value, reference_value, oracle_value, regret, changed) ~
                study + rho + method + reference, out, mean), digits = 5)
