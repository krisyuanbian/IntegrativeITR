library(IntegrativeITR)
set.seed(371)
n <- 120
x <- runif(n, -1, 1)
a <- ifelse(runif(n) < .7, 1, -1)
y <- 4 + x + a * (x - .2) + runif(n, -.5, .5)
p <- ifelse(a == 1, .7, .3)
d <- data.frame(X = x, A = a, Y = y, p = p)
# Derive the squared-loss optimum independently from the public API.
baseline <- lm(y ~ x, weights = 1/p)
plus <- predict(lm(y ~ x, subset = a == 1), data.frame(x))
minus <- predict(lm(y ~ x, subset = a == -1), data.frame(x))
contrasts <- list(OWL = a*y/p, RWL = a*resid(baseline)/p,
                  AOL = plus - minus + ifelse(a == 1, (y-plus)/p, -(y-minus)/p))
bad <- function(expr) inherits(try(expr, silent = TRUE), "try-error")
for (m in names(contrasts)) {
  fit <- fit_single_itr(d, probability = "p", method = m, loss = "l2", lambda = 0)
  u <- contrasts[[m]]
  expected <- coef(lm(sign(u) ~ x, weights = abs(u)))
  stopifnot(max(abs(coef(fit)[,1] - expected)) < 1e-6,
            is.na(evaluate_itr(fit, d)$changed_from_SepL),
            bad(export_itr(fit)), bad(borrowing_itr(fit, d)),
            bootstrap_itr(fit, d, B = 3)$successful == 3)
  # Reconstruct each weighted objective under unequal randomization.
  for (loss in c("squared_hinge", "exponential", "dwd", "smooth_ramp")) {
    rule <- fit_single_itr(d, probability = "p", method = m, loss = loss, lambda = .05)
    margin <- sign(u) * predict(rule, d, type = "score")
    risk <- mean(abs(u) * itr_loss(margin, loss)) + .05 * coef(rule)[2, 1]^2
    stopifnot(rule$loss == loss, abs(summary(rule)$objective - risk) < 1e-8)
  }
  # Reproduce held-out tuning values with entirely independent refits.
  for (k in c("linear", "rbf")) {
    grid <- c(.02, .1)
    tuned <- fit_single_itr(d, probability = "p", method = m, kernel = k,
                            standardize = TRUE, lambda = grid)
    for (i in 1:3) {
      hold <- tuned$folds[[1]] == i
      for (j in seq_along(grid)) {
        f <- fit_single_itr(d[!hold, ], probability = "p", method = m,
                            kernel = k, standardize = TRUE, lambda = grid[j])
        v <- evaluate_itr(f, d[hold, ])$value
        stopifnot(abs(v - tuned$models[[1]][[m]]$fold_values[i,j]) < 1e-9)
      }
    }
  }
}
b <- simulate_itr(c(120, 120))[[1]]
s <- fit_single_itr(b, lambda = .1)
r <- fit_single_itr(b, method = "RWL", lambda = .1)
stopifnot(max(abs(coef(s) - coef(r))) < 1e-6,
          bad(fit_single_itr(transform(d, Y = Y-10), method = "OWL")),
          bad(fit_single_itr(transform(d, X2 = X), method = "AOL")),
          bad(fit_itr(list(d, d), method = "OWL")))
