library(IntegrativeITR)
d <- simulate_itr(c(110, 120), p = 4, seed = 314)[[1]]
t <- simulate_itr(c(80, 90), p = 4, seed = 88)[[1]]
q <- fit_single_itr(d, method = "Q", lambda = 0, standardize = TRUE)
plus <- lm(Y ~ . - A, data = d, subset = A == 1)
minus <- lm(Y ~ . - A, data = d, subset = A != 1)
stopifnot(max(abs(predict(q,t,type="score") - (predict(plus,t)-predict(minus,t)))) < 1e-8,
          max(abs(coef(q)[,1] - (coef(plus)-coef(minus)))) < 1e-8,
          bootstrap_itr(q,d,B=3)$successful == 3)
for (kernel in c("linear","rbf")) {
  grid <- c(.02,.1)
  f <- fit_single_itr(d, method="Q", lambda=grid, kernel=kernel)
  for (i in 1:3) for (j in 1:2) {
    hold <- f$folds[[1]] == i
    ref <- fit_single_itr(d[!hold,], method="Q", lambda=grid[j], kernel=kernel)
    stopifnot(abs(f$models[[1]]$Q$fold_values[i,j] -
                  evaluate_itr(ref,d[hold,])$value) < 1e-9)
  }
}
bad <- function(x) inherits(try(force(x), silent=TRUE), "try-error")
stopifnot(bad(fit_single_itr(d, method="Q", loss="hinge")),
          bad(fit_single_itr(d, method="Q", alpha=.1)),
          bad(fit_single_itr(transform(d, copy=X1),method="Q",lambda=0)))
