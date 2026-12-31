library(IntegrativeITR)
# Different measurement units, nonzero means and a small-variance covariate.
clinical <- function(seed) {
  lapply(simulate_itr(100, p = 5, seed = seed), function(x)
    data.frame(age = 40 + 12 * x$X1, hrsd = 20 + 4 * x$X2,
               eeg = -.3 + .05 * x$X4, X5 = x$X5, A = x$A, Y = x$Y))
}
d <- clinical(30)
for (loss in c("huber", "logit", "hinge")) {
  f <- fit_itr(d, protocol = "enhanced", loss = loss)
  stopifnot(all(is.finite(summary(f)$objective)), all(is.finite(coef(f))))
}

# Recompute IntLF risk on the original columns. The optimizer can change
# coordinates internally but must retain the requested penalty in every fit.
design <- function(d) cbind(1, as.matrix(d[, 1:4]))
X <- design(d[[1]])
Y <- d[[1]]$Y
A <- d[[1]]$A
other <- design(d[[2]])
for (loss in c("huber", "hinge", "ramp", "logit", "l2", "logit.lasso", "l2.lasso")) {
  alpha <- if (endsWith(loss, "lasso")) 1 else 0
  f <- fit_itr(d, protocol = "enhanced", loss = loss, lambda = .05, kappa = .2, kappa2 = .3)
  donor <- coef(f, method = "SepL")[, 2]
  b <- coef(f)[, 1]
  r <- lm.fit(X, Y + .1 * sign(A * drop(X %*% donor)))$residuals
  data_term <- mean(2 * abs(r) * itr_loss(A * sign(r) * drop(X %*% b), loss))
  agreement <- mean(itr_loss(drop(other %*% b) * drop(other %*% donor), loss))
  penalty <- if (alpha == 1) sum(abs(b[-1])) else sum(b[-1]^2)
  risk <- data_term + .3 * agreement + .05 * penalty
  stopifnot(abs(f$models[[1]]$IntLF$objective - risk) < 1e-9)
}

# Check a closed-form ridge fit using the unscaled columns and intercept.
f <- fit_itr(d, method = "SepL", loss = "l2", lambda = .05)
r <- lm.fit(X, Y)$residuals
w <- 2 * abs(r) / length(Y)
expected <- solve(crossprod(X, w * X) + diag(c(0, rep(.05, 4))),
                  crossprod(X, w * A * sign(r)))
stopifnot(max(abs(coef(f)[, 1] - expected)) < 1e-8)

# Every penalty yields the same recommendations in this design.
z <- expand.grid(x = c(-1, 1), A = c(-1, 1), id = 1:12)
z$Y <- z$A * z$x
tied <- function(lam, kap)
  fit_itr(list(z, z), protocol = "enhanced", covariates = "x", lambda = lam, kappa = kap,
          folds = rep(list(rep(1:3, each = 16)), 2))
a <- tied(c(.05, .1, .2), c(0, .1, .2))
b <- tied(c(.2, .1, .05, .1), c(.2, .1, 0))
stopifnot(identical(summary(a), summary(b)), identical(coef(a), coef(b)),
          identical(summary(a)$selected, rep(c(.05, 0, 0), 2)))
