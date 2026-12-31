# Both RWL and the integration stages use a pooled linear baseline.
# Only the latter may include a second response for donor adjustment.
.baseline_residuals <- function(z, y, w, controls) {
  if (!is.null(controls)) return(y - .nuisance_predict(z, y, w, controls))
  model <- stats::lm.wfit(z$X, y, w)
  if (model$df.residual <= 0L)
    stop("No residual degrees of freedom. Use more observations or fewer covariates.")
  model$residuals
}

# Fit weighted linear means on training rows only. Scale columns within
# each nuisance fit so the ridge penalty is independent of covariate units.
.nuisance_mean <- function(X, y, w, train, test, lambda) {
  x <- X[train, -1L, drop = FALSE]
  Y <- as.matrix(y)[train, , drop = FALSE]
  w <- w[train] / sum(w[train])
  mu <- x[1L, ] + drop(crossprod(w, sweep(x, 2L, x[1L, ])))
  avg <- drop(crossprod(w, Y))
  x <- sweep(x, 2L, mu)
  scale <- sqrt(drop(crossprod(w, x^2)))
  scale[scale == 0] <- 1
  x <- sweep(x, 2L, scale, "/") * sqrt(w)
  target <- sweep(Y, 2L, avg) * sqrt(w)
  s <- svd(x)
  if (!lambda && (nrow(x) <= ncol(x) + 1L ||
      sum(s$d > max(s$d) * max(dim(x)) * .Machine$double.eps) < ncol(x)))
    stop("Cross-fitted regression needs full rank and residual degrees of freedom. ",
         "Use positive nuisance_lambda.")
  beta <- s$v %*% ((s$d / (s$d^2 + lambda)) * crossprod(s$u, target))
  new <- sweep(X[test, -1L, drop = FALSE], 2L, mu)
  sweep(sweep(new, 2L, scale, "/") %*% beta, 2L, avg, "+")
}

.nuisance_folds <- function(z, controls) {
  if (controls$crossfit == 1L) return(rep.int(1L, length(z$a)))
  # Keep all bootstrap copies of the same participant together.
  group <- z$group
  first <- !duplicated(group)
  ids <- .with_seed(controls$crossfit_seed,
                    .make_folds(list(a = z$a[first]), controls$crossfit))
  ids[match(group, group[first])]
}

.nuisance_predict <- function(z, y, w, controls, arm = NULL) {
  ids <- .nuisance_folds(z, controls)
  pred <- matrix(NA_real_, length(ids), NCOL(y))
  for (k in seq_len(controls$crossfit)) {
    test <- ids == k
    train <- !test | controls$crossfit == 1L
    if (!is.null(arm)) train <- train & z$a == arm
    pred[test, ] <- .nuisance_mean(z$raw, y, w, train, test, controls$nuisance_lambda)
  }
  if (is.matrix(y)) pred else drop(pred)
}
