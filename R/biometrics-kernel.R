# Gaussian convention used by the SK1-1 simulation, exp(-||x-y||^2 / s^2).
# Keep the order of the inner products used in the reference Gram matrix.
.published_gram <- function(x, width, y = NULL) {
  diagonal <- rowSums(x * x) / 2
  if (is.null(y)) {
    inner <- crossprod(t(x))
    exponent <- t(t(inner) - diagonal) - diagonal
  } else {
    inner <- x %*% t(y)
    exponent <- t(t(inner - diagonal) - rowSums(y * y) / 2)
  }
  K <- exp((2 / width^2) * exponent)
  if (any(!is.finite(K)))
    stop("Nonfinite Gaussian kernel. Check covariate scales and bandwidth.")
  K
}

# All folds use the median distance of the full trial. Only training rows
# are centers. The previous stage's expansion weights follow those rows.
.published_bases <- function(X, other, id, bandwidth) {
  centers <- unname(X[, -1L, drop = FALSE])
  if (is.null(bandwidth)) bandwidth <- stats::median(stats::dist(centers))
  if (!is.finite(bandwidth) || bandwidth <= 0)
    stop("Set a positive bandwidth when the trial median distance is zero.")
  K <- .published_gram(centers, bandwidth)
  if (nrow(other))
    cross <- .published_gram(other[, -1L, drop = FALSE], bandwidth, centers)
  block <- function(training, valid = integer()) {
    train <- cbind(1, K[training, training, drop = FALSE])
    colnames(train) <- c("(Intercept)", paste0("center", training))
    list(index = training, published_kernel = TRUE, train = train,
         valid = if (length(valid)) cbind(1, K[valid, training, drop = FALSE]),
         cross = if (nrow(other)) cbind(1, cross[, training, drop = FALSE]),
         nuisance = X[training, , drop = FALSE])
  }
  full <- block(seq_len(nrow(X)))
  full$centers <- centers
  full$width <- bandwidth
  list(full = full, folds = if (length(id)) lapply(seq_len(max(id)), function(i)
    block(which(id != i), which(id == i))))
}

# In the direct expansion f(x) = b + K(x, X) a, the ridge penalty is
# lambda * a' K a. The intercept is outside this quadratic form.
.published_kernel_fit <- function(pr, start, lambda, external, kappa2, maxit) {
  K <- pr$X[, -1L, drop = FALSE]
  objective <- function(beta) {
    margin <- pr$label * drop(pr$X %*% beta)
    a <- beta[-1L]
    risk <- mean(pr$magnitude * .phi(margin) / pr$prob) + drop(lambda * t(a) %*% K %*% a)
    if (kappa2 != 0) {
      joint <- drop(external$X %*% beta) * external$score
      risk <- risk + kappa2 * mean(.phi(joint))
    }
    risk
  }
  gradient <- function(beta) {
    margin <- pr$label * drop(pr$X %*% beta)
    weights <- pr$magnitude * .dphi(margin) * pr$label / pr$prob
    grad <- colMeans(pr$X * weights) + c(0, 2 * lambda * K %*% beta[-1L])
    if (kappa2 != 0) {
      joint <- drop(external$X %*% beta) * external$score
      grad <- grad + kappa2 * colMeans(external$X * (.dphi(joint) * external$score))
    }
    grad
  }
  ans <- stats::optim(start, objective, gradient, method = "BFGS",
                      control = list(maxit = maxit))
  if (any(!is.finite(ans$par)) || !is.finite(ans$value))
    stop("Nonfinite Gaussian kernel fit. Check covariate scales and bandwidth.")
  ans$gradient_max <- max(abs(gradient(ans$par)))
  ans$solver <- "BFGS"
  ans
}
