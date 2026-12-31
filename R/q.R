# Each arm minimizes mean squared outcome error plus lambda times the
# squared slope norm. Centering leaves the intercept unpenalized.
.q_path <- function(X, z, grid) {
  arm_path <- function(arm) {
    i <- z$a == arm
    x <- X[i, -1L, drop = FALSE]
    y <- z$y[i]
    mu <- colMeans(x)
    x <- sweep(x, 2L, mu)
    y0 <- y - mean(y)
    if (ncol(x)) {
      s <- svd(x)
      keep <- s$d > max(dim(x)) * .Machine$double.eps * max(s$d)
      if (any(grid == 0) && sum(keep) < ncol(x))
        stop("Unpenalized Q requires full column rank within each arm. Use positive lambda.")
      target <- drop(crossprod(s$u, y0))
    }
    lapply(grid, function(h) {
      b <- numeric(ncol(x))
      if (length(b)) {
        factor <- s$d / (s$d^2 + length(y) * h)
        b <- drop(s$v %*% (factor * target))
      }
      list(beta = c(mean(y) - sum(mu*b), b),
           objective = mean((y0 - x %*% b)^2) + h * sum(b^2))
    })
  }
  Map(function(plus, minus) {
    list(par = plus$beta - minus$beta, value = plus$objective + minus$objective,
         solver = "arm-wise SVD", counts = 1L)
  }, arm_path(1), arm_path(-1))
}
