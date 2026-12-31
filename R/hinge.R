# Solve the weighted hinge epigraph problem. The intercept is not
# penalized. If its conditional optimum is an interval, choose the
# minimizer closest to zero to stabilize the scores passed to IntLF.
.hinge_intercept <- function(X, w, b, h, shift, offset) {
  q <- X[, 1L]
  knots <- (h - drop(X[, -1L, drop = FALSE] %*% b[-1L])) / q
  o <- order(knots)
  jump <- cumsum((w * abs(q))[o])
  target <- sum(w * pmax(q, 0)) - shift[1L]
  tol <- 1e-12 * max(jump)
  left <- sum(jump < target - tol)
  right <- sum(jump <= target + tol)
  lo <- if (target <= tol) -Inf else knots[o[min(left + 1L, length(o))]]
  hi <- if (right >= length(o)) Inf else knots[o[right + 1L]]
  # A zero intercept in original units corresponds to this translated
  # intercept in the solver's coordinates.
  min(max(sum(offset * b[-1L]), lo), hi)
}

.step_length <- function(x, dx) {
  falls <- dx < 0
  if (any(falls)) min(1, -x[falls] / dx[falls]) else 1
}

# Primal-dual predictor-corrector for
# sum(w * (h - X b)_+) + lambda * ||b[-1]||^2 + shift' b.
# The two positive slacks obey slack - xi = X b - h. Their dual
# multipliers a and d add to w. Elimination leaves a p by p system.
.hinge_fit <- function(X, w, lambda, h, shift, maxit, inverse, offset) {
  keep <- w > 0 & X[, 1L] != 0
  X <- X[keep, , drop = FALSE]
  w <- w[keep]
  p <- ncol(X)
  ridge <- c(0, rep(2 * lambda, p - 1L) * inverse^2)
  b <- numeric(p)
  slack <- rep(h, length(w))
  xi <- slack + h
  a <- d <- w / 2
  for (it in seq_len(maxit)) {
    residual <- ridge * b + shift - drop(crossprod(X, a))
    gap <- sum(slack * a + xi * d)
    if (gap <= 1e-9 * (1 + sum(w * xi)) &&
        max(abs(residual)) <= 1e-9 * (1 + max(abs(shift)))) {
      b[1L] <- .hinge_intercept(X, w, b, h, shift, offset)
      return(list(par = b, counts = it, solver = "hinge QP"))
    }
    den <- d * slack + a * xi
    H <- crossprod(X, X * (d * a / den))
    diag(H) <- diag(H) + ridge
    U <- tryCatch(chol(H), error = function(e) {
      # Factor the weighted design itself when squaring its condition
      # number in the normal equations loses positive definiteness.
      A <- rbind(X * sqrt(d * a / den), diag(sqrt(ridge), nrow = p))
      qr.R(qr(A, tol = 0))
    })
    if (any(!is.finite(U)) || any(diag(U) == 0))
      stop("Ill-conditioned hinge system. Check covariate scales or increase lambda.")
    direction <- function(u, v) {
      rhs <- drop(crossprod(X, (d * u - a * v) / den)) - residual
      db <- backsolve(U, forwardsolve(t(U), rhs))
      delta <- drop(X %*% db)
      da <- (d * u - a * v - d * a * delta) / den
      z <- (slack * v + xi * u) / den
      ds <- z + d * slack * delta / den
      dx <- z - a * xi * delta / den
      list(db = db, da = da, ds = ds, dx = dx,
           primal = min(.step_length(slack, ds), .step_length(xi, dx)),
           dual = min(.step_length(a, da), .step_length(d, -da)))
    }
    pred <- direction(-slack * a, -xi * d)
    ahead <- sum((slack + pred$primal * pred$ds) * (a + pred$dual * pred$da) +
                 (xi + pred$primal * pred$dx) * (d - pred$dual * pred$da))
    mu <- (ahead / gap)^3 * gap / (2 * length(w))
    step <- direction(mu - slack * a - pred$ds * pred$da,
                      mu - xi * d + pred$dx * pred$da)
    ap <- 0.995 * step$primal
    ad <- 0.995 * step$dual
    b <- b + ap * step$db
    slack <- slack + ap * step$ds
    xi <- xi + ap * step$dx
    a <- a + ad * step$da
    d <- d - ad * step$da
  }
  stop("Hinge solver reached maxit. Check scaling or increase maxit.")
}

.piecewise_fit <- function(Z, w, lambda, opt, maxit, inverse, offset) {
  fit <- .hinge_fit(Z, w, lambda, 1, numeric(ncol(Z)), maxit, inverse, offset)
  if (opt$shape == "hinge") return(fit)

  # Ramp = [(s/2-u)_+ - (-s/2-u)_+] / s. Majorize the second
  # term by its tangent and minimize the resulting convex problem.
  h <- opt$width / 2
  objective <- function(b) sum(w * .margin_loss(drop(Z %*% b), opt)) +
    lambda * sum((b[-1L] * inverse)^2)
  value <- objective(fit$par)
  total <- fit$counts
  for (it in seq_len(maxit)) {
    active <- drop(Z %*% fit$par) < -h
    shift <- drop(crossprod(Z, (w / opt$width) * active))
    next_fit <- .hinge_fit(Z, w / opt$width, lambda, h, shift, maxit, inverse, offset)
    total <- total + next_fit$counts
    updated <- objective(next_fit$par)
    if (updated > value + 1e-7 * (1 + abs(value)))
      stop("Ramp objective increased beyond numerical tolerance.")
    if (updated < value) fit <- next_fit
    if (value - updated <= 1e-8 * (1 + abs(value))) {
      fit$solver <- "ramp DC"
      fit$counts <- total
      fit$dc_steps <- it
      return(fit)
    }
    value <- updated
  }
  stop("Ramp solver reached maxit. Check scaling or increase maxit.")
}
