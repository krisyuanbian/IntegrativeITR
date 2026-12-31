# Only the two lasso presets change the default slope penalty. The
# intercept is always free. Convex smooth losses also support elastic net.
.loss_options <- function(loss, alpha = NULL, ramp_width = 2) {
  choices <- c("huber", "hinge", "squared_hinge", "l2", "logit", "exponential",
               "dwd", "ramp", "smooth_ramp", "logit.lasso", "l2.lasso")
  if (!is.character(loss) || length(loss) != 1L || !loss %in% choices)
    stop("Choose one loss from ", paste(choices, collapse = ", "), ".", call. = FALSE)
  lasso <- endsWith(loss, ".lasso")
  if (is.null(alpha)) alpha <- as.numeric(lasso)
  if (!.numeric_vector(alpha) || length(alpha) != 1L || alpha < 0 || alpha > 1)
    stop("alpha must be a single number between 0 and 1.")
  if (lasso && alpha != 1) stop("The .lasso presets require alpha = 1.")
  if (alpha > 0 && loss %in% c("hinge", "ramp", "smooth_ramp"))
    stop("Use ridge regularization with hinge and both ramp losses.")
  if (!.numeric_vector(ramp_width) || length(ramp_width) != 1L || ramp_width <= 0)
    stop("ramp_width must be a single positive number.")
  list(loss = loss, shape = sub("[.]lasso$", "", loss), alpha = alpha,
       width = ramp_width)
}

.margin_loss <- function(u, opt) {
  switch(opt$shape,
    huber = .phi(u),
    hinge = pmax(1 - u, 0),
    squared_hinge = pmax(1 - u, 0)^2,
    ramp = pmin(pmax(0.5 - u / opt$width, 0), 1),
    smooth_ramp = {
      # Zhou et al. (2017), Section 2.3. L(-u) = 2 - L(u).
      right <- pmax(1 - abs(u), 0)^2
      ifelse(u < 0, 2 - right, right)
    },
    logit = pmax(-u, 0) + log1p(exp(-abs(u))),
    exponential = exp(-u),
    dwd = ifelse(u < 1, 2 - u, 1 / u),
    l2 = (1 - u)^2)
}

itr_loss <- function(margin, loss = "huber", ramp_width = 2) {
  if (!.numeric_vector(margin)) stop("margin must be a finite numeric vector.")
  .margin_loss(margin, .loss_options(loss, ramp_width = ramp_width))
}

# Stack the two risk contributions without changing their normalizations.
# The donor's continuous score multiplies the whole row, including the
# intercept. A zero score still contributes a constant to the objective.
.margins <- function(pr, external, kappa2) {
  Z <- pr$X * pr$label
  w <- pr$weight / nrow(Z)
  if (kappa2 != 0) {
    n <- nrow(external$X)
    Z <- rbind(Z, external$X * external$score)
    w <- c(w, rep(kappa2 / n, n))
  }
  if (any(!is.finite(Z)) || any(!is.finite(w)) || !any(w > 0 & Z[, 1L] != 0))
    stop("No usable decision margins. Check outcomes, covariates and weights.")
  list(Z = Z, w = w)
}

# Minimize the weighted squared loss by QR, including the ridge terms
# as extra rows. QR also handles redundant columns at lambda = 0.
.square_fit <- function(Z, w, lambda, inverse) {
  D <- Z * sqrt(w)
  target <- sqrt(w)
  if (lambda > 0) {
    penalty <- diag(ncol(Z))[-1L, , drop = FALSE] * (sqrt(lambda) * inverse)
    D <- rbind(D, penalty)
    target <- c(target, numeric(nrow(penalty)))
  }
  beta <- stats::lm.fit(D, target)$coefficients
  beta[is.na(beta)] <- 0
  list(par = beta, counts = 1L, solver = "weighted QR")
}

# Split each slope into positive and negative parts for an exact L1
# penalty using bound constraints. The intercept remains unrestricted.
.smooth_fit <- function(Z, w, initial, lambda, opt, maxit, inverse) {
  l1 <- lambda * opt$alpha
  l2 <- lambda * (1 - opt$alpha)
  if (opt$shape == "l2" && l1 == 0) return(.square_fit(Z, w, l2, inverse))
  if (opt$shape %in% c("logit", "exponential", "dwd") &&
      length(unique(sign(Z[w > 0 & Z[, 1L] != 0, 1L]))) < 2L) {
    name <- switch(opt$shape, logit = "logistic", exponential = "exponential", dwd = "DWD")
    stop("No finite ", name, " intercept. Both margin directions are required.")
  }
  p <- length(initial) - 1L
  i <- 1L + seq_len(p)
  par0 <- if (l1 == 0) initial else
    c(initial[1L], pmax(initial[i], 0), pmax(-initial[i], 0))
  unpack <- function(b) if (l1 == 0) b else c(b[1L], b[i] - b[p + i])
  exponential <- opt$shape == "exponential"
  if (exponential) log_w <- log(w)
  evaluate <- function(b, gradient = FALSE) {
    beta <- unpack(b)
    u <- drop(Z %*% beta)
    if (exponential || !gradient) {
      ridge <- l2 * sum((beta[-1L] * inverse)^2)
      lasso <- if (l1 > 0) l1 * sum(inverse * b[-1L]) else 0
    }
    if (exponential) {
      # Minimize log(1 + risk + penalty) to avoid overflow on trial steps.
      # This preserves the minimizer. Scale both penalty derivatives too.
      terms <- log_w - u
      base <- log1p(ridge + lasso)
      peak <- max(terms, base)
      scaled <- exp(terms - peak)
      total <- sum(scaled) + exp(base - peak)
      if (!gradient) return(peak + log(total))
      weighted <- -scaled / total
      factor <- exp(-peak) / total
    } else {
      if (!gradient) return(sum(w * .margin_loss(u, opt)) + ridge + lasso)
      d <- switch(opt$shape, huber = .dphi(u), logit = -stats::plogis(-u),
                  squared_hinge = -2 * pmax(1 - u, 0),
                  smooth_ramp = -2 * pmax(1 - abs(u), 0),
                  dwd = -1 / pmax(u, 1)^2,
                  l2 = 2 * (u - 1))
      weighted <- w * d
      factor <- 1
    }
    g <- drop(crossprod(Z, weighted))
    g[i] <- g[i] + 2 * l2 * factor * inverse^2 * beta[i]
    if (l1 == 0) return(g)
    shift <- l1 * factor * inverse
    c(g[1L], g[i] + shift, -g[i] + shift)
  }
  grad <- function(b) evaluate(b, gradient = TRUE)
  lower <- if (l1 > 0) c(-Inf, numeric(2 * p)) else -Inf
  ans <- stats::optim(par0, evaluate, grad, method = "L-BFGS-B", lower = lower,
                      control = list(maxit = maxit, pgtol = 1e-8, factr = 1e5))
  if (ans$convergence != 0L) {
    # At numerical precision the line search can fail even at an optimum.
    # Check first-order stationarity explicitly, including active L1 bounds.
    g <- grad(ans$par)
    at_bound <- ans$par == lower
    g[at_bound] <- pmin(g[at_bound], 0)
    if (ans$convergence != 52L || !isTRUE(max(abs(g)) <= 1e-6))
      stop("L-BFGS-B did not converge. Check scaling or increase maxit. ", ans$message)
  }
  list(par = unpack(ans$par), counts = ans$counts, solver = "L-BFGS-B")
}

.fit_margin <- function(pr, initial, lambda, external, kappa2, maxit, opt, mapping = NULL) {
  inverse <- if (is.null(mapping)) 1 else 1 / mapping$scale
  if (opt$shape == "huber" && opt$alpha == 0) {
    ans <- .solve(pr, initial, lambda, external, kappa2, maxit, inverse)
    ans$solver <- "BFGS"
    return(ans)
  }
  d <- .margins(pr, external, kappa2)
  ans <- if (opt$shape %in% c("hinge", "ramp")) {
    .piecewise_fit(d$Z, d$w, lambda, opt, maxit, inverse,
                   if (is.null(mapping)) 0 else mapping$center * inverse)
  } else {
    .smooth_fit(d$Z, d$w, initial, lambda, opt, maxit, inverse)
  }
  b <- ans$par[-1L] * inverse
  u <- drop(d$Z %*% ans$par)
  # Report the actual penalized loss, including for exponential fits.
  risk <- if (opt$shape == "exponential") sum(exp(log(d$w) - u)) else
    sum(d$w * .margin_loss(u, opt))
  ans$value <- risk + lambda * ((1 - opt$alpha) * sum(b^2) + opt$alpha * sum(abs(b)))
  if (!is.finite(ans$value) || any(!is.finite(ans$par)))
    stop("Nonfinite fit. Check covariate scales, weights and penalties.")
  ans
}
