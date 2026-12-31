# Signed contrast contributions. All nuisance fits use only the current
# training block, including when the rule itself uses an RBF expansion.
.weighted_rule <- function(z, design, method, controls = NULL) {
  if (method == "OWL") {
    if (any(z$y < 0))
      stop("OWL requires nonnegative rewards. Use RWL or AOL for signed outcomes.")
    contrast <- z$a * z$y / z$p
  } else if (method == "RWL") {
    # At equal allocation (1-p)/p and 1/p are proportional.
    # Use the SepL normalization in this case, including for cross-fitting.
    w <- if (all(z$p == .5)) rep(1, length(z$p)) else 1 / z$p
    contrast <- z$a * .baseline_residuals(z, z$y, w, controls) / z$p
  } else if (method == "AOL") {
    arm_mean <- function(arm) {
      if (!is.null(controls))
        return(.nuisance_predict(z, z$y, rep(1, length(z$a)), controls, arm))
      i <- z$a == arm
      x <- z$X[i, , drop = FALSE]
      fit <- stats::lm.fit(x, z$y[i])
      if (fit$rank < ncol(x) || fit$df.residual <= 0L)
        stop("AOL needs a full-rank design and residual degrees of freedom in each arm.")
      drop(z$X %*% fit$coefficients)
    }
    plus <- arm_mean(1)
    minus <- arm_mean(-1)
    observed <- ifelse(z$a == 1, plus, minus)
    contrast <- plus - minus + z$a * (z$y - observed) / z$p
  } else stop("Unknown weighting method.")
  if (any(!is.finite(contrast)) || !any(contrast != 0))
    stop("No usable contrast weights in this training split.")
  list(X = design, label = sign(contrast), weight = abs(contrast))
}
