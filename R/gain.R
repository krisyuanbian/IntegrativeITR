# Both ratios use the same evaluation participants. Their covariance is
# retained by differencing the two linearizations before taking a variance.
.gain_row <- function(z, selected, baseline, study, method, critical) {
  out <- .gain(z, selected, baseline, study)
  m <- selected == (z$a == 1)
  s <- baseline == (z$a == 1)
  w <- m / z$p
  v <- s / z$p
  out$separate_matches <- sum(s)
  out$separate_effective_n <- if (any(s)) sum(v)^2 / sum(v^2) else 0
  out$changed_matches <- sum(m & !s)
  out$changed_separate_matches <- sum(s & !m)
  se <- lower <- upper <- NA_real_
  status <- if (method == "SepL") {
    "no_borrowing"
  } else if (!is.finite(out$gain)) {
    "insufficient_support"
  } else if (!any(m != s)) {
    # Equality on the observed profiles alone does not prove equivalence.
    "no_changes"
  } else if (min(out$changed_matches, out$changed_separate_matches) < 2L) {
    "insufficient_support"
  } else {
    u <- w * (z$y - out$value) / mean(w) -
         v * (z$y - out$separate_value) / mean(v)
    err <- stats::sd(u) / sqrt(out$n)
    if (!is.finite(err) || err <= 0) {
      "zero_variance"
    } else {
      se <- err
      lower <- out$gain - critical * se
      upper <- out$gain + critical * se
      if (upper < 0) "negative_transfer" else if (lower > 0) "positive_transfer" else
        "inconclusive"
    }
  }
  data.frame(method = method, out, gain_se = se, gain_lower = lower,
             gain_upper = upper, status = status)
}

gain_itr <- function(object, studies, conf_level = .95,
                     adjust = c("bonferroni", "none"),
                     reference = c("separate", "previous", "all")) {
  if (!.numeric_vector(conf_level) || length(conf_level) != 1L ||
      conf_level <= 0 || conf_level >= 1)
    stop("conf_level must be a number strictly between zero and one.")
  adjust <- match.arg(adjust)
  reference <- match.arg(reference)
  if (inherits(object, "itr_cv"))
    return(.cv_gain(object, studies, conf_level, adjust, reference))
  if (inherits(object, "itr_fit")) {
    targets <- object$studies
    fits <- rep(list(object), length(targets))
    index <- seq_along(targets)
  } else {
    targets <- names(object)
    if (!is.list(object) || !length(object) || is.null(targets) ||
        anyNA(targets) || any(!nzchar(trimws(targets))) || anyDuplicated(targets) ||
        !all(vapply(object, function(f) inherits(f, "itr_fit") &&
                     length(f$studies) == 1L, logical(1))))
      stop("Supply a fit or a named list of one-trial fits.")
    if (is.data.frame(studies) || is.null(names(studies)))
      stop("Name the evaluation samples by target trial.")
    fits <- object
    labels <- vapply(fits, function(f) f$studies[[1L]], character(1))
    if (!anyDuplicated(labels) && setequal(labels, targets) && any(labels != targets))
      stop("Match each target name to its fitted trial.")
    index <- rep.int(1L, length(targets))
  }
  studies <- .pair(studies, targets)
  plan <- data.frame(method = c("IntLS", "IntLF", "IntLF"),
                     reference = c("SepL", "SepL", "IntLS"))
  plan <- switch(reference, separate = plan[1:2, ], previous = plan[c(1, 3), ],
                 all = plan)
  contrasts <- lapply(fits, function(f) {
    if (!"SepL" %in% f$methods) stop("Gain requires a fitted SepL baseline.")
    plan[plan$method %in% f$methods & plan$reference %in% f$methods, ]
  })
  # Count all planned comparisons, including sparse and unchanged cases.
  family <- sum(vapply(contrasts, nrow, integer(1)))
  divisor <- if (adjust == "bonferroni") max(1, family) else 1
  critical <- stats::qnorm((1 - conf_level) / (2 * divisor), lower.tail = FALSE)
  result <- do.call(rbind, lapply(seq_along(targets), function(i) {
    f <- fits[[i]]
    j <- index[i]
    z <- .trial(studies[[i]], f$spec, f$alternatives[[j]], propensity = f$propensity[[j]])
    .check_independent(z, studies[[i]], f, targets[i], fits)
    X <- .features(f, z$X, j)
    rules <- lapply(f$models[[j]], function(m) drop(X %*% m$beta) > 0)
    pairs <- contrasts[[i]]
    if (!nrow(pairs)) pairs <- data.frame(method = "SepL", reference = "SepL")
    rows <- do.call(rbind, lapply(seq_len(nrow(pairs)), function(k) {
      m <- pairs$method[k]
      ref <- pairs$reference[k]
      .gain_row(z, rules[[m]], rules[[ref]], targets[i], m, critical)
    }))
    # Preserve the original SepL column names for existing callers.
    if (reference == "separate") return(rows)
    names(rows) <- sub("separate", "reference", names(rows), fixed = TRUE)
    data.frame(method = rows$method, reference = pairs$reference, rows[-1L])
  }))
  result$conf_level <- conf_level
  result$adjust <- adjust
  result$comparisons <- family
  result
}
