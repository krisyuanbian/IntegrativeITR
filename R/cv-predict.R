# Never splice the coefficients of two paired fits. The selected candidate
# for each target retains its own donor, scaling and feature map.
.cv_winner <- function(object, j) {
  if (is.null(object$final))
    stop("Run cv_itr with refit = TRUE to use the final rules.")
  object$final$fits[[object$final$choice[[j]]]]
}

predict.itr_cv <- function(object, newdata, study, type = c("treatment", "score", "rule"), ...) {
  if (missing(study)) stop("Specify the target study by name or index.")
  if (length(list(...))) stop("Use the selected method by omitting extra arguments.")
  j <- .study(object, study)
  stats::predict(.cv_winner(object, j), newdata, study = j, type = match.arg(type))
}

print.itr_cv <- function(x, ...) {
  cat("Nested validation on held-out folds\n")
  print(x$performance[, c("study", "n", "matches", "value", "separate_value", "gain")],
        row.names = FALSE)
  if (!is.null(x$policy)) {
    cat("Minimum gain over", x$policy$reference, "for borrowing\n")
    print(x$policy$min_gain)
  }
  if (!is.null(x$final)) {
    cat("Candidates selected using all training rows\n")
    print(x$final$choice)
  }
  invisible(x)
}

# Validation folds estimate the performance of the selection procedure.
# Intervals on new data condition on the final fitted rules instead.
.cv_test <- function(object, studies, outcome, compute) {
  studies <- .pair(studies, object$studies)
  rows <- lapply(seq_along(studies), function(j) {
    fit <- .cv_winner(object, j)
    ref <- if (is.null(object$policy)) fit else
      object$final$fits[[object$policy$reference]]
    spec <- fit$spec
    if (!is.null(outcome)) {
      spec$outcome <- .label(outcome, "outcome")
      if (spec$outcome %in% c(spec$covariates, spec$treatment,
                              if (is.character(spec$probability)) spec$probability else if (.ps_requested(spec$probability)) spec$probability$covariates))
        stop("Evaluation outcome cannot also be a covariate, arm or probability.")
    }
    trial <- object$studies[j]
    z <- .trial(studies[[j]], spec, fit$alternatives[[j]], propensity = fit$propensity[[j]])
    .check_independent(z, studies[[j]], fit, trial)
    selected <- .cv_predict(fit, studies, j) > 0
    sep <- .cv_predict(ref, studies, j, "SepL") > 0
    data.frame(candidate = object$final$choice[[j]],
               compute(z, selected, sep, trial, fit$method))
  })
  do.call(rbind, rows)
}

.cv_gain <- function(object, studies, conf_level, adjust, reference) {
  if (reference != "separate")
    stop("For cv_itr use the separate reference for the selected rule.")
  family <- sum(vapply(seq_along(object$studies), function(j)
    .cv_winner(object, j)$method != "SepL", logical(1)))
  divisor <- if (adjust == "bonferroni") max(1L, family) else 1L
  critical <- stats::qnorm((1 - conf_level) / (2 * divisor), lower.tail = FALSE)
  out <- .cv_test(object, studies, NULL, function(z, shared, sep, study, m)
    .gain_row(z, shared, sep, study, m, critical))
  out$conf_level <- conf_level
  out$adjust <- adjust
  out$comparisons <- family
  out
}
