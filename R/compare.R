# Compare rules only on external outcomes, never on incomparable surrogate
# objectives. The caller chooses a reference by putting its fit first.
compare_itr <- function(fits, studies, outcome = NULL) {
  if (!is.list(fits) || length(fits) < 2L || is.null(names(fits)) ||
      anyNA(names(fits)) || any(!nzchar(names(fits))) || anyDuplicated(names(fits)) ||
      !all(vapply(fits, inherits, logical(1), what = "itr_fit")))
    stop("Provide a named list of at least two fitted models.")
  ref <- fits[[1L]]
  studies <- .pair(studies, ref$studies)
  fields <- c("treatment", "shared", "probability")
  if (is.null(outcome)) {
    outcome <- ref$spec$outcome
    fields <- c(fields, "outcome")
  }
  refpred <- lapply(ref$studies, function(j)
    stats::predict(ref, studies[[j]], study = j, type = "rule"))
  out <- lapply(names(fits), function(label) {
    f <- fits[[label]]
    if (!setequal(f$studies, ref$studies) ||
        !identical(f$spec[fields], ref$spec[fields]) ||
        !identical(f$alternatives[ref$studies], ref$alternatives))
      stop("Fits must describe the same studies, arms, outcome and probability coding.")
    if (!is.null(ref$propensity) &&
        !identical(f$propensity[ref$studies], ref$propensity))
      stop("Compare rules using the same fitted propensity models in each study.")
    tab <- evaluate_itr(f, studies, methods = f$method, outcome = outcome)
    tab <- tab[match(ref$studies, tab$study), ]
    changed <- vapply(seq_along(studies), function(i) {
      j <- ref$studies[i]
      pred <- stats::predict(f, studies[[j]], study = j, type = "rule")
      mean(pred != refpred[[i]])
    }, numeric(1))
    data.frame(model = label, loss = if (is.null(f$loss)) "huber" else f$loss,
               kernel = if (is.null(f$centers)) "linear" else "rbf",
               tab[, c("study", "method", "n", "matches", "value", "benefit", "shared_rate")],
               changed_vs_first = changed)
  })
  for (i in seq_along(out)) out[[i]]$value_change <- out[[i]]$value - out[[1L]]$value
  tab <- do.call(rbind, out)
  rownames(tab) <- NULL
  tab
}
