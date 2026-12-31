# Compare decisions about the shared arm, never the two alternatives.
# Use the donor's separate rule throughout, as in the fitting objective.
agreement_itr <- function(object, profiles) {
  if (!inherits(object, "itr_fit") || !"SepL" %in% object$methods ||
      !(length(object$studies) == 2L ||
        (length(object$studies) == 1L && inherits(object$donor, "itr_rule"))))
    stop("Supply a two-trial fit or a single target fitted with a donor rule.")
  profiles <- .pair(profiles, object$studies)
  local <- length(profiles) == 1L
  rows <- lapply(seq_along(profiles), function(j) {
    x <- profiles[[j]]
    # predict applies each trial's own centering, scale and kernel.
    score <- function(i, stage)
      stats::predict(object, x, study = i, method = stage, type = "score")
    donor <- if (local) stats::predict(object$donor, x, type = "score") else
      score(3L - j, "SepL")
    d <- donor > 0
    do.call(rbind, lapply(object$methods, function(stage) {
      target <- score(j, stage)
      if (any(!is.finite(target)) || any(!is.finite(donor)))
        stop("Nonfinite decision scores. Check covariate scales.")
      t <- target > 0
      data.frame(study = object$studies[j], method = stage, n = length(t),
                 both_shared = sum(t & d), target_only = sum(t & !d),
                 donor_only = sum(!t & d), neither_shared = sum(!t & !d),
                 agreement = mean(t == d), target_zero = sum(target == 0),
                 donor_zero = sum(donor == 0))
    }))
  })
  do.call(rbind, rows)
}
