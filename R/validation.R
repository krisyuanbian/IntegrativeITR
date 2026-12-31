# Each candidate represents a complete training algorithm. Its penalties
# are re-tuned from scratch inside every candidate-selection split.
.cv_candidates <- function(candidates, dots) {
  valid <- function(x) is.list(x) && !is.data.frame(x) && (!length(x) ||
    (!is.null(names(x)) && !anyNA(names(x)) && all(nzchar(trimws(names(x)))) &&
       !anyDuplicated(names(x))))
  if (!valid(candidates) || !length(candidates) || !valid(dots))
    stop("Use distinct names for candidates and all shared arguments.")
  tuning <- c("method", "lambda", "kappa", "kappa2", "loss", "kernel",
              "alpha", "bandwidth", "ramp_width", "standardize", "maxit",
              "nuisance_lambda", "crossfit", "crossfit_seed", "protocol", "start")
  if (!all(names(dots) %in% c(tuning, "outcome", "treatment", "shared_treatment",
                              "probability", "formula", "covariates")))
    stop("Unknown common argument. Supply a pair of trials and named fit options.")
  lapply(candidates, function(x) {
    if (!valid(x) || !all(names(x) %in% tuning))
      stop("Candidates may override named model and tuning options only.")
    c(dots[setdiff(names(dots), names(x))], x)
  })
}

# Retain only row positions and predictions for the evaluation cohorts.
.cv_fit <- function(train, spec, args, folds) {
  if (identical(args$method, "SepL")) args$start <- NULL
  do.call(.refit_itr, c(list(studies = train, outcome = spec$outcome,
                          treatment = spec$treatment, probability = spec$probability,
                          shared_treatment = spec$shared, covariates = spec$covariates,
                          folds = folds, seed = NULL), args))
}

.split_rows <- function(studies, ids, k, keep) {
  Map(function(d, i) d[(i == k) == keep, , drop = FALSE], studies, ids)
}

.cv_predict <- function(fit, test, study, method = fit$method) {
  stats::predict(fit, test[[study]], study, type = "score", method = method)
}

.cv_policy <- function(min_gain, candidates, trials) {
  if (is.null(min_gain)) return(NULL)
  if (!.numeric_vector(min_gain) || any(min_gain < 0) ||
      !length(min_gain) %in% c(1L, length(trials)))
    stop("min_gain must be one nonnegative number or one per trial.")
  if (length(min_gain) == 1L) {
    min_gain <- rep(unname(min_gain), length(trials))
  } else {
    if (!setequal(names(min_gain), trials))
      stop("Name each min_gain by trial.")
    min_gain <- min_gain[trials]
  }
  names(min_gain) <- trials
  separate <- which(vapply(candidates, function(x)
    identical(x[["method"]], "SepL"), logical(1)))
  if (length(separate) != 1L)
    stop("For min_gain, include exactly one candidate with method = 'SepL'.")
  list(reference = names(candidates)[separate], min_gain = min_gain)
}

# Apply the same prespecified selection rule in every outer training pair
# and again on the full development sample. No outer outcomes enter here.
.cv_choose <- function(value, policy) {
  best <- apply(value, 2L, function(v) {
    if (all(is.na(v))) stop("No candidate has any inner validation matches.")
    which.max(v)
  })
  choice <- stats::setNames(rownames(value)[best], colnames(value))
  if (!is.null(policy)) {
    ref <- value[policy$reference, ]
    if (anyNA(ref)) stop("The SepL candidate needs inner validation matches in each trial.")
    gain <- value[cbind(best, seq_along(best))] - ref
    choice[gain <= policy$min_gain] <- policy$reference
  }
  choice
}

.cv_job <- function(job, studies, spec, candidates, inner, folds, policy) {
  train <- .split_rows(studies, job$ids, job$k, FALSE)
  z <- lapply(train, .trial, spec = spec, resample = TRUE)
  splits <- .with_seed(job$seed, {
    ids <- lapply(z, .make_folds, folds = inner)
    tuning <- lapply(seq_len(inner), function(k)
      Map(function(d, id) .make_folds(.rows(d, id != k), folds), z, ids))
    list(ids = ids, tuning = tuning, final = lapply(z, .make_folds, folds = folds))
  })
  # Hold out both studies together. No outcome or fitted summary from
  # either validation block enters that split's tuning or training.
  value <- matrix(NA_real_, length(candidates), 2L,
                  dimnames = list(names(candidates), names(train)))
  limits <- 0
  for (a in seq_along(candidates)) {
    pred <- lapply(z, function(d) numeric(length(d$y)))
    for (k in seq_len(inner)) {
      tr <- .split_rows(train, splits$ids, k, FALSE)
      te <- .split_rows(train, splits$ids, k, TRUE)
      fit <- .cv_fit(tr, spec, candidates[[a]], splits$tuning[[k]])
      limits <- limits + fit$iteration_limits
      for (j in 1:2) {
        held <- splits$ids[[j]] == k
        pred[[j]][held] <- .cv_predict(fit, te, j)
        # The assignment model is shared by every candidate on this split.
        if (a == 1L && !is.null(fit$propensity))
          z[[j]]$p[held] <- propensity_scores(fit, te[[j]], j)$observed_probability
      }
    }
    for (j in 1:2)
      value[a, j] <- .value(z[[j]], (pred[[j]] > 0) == (z[[j]]$a == 1))
  }
  label <- .cv_choose(value, policy)
  # Keep each winner's own paired donor fit, even if the other trial
  # selects a different candidate.
  winners <- unique(c(unname(label), policy$reference))
  fits <- lapply(winners, function(a) .cv_fit(train, spec, candidates[[a]], splits$final))
  names(fits) <- winners
  limits <- limits + sum(vapply(fits, function(f) f$iteration_limits, numeric(1)))
  if (!job$k) return(list(choice = label, fits = fits, inner_value = value,
                          iteration_limits = limits))
  test <- .split_rows(studies, job$ids, job$k, TRUE)
  rows <- lapply(1:2, function(j) {
    fit <- fits[[label[j]]]
    stages <- fit$models[[j]]
    s <- .cv_predict(fit, test, j)
    ref <- if (is.null(policy)) fit else fits[[policy$reference]]
    separate <- .cv_predict(ref, test, j, "SepL")
    rows <- data.frame(study = names(train)[j], row = which(job$ids[[j]] == job$k),
               fold = job$k, candidate = unname(label[j]), method = fit$method,
               score = s, separate = separate,
               lambda = stages$SepL$penalty,
               kappa = if (is.null(stages$IntLS)) 0 else stages$IntLS$penalty,
               kappa2 = if (is.null(stages$IntLF)) 0 else stages$IntLF$penalty)
    if (!is.null(fit$propensity))
      rows$observed_probability <- propensity_scores(fit, test[[j]], j)$observed_probability
    rows
  })
  list(predictions = do.call(rbind, rows), inner_value = value, iteration_limits = limits)
}

cv_itr <- function(studies,
                   candidates = list(separate = list(method = "SepL"),
                                     summary = list(method = "IntLS"),
                                     full = list(method = "IntLF")),
                   outer = 5L, inner = 3L, folds = 3L, seed = 1235L,
                   workers = 1L, refit = TRUE, ..., min_gain = NULL) {
  studies <- .pair(studies)
  dots <- list(...)
  candidates <- .cv_candidates(candidates, dots)
  if (all(c("formula", "outcome") %in% names(dots)) &&
      inherits(dots$formula, "formula") &&
      !identical(as.character(dots$formula[[2L]]), dots$outcome))
    stop("Supply a single, consistent outcome.")
  defaults <- list(outcome = "Y", treatment = "A", shared_treatment = 1,
                   covariates = NULL, probability = 0.5, formula = NULL)
  fields <- intersect(names(dots), names(defaults))
  defaults[fields] <- dots[fields]
  spec <- do.call(.inputs, c(list(studies = studies), defaults))
  # Drop formula environments before dispatching tasks.
  candidates <- lapply(candidates, function(x) x[setdiff(names(x), names(defaults))])
  policy <- .cv_policy(min_gain, candidates, names(studies))
  outer <- .count(outer, "outer", 2L)
  inner <- .count(inner, "inner", 2L)
  folds <- .count(folds, "folds", 2L)
  if (!is.logical(refit) || length(refit) != 1L || is.na(refit))
    stop("refit must be TRUE or FALSE.")
  z <- lapply(studies, .trial, spec = spec)
  jobs <- .with_seed(seed, {
    ids <- lapply(z, .make_folds, folds = outer)
    seeds <- sample.int(.Machine$integer.max, outer + 1L)
    lapply(0:outer, function(k) list(ids = ids, k = k, seed = seeds[k + 1L]))
  })
  results <- .map_jobs(jobs[-1L], .cv_job, workers, studies = studies, spec = spec,
                       candidates = candidates, inner = inner, folds = folds, policy = policy)
  pred <- do.call(rbind, lapply(results, function(x) x$predictions))
  pred <- pred[order(match(pred$study, names(studies)), pred$row), ]
  rownames(pred) <- NULL
  metrics <- do.call(rbind, lapply(1:2, function(j) {
    r <- pred[pred$study == names(studies)[j], ]
    if (.ps_requested(spec$probability)) z[[j]]$p <- r$observed_probability
    .gain(z[[j]], r$score > 0, r$separate > 0, names(studies)[j])
  }))
  final <- if (refit) .cv_job(jobs[[1L]], studies, spec, candidates, inner, folds, policy)
  fold_limits <- vapply(results, function(x) x$iteration_limits, numeric(1))
  limits <- sum(fold_limits, final$iteration_limits)
  .warn_limits(limits, " across nested validation and any final refit")
  selected <- unique(pred[c("study", "fold", "candidate", "method",
                            "lambda", "kappa", "kappa2")])
  selected <- selected[order(match(selected$study, names(studies)), selected$fold), ]
  rownames(selected) <- NULL
  structure(list(performance = metrics, selections = selected, predictions = pred,
       iteration_limits = limits, fold_iteration_limits = fold_limits,
       inner_value = lapply(results, function(x) x$inner_value), final = final,
       policy = policy, studies = names(studies)), class = "itr_cv")
}

.gain <- function(z, shared, sep, study) {
  match <- shared == (z$a == 1)
  w <- 1 / z$p[match]
  v <- .value(z, match)
  v0 <- .value(z, sep == (z$a == 1))
  data.frame(study = study, n = length(shared), matches = sum(match),
             effective_n = if (length(w)) sum(w)^2 / sum(w^2) else 0,
             value = v, separate_value = v0, gain = v - v0,
             changed = mean(shared != sep), to_shared = mean(shared & !sep),
             from_shared = mean(!shared & sep), shared_rate = mean(shared))
}

borrowing_itr <- function(object, studies) {
  if (!inherits(object, "itr_fit")) stop("Supply a fitted treatment rule.")
  if (!"SepL" %in% object$methods) stop("Borrowing diagnostics require a SepL baseline.")
  studies <- .pair(studies, object$studies)
  do.call(rbind, lapply(seq_along(studies), function(j) {
    z <- .trial(studies[[j]], object$spec, object$alternatives[j],
                propensity = object$propensity[[j]])
    sep <- .cv_predict(object, studies, j, "SepL") > 0
    stages <- object$models[[j]]
    do.call(rbind, lapply(object$methods, function(m) {
      shared <- .cv_predict(object, studies, j, m) > 0
      data.frame(method = m,
                 kappa = if (m == "SepL") 0 else stages$IntLS$penalty,
                 kappa2 = if (m == "IntLF") stages$IntLF$penalty else 0,
                 .gain(z, shared, sep, names(studies)[j]))
    }))
  }))
}
