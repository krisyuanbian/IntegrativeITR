# All comparisons use the same evaluation rows. The two IPW ratios have
# separate denominators. No observations on one side means no estimate.
.evaluate <- function(object, studies, methods, outcome, check_probability = TRUE,
                      conf_level = NULL) {
  studies <- .pair(studies, object$studies)
  spec <- object$spec
  spec$outcome <- .label(outcome, "outcome")
  if (spec$outcome %in% c(spec$covariates, spec$treatment,
                          if (is.character(spec$probability)) spec$probability else if (.ps_requested(spec$probability)) spec$probability$covariates))
    stop("Evaluation outcome cannot also be a covariate, arm or probability.")
  if (!is.character(methods) || !length(methods) || any(!methods %in% object$methods))
    stop("Choose at least one fitted method.")
  do.call(rbind, lapply(seq_along(studies), function(j) {
    z <- .trial(studies[[j]], spec, object$alternatives[[j]], check_probability = check_probability,
                propensity = object$propensity[[j]])
    if (!is.null(conf_level))
      .check_independent(z, studies[[j]], object, object$studies[j])
    if (inherits(object, "itr_related"))
      return(.evaluation_row(z, .rule_scores(object, z$X) > 0, NA,
                             object$studies[j], object$methods, conf_level))
    X <- .features(object, z$X, j)
    sep <- if (is.null(object$models[[j]]$SepL)) NA else drop(X %*% object$models[[j]]$SepL$beta) > 0
    do.call(rbind, lapply(unique(methods), function(m) {
      shared <- drop(X %*% object$models[[j]][[m]]$beta) > 0
      .evaluation_row(z, shared, sep, object$studies[j], m, conf_level)
    }))
  }))
}

.evaluation_row <- function(z, shared, sep, study, m, conf_level) {
  good <- shared == (z$a == 1)
  v <- .value(z, good)
  rev <- .value(z, !good)
  result <- data.frame(study = study, method = m, n = length(good),
             matches = sum(good), value = v, opposite = rev, benefit = v - rev,
             shared_rate = mean(shared), changed_from_SepL = mean(shared != sep))
  if (!is.null(conf_level)) {
    result <- cbind(result, .value_intervals(z, good, v, rev, conf_level))
  }
  result
}

evaluate_itr <- function(object, studies, methods = object$methods,
                         outcome = object$spec$outcome, conf_level = NULL) {
  if (!inherits(object, c("itr_fit", "itr_cv", "itr_related")))
    stop("Supply a fitted rule or cv_itr result.")
  if (!is.null(conf_level) && (!.numeric_vector(conf_level) ||
      length(conf_level) != 1L || conf_level <= 0 || conf_level >= 1))
    stop("conf_level must be a number strictly between zero and one.")
  if (inherits(object, "itr_cv")) {
    if (!missing(methods)) stop("Omit methods to evaluate the selected rule in each trial.")
    out <- .cv_test(object, studies, if (!missing(outcome)) outcome,
      function(z, shared, sep, study, m)
        .evaluation_row(z, shared, sep, study, m, conf_level))
  } else {
    out <- .evaluate(object, studies, methods, outcome, conf_level = conf_level)
  }
  if (!is.null(conf_level) && anyNA(out$benefit_se))
    warning("Intervals need at least two observations in each contributing group.",
            call. = FALSE)
  if (anyNA(out$benefit))
    warning("An evaluation group has no matches or no nonmatches. Undefined estimates are NA.",
            call. = FALSE)
  out
}

# This resamples participants within each study independently, then repeats
# every tuning stage. Repeated copies retain their original fold membership.
bootstrap_itr <- function(object, studies, B = 100L, seed = 2026L, maxit = NULL,
                          profiles = NULL, workers = 1L) {
  if (!inherits(object, "itr_fit")) stop("Supply an itr_fit object.")
  studies <- .pair(studies, object$studies)
  B <- .count(B, "B", 2L)
  if (is.null(maxit)) maxit <- if (is.null(object$maxit)) 1000L else object$maxit
  maxit <- .count(maxit, "maxit")
  if (is.null(object$training_id))
    stop("Refit this older model to verify row order before bootstrap resampling.")
  spec <- object$spec
  for (j in seq_along(studies)) {
    z <- .trial(studies[[j]], spec, object$alternatives[j], propensity = object$propensity[[j]])
    if (nrow(z$X) != object$n[j] || length(unique(z$a)) != 2L ||
        !identical(.training_id(z), object$training_id[[j]]))
      stop("Use the original training values and row order for ", object$studies[j], ".")
  }
  grids <- lapply(object$models[[1L]], function(x) x$grid)
  kernel <- if (is.null(object$centers)) "linear" else "rbf"
  if (is.null(profiles) && kernel == "rbf") profiles <- studies
  if (!is.null(profiles)) {
    profiles <- .pair(profiles, object$studies)
    for (d in profiles) .encode(d, spec)
  }
  scores <- lapply(profiles, function(d) matrix(NA_real_, nrow(d), B))
  base <- draws <- se <- NULL
  if (kernel == "linear") {
    base <- stats::coef(object)
    draws <- array(NA_real_, c(dim(base), B), dimnames = c(dimnames(base), list(NULL)))
  }
  loss <- if (is.null(object$loss)) "huber" else object$loss
  width <- if (is.null(object$ramp_width)) 2 else object$ramp_width
  errors <- rep(NA_character_, B)
  draw_limits <- rep(NA_real_, B)
  oob <- vector("list", B)
  args <- list(outcome = spec$outcome, treatment = spec$treatment,
               shared_treatment = spec$shared, covariates = spec$covariates,
               probability = spec$probability, method = object$method,
               lambda = grids[[1L]], kappa = grids$IntLS, kappa2 = grids$IntLF,
               maxit = maxit, seed = NULL, loss = loss, alpha = object$alpha,
               ramp_width = width, kernel = kernel, bandwidth = object$bandwidth_input,
               standardize = isTRUE(object$standardize), donor = object$donor)
  if (!is.null(object$start)) args$start <- object$start
  args$protocol <- if (is.null(object$protocol)) "enhanced" else object$protocol
  ids <- object$folds
  if (args$protocol == "application")
    ids <- list(separate = ids, sharing = object$sharing_folds)
  args <- c(args, object$nuisance)
  jobs <- .with_seed(seed, lapply(seq_len(B), function(b)
    list(b = b, index = lapply(object$n, function(n) sample.int(n, n, replace = TRUE)))))
  result <- .map_jobs(jobs, .bootstrap_job, workers, studies = studies,
                      profiles = profiles, ids = ids, args = args)
  for (b in seq_len(B)) {
    r <- result[[b]]
    if (!is.null(r$error)) {
      errors[b] <- r$error
      next
    }
    if (kernel == "linear") draws[, , b] <- r$coef
    draw_limits[b] <- r$iteration_limits
    for (j in seq_along(profiles)) scores[[j]][, b] <- r$scores[[j]]
    oob[b] <- list(r$oob)
  }
  valid <- is.na(errors)
  if (sum(valid) < 2L)
    stop("Fewer than two successful bootstrap fits. First error: ", errors[!valid][1L])
  if (any(!valid)) warning(sum(!valid), " of ", B, " bootstrap fits failed. Inspect errors.")
  limits <- sum(draw_limits, na.rm = TRUE)
  .warn_limits(limits, " across completed bootstrap draws")
  if (!is.null(draws)) se <- apply(draws[, , valid, drop = FALSE], 1:2, stats::sd)
  stability <- lapply(scores, function(s) {
    keep <- s[, valid, drop = FALSE]
    data.frame(mean_score = rowMeans(keep), score_sd = apply(keep, 1, stats::sd),
               shared_frequency = rowMeans(keep > 0))
  })
  list(method = object$method, protocol = args$protocol, kernel = kernel, loss = loss, maxit = maxit,
       successful = sum(valid), iteration_limits = limits, draw_iteration_limits = draw_limits,
       estimates = base, se = se, coefficients = draws, stability = stability,
       oob = do.call(rbind, oob), errors = errors)
}

# Influence functions for two self-normalized ratios on the same cohort.
.value_intervals <- function(z, good, value, opposite, level) {
  n <- length(good)
  critical <- stats::qnorm((1 - level) / 2, lower.tail = FALSE)
  influence <- function(i, mu) {
    if (sum(i) < 2L) return(rep(NA_real_, n))
    w <- i / z$p
    w * (z$y - mu) / mean(w)
  }
  effective <- function(i) {
    w <- 1 / z$p[i]
    if (length(w)) sum(w)^2 / sum(w^2) else 0
  }
  interval <- function(x, u, label) {
    se <- stats::sd(u) / sqrt(n)
    stats::setNames(list(se, x - critical * se, x + critical * se),
                    paste0(label, c("_se", "_lower", "_upper")))
  }
  a <- influence(good, value)
  b <- influence(!good, opposite)
  data.frame(conf_level = level, effective_n = effective(good),
             opposite_effective_n = effective(!good),
             interval(value, a, "value"), interval(opposite, b, "opposite"),
             interval(value - opposite, a - b, "benefit"))
}
