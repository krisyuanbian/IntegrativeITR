# The same covariate coordinates must have the same meaning in both trials.
.count <- function(x, name, min = 1L) {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) ||
      x < min || x > .Machine$integer.max || x != floor(x))
    stop(name, " must be a whole number >= ", min, call. = FALSE)
  as.integer(x)
}

.with_seed <- function(seed, code) {
  if (is.null(seed)) return(force(code))
  seed <- .count(seed, "seed", 0L)
  old <- get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  previous <- RNGkind()
  on.exit({
    # Restore the generator settings as well as the exact state, including
    # sessions that had no .Random.seed before the call.
    if (!identical(RNGkind(), previous))
      suppressWarnings(do.call(RNGkind, as.list(previous)))
    if (is.null(old)) {
      if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
        rm(".Random.seed", envir = .GlobalEnv)
    } else assign(".Random.seed", old, envir = .GlobalEnv)
  })
  set.seed(seed, "Mersenne-Twister", "Inversion", "Rejection")
  force(code)
}

.label <- function(x, name) {
  if (!is.character(x) || length(x) != 1L || is.na(x) || !nzchar(trimws(x)))
    stop(name, " must be a single nonempty name.", call. = FALSE)
  x
}

.numeric_vector <- function(x) is.numeric(x) && is.null(dim(x)) && all(is.finite(x))

.frame <- function(x) {
  if (!is.data.frame(x) || !nrow(x) || anyDuplicated(names(x)) ||
      anyNA(names(x)) || any(!nzchar(names(x))))
    stop("Use nonempty data frames with unique, nonempty column names.", call. = FALSE)
  as.data.frame(x)
}

.design <- function(data, vars) {
  data <- .frame(data)
  missing <- setdiff(vars, names(data))
  if (length(missing))
    stop("Missing covariates: ", paste(missing, collapse = ", "), call. = FALSE)
  predictors <- lapply(data[vars], function(v) {
    # scale() returns a one-column matrix, including for a single column.
    if (is.matrix(v) && ncol(v) == 1L && is.numeric(v)) return(as.numeric(v))
    v
  })
  if (!all(vapply(predictors, .numeric_vector, logical(1))))
    stop("Covariates must be finite numeric vectors. Encode factors first.", call. = FALSE)
  x <- do.call(cbind, unname(predictors))
  colnames(x) <- vars
  cbind("(Intercept)" = 1, x)
}

.pair <- function(studies, expected = NULL, size = if (is.null(expected)) 2L else length(expected)) {
  if (size == 1L && is.data.frame(studies)) studies <- list(studies)
  if (!is.list(studies) || is.data.frame(studies) || length(studies) != size)
    stop("Expected ", size, " trial data frame(s).", call. = FALSE)
  nm <- names(studies)
  if (is.null(nm)) {
    names(studies) <- if (is.null(expected)) paste0("study", seq_len(size)) else expected
  } else {
    if (anyNA(nm) || any(!nzchar(trimws(nm))) || anyDuplicated(nm))
      stop("Study names must be distinct and nonempty.", call. = FALSE)
    if (!is.null(expected)) {
      if (!setequal(nm, expected)) stop("Study names differ from the fitted studies.")
      studies <- studies[expected]
    }
  }
  lapply(studies, .frame)
}

.spec <- function(studies, outcome, treatment, shared_treatment, covariates, probability) {
  fields <- c(.label(outcome, "outcome"), .label(treatment, "treatment"))
  if (is.character(probability)) {
    fields <- c(fields, .label(probability, "probability"))
  } else if (!.numeric_vector(probability) || length(probability) != 1L ||
             probability != 0.5) {
    stop("Use 0.5 for balanced assignment or name the observed-arm probability column.")
  }
  if (anyDuplicated(fields)) stop("Outcome, treatment and probability must be distinct.")
  if (is.null(covariates)) {
    vars <- lapply(studies, function(z) setdiff(names(z), fields))
    if (!all(vapply(vars, setequal, logical(1), y = vars[[1L]])))
      stop("List the common covariates explicitly in covariates.")
    covariates <- vars[[1]]
  }
  if (!is.character(covariates) || !length(covariates) || anyNA(covariates) ||
      any(!nzchar(covariates)) || anyDuplicated(covariates) ||
      any(covariates %in% c(fields, "(Intercept)")))
    stop("Supply distinct covariate names, excluding outcome, arm, probability and intercept.")
  shared <- .label(as.character(shared_treatment), "shared_treatment")
  list(outcome = outcome, treatment = treatment, shared = shared,
       covariates = covariates, probability = probability)
}

# Check a complete input sample once. Probabilities that vary within an
# arm may be appropriate under stratified or covariate-based assignment.
.check_arm_probabilities <- function(positive, p, source = NULL) {
  by_arm <- lapply(split(p, positive), unique)
  if (length(by_arm) == 2L && all(lengths(by_arm) == 1L) &&
      abs(sum(unlist(by_arm)) - 1) > 1e-8) {
    where <- if (!is.null(source)) paste0(" in ", source)
    warning("Arm-specific probabilities do not sum to one", where,
            ". Check the observed-arm coding. For a probability q of the ",
            "positive arm use q for that arm and 1 - q for the alternative ",
            "(see observed_probability).", call. = FALSE)
  }
}

# Keep unused factor indicators in the schema so that studies and
# resamples have identical contrasts. Validate raw covariates only once.
.trial <- function(data, spec, alternative = NULL, resample = FALSE,
                   check_probability = !resample, propensity = NULL) {
  evaluation <- !is.null(alternative)
  X <- .encode(data, spec)
  y <- data[[spec$outcome]]
  a <- data[[spec$treatment]]
  if (is.null(y) || !.numeric_vector(y)) stop("Supply a finite numeric outcome.")
  if (is.null(a) || !is.atomic(a) || !is.null(dim(a)) || anyNA(a) ||
      any(!nzchar(trimws(as.character(a)))))
    stop("Missing or invalid treatment labels.")
  a <- as.character(a)
  if (is.null(alternative)) {
    if (all(y == y[1L])) stop("The training outcome must vary within each trial.")
    alternative <- setdiff(unique(a), spec$shared)
    if (length(alternative) != 1L || !(spec$shared %in% a))
      stop("Each training trial must contain the shared arm and one alternative.")
    if (!resample) {
      constant <- vapply(data[spec$covariates], function(v) all(v == v[1L]), logical(1))
      if (any(constant))
        stop("Remove constant covariates: ", paste(names(constant)[constant], collapse = ", "),
             ". The intercept is added automatically.", call. = FALSE)
    }
  } else if (!all(a %in% c(spec$shared, alternative))) {
    stop("Unexpected treatment in evaluation data.")
  }
  if (.ps_requested(spec$probability)) {
    arm <- ifelse(a == spec$shared, 1, -1)
    ps <- .ps_input(data, spec$probability, propensity$levels)
    # Scores are filled only when the corresponding training split is known.
    if (is.null(propensity) && evaluation)
      stop("Missing fitted propensity model.")
    p <- if (is.null(propensity)) rep(NA_real_, length(arm)) else
      .ps_scores(propensity, ps$x, arm, check_probability)$observed_probability
    return(list(X = X, y = y, a = arm, p = p, alternative = alternative, ps = ps))
  }
  p <- if (is.character(spec$probability)) data[[spec$probability]] else rep(0.5, nrow(X))
  if (is.null(p) || !.numeric_vector(p) || any(p <= 0 | p >= 1))
    stop("Observed-arm probabilities must be finite and strictly between 0 and 1.")
  if (check_probability && is.character(spec$probability))
    .check_arm_probabilities(a == spec$shared, p)
  list(X = X, y = y, a = ifelse(a == spec$shared, 1, -1), p = p,
       alternative = alternative)
}

.rows <- function(z, i) {
  list(X = z$X[i, , drop = FALSE], y = z$y[i], a = z$a[i], p = z$p[i])
}

# Fingerprint only the values used in fitting, independent of row labels,
# unselected columns and integer/double storage. Do not retain training rows.
.training_id <- function(z) {
  # In a bootstrap the assignment regression is refitted. A new value in a
  # covariate with a zero coefficient must still trigger a mismatch.
  inputs <- if (is.null(z$ps)) z$p else z$ps$x
  digest::digest(lapply(list(z$X, z$y, z$a, inputs), as.numeric),
                 algo = "xxhash64", serializeVersion = 2L)
}

# A second fingerprint identifies the complete training sample after a
# row permutation. Keep the ordered fingerprint for bootstrap fold checks.
# Break outcome ties with all remaining values, retaining duplicate rows.
.cohort_id <- function(z) {
  # An auxiliary sample may have no outcomes. Sort and compare these
  # records using only their covariates, treatment and probability.
  if (is.null(z$y)) z$y <- numeric(nrow(z$X))
  # The same participants can receive different estimates from different
  # studies. Identify them by the observed rule data, ignoring fitted p.
  if (!is.null(z$ps)) z$p <- rep(1, length(z$y))
  i <- if (!anyDuplicated(z$y)) order(z$y, method = "radix") else {
    x <- lapply(seq_len(ncol(z$X)), function(j) z$X[, j])
    do.call(order, c(list(z$y, z$a, z$p), x, list(method = "radix")))
  }
  .training_id(.rows(z, i))
}

# Check all available training trials, including the donor in a paired
# fit. An alternate outcome may be requested on the same participants.
.check_independent <- function(z, data, fit, study, fits = list(fit)) {
  possible <- Filter(function(f) length(z$y) %in% f$n, fits)
  if (!length(possible)) return(invisible(NULL))
  original <- data[[fit$spec$outcome]]
  if (.numeric_vector(original)) z$y <- original
  # Compute each ordinary fingerprint at most once across candidate fits.
  id <- ordered <- NULL
  for (f in possible) {
    if (is.null(f$cohort_id)) {
      # Older saved fits only have the ordered fingerprint.
      if (is.null(ordered)) ordered <- .training_id(z)
      reused <- ordered %in% f$training_id
    } else if (is.null(f$cohort_columns)) {
      if (is.null(id)) id <- .cohort_id(z)
      reused <- id %in% f$cohort_id
    } else {
      # The training samples in a Qiu fit can use different sets of covariates.
      matches <- function(i) {
        sample <- z
        sample$X <- z$X[, f$cohort_columns[[i]], drop = FALSE]
        if (!f$cohort_outcome[i]) sample$y <- NULL
        .cohort_id(sample) == f$cohort_id[i]
      }
      reused <- any(vapply(which(f$n == length(z$y)), matches, logical(1)))
    }
    if (reused)
      stop("Use independent evaluation participants for ", study, ".", call. = FALSE)
  }
}

observed_probability <- function(treatment, shared_probability, shared_treatment = 1) {
  label <- .label(as.character(shared_treatment), "shared_treatment")
  if (!length(treatment) || !is.atomic(treatment) || !is.null(dim(treatment)) ||
      anyNA(treatment) || any(!nzchar(trimws(as.character(treatment)))))
    stop("Supply a vector of observed treatment labels.")
  arm <- as.character(treatment)
  if (length(setdiff(unique(arm), label)) > 1L)
    stop("Use one shared arm and at most one alternative per study.")
  q <- shared_probability
  if (!.numeric_vector(q) || !length(q) || !length(q) %in% c(1L, length(arm)) ||
      any(q <= 0 | q >= 1))
    stop("Supply one shared-arm probability or one per row, strictly between 0 and 1.")
  ifelse(arm == label, q, 1 - q)
}

# Draw independent inputs, then correlate X3 with X1 in both samples.
simulate_itr <- function(n = c(100L, 100L), p = 10L, rho = 0.9, sd = 1,
                         seed = NULL, scenario = c("linear", "nonlinear"),
                         tau = 2.3, distribution = c("uniform", "normal")) {
  scenario <- match.arg(scenario)
  distribution <- match.arg(distribution)
  if (!.numeric_vector(tau) || length(tau) != 1L) stop("tau must be finite.")
  if (scenario == "nonlinear" && !missing(rho))
    warning("rho is ignored in the nonlinear scenario. Use tau for trial 2.", call. = FALSE)
  if (scenario == "linear" && !missing(tau))
    warning("tau is ignored in the linear scenario. Use rho for trial 2.", call. = FALSE)
  p <- .count(p, "p", 3L)
  if (!length(n) || length(n) > 2L || !is.numeric(n))
    stop("n must contain one or two study sizes.")
  n <- vapply(rep_len(n, 2L), .count, integer(1), name = "n", min = 2L)
  if (!.numeric_vector(rho) || length(rho) != 1L) stop("rho must be finite.")
  if (!.numeric_vector(sd) || length(sd) != 1L || sd < 0) stop("sd must be nonnegative.")
  one <- function(j) {
    values <- if (distribution == "uniform") stats::runif(n[j] * p, -1, 1) else
      stats::rnorm(n[j] * p)
    x <- matrix(values, nrow = n[j])
    colnames(x) <- paste0("X", seq_len(p))
    x[, 3L] <- 0.8 * x[, 3L] + 0.2 * x[, 1L]
    a <- 2 * stats::rbinom(n[j], 1, 0.5) - 1
    u <- x[, 1L]
    v <- x[, 2L]
    if (j == 1L) {
      main <- 1 + 2 * u + v^2 + u * v
      effect <- 0.2 - u - 2 * v
    } else {
      main <- 1 + 2 * u^2 + 1.5 * v + 0.5 * u * v
      effect <- 0.2 - u - 2 * rho * v
    }
    if (scenario == "nonlinear") effect <- exp(u) + exp(v) - c(2.2, tau)[j]
    data.frame(x, A = a, Y = main + a * effect + stats::rnorm(n[j], sd = sd))
  }
  .with_seed(seed, list(study1 = one(1L), study2 = one(2L)))
}
