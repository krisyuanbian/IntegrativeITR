fit_itr <- function(studies, outcome = "Y", treatment = "A", shared_treatment = 1,
                    covariates = NULL, probability = 0.5,
                    method = c("IntLF", "IntLS", "SepL", "OWL", "RWL", "AOL", "Q"),
                    lambda = c(0.005, 0.01, 0.02, 0.05, 0.1, 0.2),
                    kappa = c(0, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1, 2),
                    kappa2 = kappa, folds = 3L, seed = 1235L, maxit = NULL,
                    loss = "huber", alpha = NULL, ramp_width = 2,
                    kernel = c("linear", "rbf"), bandwidth = NULL,
                    formula = NULL, standardize = FALSE, donor = NULL,
                    nuisance_lambda = 0, crossfit = 1L, crossfit_seed = 2026L,
                    protocol = c("biometrics", "application", "enhanced"),
                    start = c("previous", "zero", "SepL")) {
  start <- match.arg(start)
  if (!is.logical(standardize) || length(standardize) != 1L || is.na(standardize))
    stop("standardize must be TRUE or FALSE.")
  if (!is.null(formula) && !missing(outcome) && inherits(formula, "formula") &&
      !identical(as.character(formula[[2L]]), outcome))
    stop("Supply a single, consistent outcome.")
  if (!is.null(donor) && missing(method)) method <- "IntLS"
  single <- is.data.frame(studies) || !is.null(donor) ||
    (is.list(studies) && length(studies) == 1L && length(method) == 1L &&
     method %in% c("SepL", "OWL", "RWL", "AOL", "Q"))
  if (single && is.null(donor) && missing(method)) method <- "SepL"
  method <- match.arg(method)
  if (method == "Q") {
    if (!missing(loss) && !identical(loss, "l2"))
      stop("Q uses squared outcome error. Omit loss or specify l2.")
    loss <- "l2"
  }
  opt <- .loss_options(loss, alpha, ramp_width)
  kernel <- match.arg(kernel)
  if (kernel == "rbf" && opt$alpha != 0)
    stop("Use a linear kernel for variable selection. RBF uses the RKHS norm.")
  if (!is.null(bandwidth) &&
      (kernel != "rbf" || !.numeric_vector(bandwidth) ||
       !length(bandwidth) || length(bandwidth) > (if (single) 1L else 2L) || any(bandwidth <= 0)))
    stop("Only RBF fits take a bandwidth. Supply one or two positive numbers.")
  if (method == "Q" && opt$alpha != 0) stop("Q supports only ridge penalties.")
  if (!is.null(donor) && method != "IntLS") stop("External rules require IntLS.")
  standalone <- method %in% c("OWL", "RWL", "AOL", "Q")
  if (standalone && !single) stop("OWL, RWL, AOL and Q require one trial.")
  first <- if (standalone) method else "SepL"
  if (start != "previous" && !method %in% c("IntLS", "IntLF"))
    stop("Nondefault starts apply only to integrative methods.")
  if (start != "previous" && (opt$shape %in% c("hinge", "ramp") ||
      (opt$shape == "l2" && opt$alpha == 0)))
    stop("This solver uses its own initialization. Omit start for hinge, ramp or ridge squared loss.")
  opt$start <- start
  if (single && is.null(donor) && !standalone && method != "SepL") stop("Supply a donor or two studies.")
  controls <- .nuisance_options(nuisance_lambda, crossfit, crossfit_seed)
  if (nuisance_lambda > 0 || crossfit > 1L) {
    if (method %in% c("Q", "OWL")) stop("Q and OWL have no nuisance regression.")
    opt$controls <- controls
  }
  eligible <- !.ps_requested(probability) && !standalone && opt$shape == "huber" && opt$alpha == 0 &&
    is.null(opt$controls) && !standardize
  if (missing(protocol) && !eligible) protocol <- "enhanced"
  protocol <- match.arg(protocol)
  if (protocol != "enhanced" && .ps_requested(probability))
    stop("For estimated propensities, omit protocol or use protocol = 'enhanced'.")
  if (protocol != "enhanced" && !eligible)
    stop("The published protocols require SepL, IntLS or IntLF with Huber ridge, ",
         "no standardization and the original baseline. Use protocol = 'enhanced' for extensions.")
  if (protocol == "application" && (single || kernel != "linear"))
    stop("The application protocol requires two trials and a linear rule.")
  opt$protocol <- protocol
  if (is.null(maxit)) maxit <- if (protocol == "enhanced") 1000L else 100L
  if (protocol == "application") {
    if (missing(lambda)) lambda <- c(.01, .02, .05, .1, .2, .5)
    if (missing(kappa)) kappa <- c(0, .1, .2, .5, 1, 1.5, 2)
  } else if (protocol == "biometrics" && kernel == "rbf") {
    if (missing(lambda)) lambda <- c(.0001, .001, .01, .1, .2)
    if (missing(kappa)) kappa <- c(0, .05, .1, .2, .5, 1, 1.5)
  }
  resample <- inherits(studies, "itr_resample")
  groups <- if (resample) attr(studies, "bootstrap_groups")
  if (resample) studies <- unclass(studies)
  studies <- .pair(studies, size = if (single) 1L else 2L)
  idx <- seq_along(studies)
  spec <- .inputs(studies, outcome, treatment, shared_treatment, covariates, probability, formula)
  z <- lapply(studies, .trial, spec = spec, resample = resample)
  if (!is.null(opt$controls) || .ps_requested(spec$probability)) for (j in idx)
    z[[j]]$group <- if (is.null(groups)) seq_len(nrow(z[[j]]$X)) else groups[[j]]
  .fit_trials(studies, z, spec, controls, method, first, lambda, kappa, kappa2,
              folds, seed, maxit, opt, kernel, bandwidth, standardize, donor,
              report_limits = !resample)
}

.nuisance_options <- function(nuisance_lambda, crossfit, crossfit_seed) {
  if (!.numeric_vector(nuisance_lambda) || length(nuisance_lambda) != 1L ||
      nuisance_lambda < 0) stop("Use a single nonnegative nuisance_lambda.")
  crossfit <- .count(crossfit, "crossfit")
  crossfit_seed <- .count(crossfit_seed, "crossfit_seed", 0L)
  list(nuisance_lambda = nuisance_lambda, crossfit = crossfit,
       crossfit_seed = crossfit_seed)
}

# The published procedure initializes each stage from its predecessor.
.sharing_start <- function(start, separate, previous = separate) {
  switch(start, previous = previous, zero = numeric(length(separate)), SepL = separate)
}

.fit_trials <- function(studies, z, spec, controls, method, first, lambda, kappa,
                        kappa2, folds, seed, maxit, opt, kernel, bandwidth,
                        standardize, donor, report_limits = TRUE) {
  idx <- seq_along(z)
  single <- length(z) == 1L
  alternatives <- vapply(z, function(s) s$alternative, character(1))
  maxit <- .count(maxit, "maxit")
  protocol <- if (is.null(opt$protocol)) "enhanced" else opt$protocol
  published <- protocol != "enhanced"
  grid <- function(x, name) .grid(x, name, published)
  grids <- stats::setNames(list(grid(lambda, "lambda")), first)
  if (method %in% c("IntLS", "IntLF")) grids$IntLS <- grid(kappa, "kappa")
  if (method == "IntLF") grids$IntLF <- grid(kappa2, "kappa2")
  if (any(grids[[first]] == 0) && !opt$shape %in% c("huber", "l2"))
    stop("Use positive lambda for ", opt$loss, " loss.")
  if (length(bandwidth) > 1L && !is.null(names(bandwidth))) {
    if (!setequal(names(bandwidth), names(z))) stop("Bandwidth names must match the trials.")
    bandwidth <- bandwidth[names(z)]
  }
  ids <- sharing <- vector("list", length(idx))
  if (any(lengths(grids) > 1L)) {
    splits <- .protocol_folds(z, folds, seed, protocol)
    ids <- splits$separate
    sharing <- splits$sharing
  }
  basis <- lapply(idx, function(j) {
    width <- if (is.null(bandwidth)) NULL else rep_len(bandwidth, length(idx))[j]
    partner <- if (single) list(X = z[[j]]$X[FALSE, , drop = FALSE]) else z[[3L-j]]
    .bases(z[[j]], partner, ids[[j]], kernel, width, standardize, published)
  })
  names(basis) <- names(z)
  start <- if (is.null(opt$start)) "previous" else opt$start
  if (.ps_requested(spec$probability)) {
    propensity <- stats::setNames(vector("list", length(idx)), names(z))
    for (j in idx) {
      prep <- .ps_prepare(z[[j]], spec, ids[[j]], basis[[j]])
      z[[j]] <- prep$data
      basis[[j]] <- prep$basis
      propensity[[j]] <- prep$model
    }
  }
  model <- lapply(idx, function(j) {
    init <- if (kernel == "linear") numeric(ncol(z[[j]]$X)) else
      numeric(ncol(basis[[j]]$full$train))
    base <- .stage(z[[j]], ids[[j]], basis[[j]], init, first, grids[[first]], opt, maxit)
    stats::setNames(list(base), first)
  })
  names(model) <- names(z)
  if (method %in% c("IntLS", "IntLF")) {
    for (j in idx) {
      sep <- model[[j]]$SepL
      if (single) {
        donor_score <- .donor_score(donor, spec, z[[j]]$X)
      } else {
        # Apply the donor trial's training map on both trial populations.
        other <- 3L - j
        donor_beta <- model[[other]]$SepL$beta
        info <- basis[[other]]$full
        if (!is.null(info$active)) donor_beta <- donor_beta[info$active]
        donor_score <- drop(info$cross %*% donor_beta)
        if (method == "IntLF") other_score <- drop(info$train %*% donor_beta)
      }
      integrated <- basis[[j]]
      if (!identical(sharing[[j]], ids[[j]]))
        integrated <- .bases(z[[j]], z[[3L-j]], sharing[[j]], kernel, NULL, published = TRUE)
      ls_init <- .sharing_start(start, sep$beta)
      ls <- .stage(z[[j]], sharing[[j]], integrated, ls_init, "IntLS", grids$IntLS,
                   opt, maxit, lambda = sep$penalty, donor_score = donor_score,
                   previous = sep)
      model[[j]]$IntLS <- ls
      if (method == "IntLF") {
        lf_init <- .sharing_start(start, sep$beta, ls$beta)
        model[[j]]$IntLF <- .stage(z[[j]], sharing[[j]], integrated, lf_init,
                                   "IntLF", grids$IntLF, opt, maxit,
                                   lambda = sep$penalty, kappa = ls$penalty,
                                   donor_score = donor_score,
                                   other_score = other_score, previous = ls)
      }
    }
  }
  centers <- widths <- NULL
  if (kernel == "rbf") {
    if (!published) {
      for (j in idx) model[[j]] <- lapply(model[[j]], .expand_rbf, basis = basis[[j]]$full)
    }
    centers <- lapply(basis, function(b) b$full$centers)
    widths <- vapply(basis, function(b) b$full$width, numeric(1))
  }
  limits <- sum(vapply(model, function(stages) sum(vapply(stages, function(m)
    if (is.null(m$iteration_limits)) 0 else m$iteration_limits, numeric(1))), numeric(1)))
  if (report_limits) .warn_limits(limits)
  fit <- structure(list(protocol = protocol, iteration_limits = limits,
                 sharing_folds = sharing, spec = spec, nuisance = controls, method = method, methods = names(grids),
                 maxit = maxit, training_id = vapply(z, .training_id, character(1)),
                 cohort_id = vapply(z, .cohort_id, character(1)),
                 standardize = standardize, donor = donor,
                 inactive = lapply(basis, function(b) b$full$inactive),
                 scaling = lapply(basis, function(b) b$full$scaling),
                 loss = opt$loss, alpha = opt$alpha, ramp_width = opt$width,
                 kernel = kernel, centers = centers, bandwidth = widths,
                 bandwidth_input = bandwidth,
                 studies = names(z), alternatives = alternatives,
                 n = vapply(studies, nrow, integer(1)), models = model, folds = ids),
            class = "itr_fit")
  if (method %in% c("IntLS", "IntLF")) fit$start <- start
  if (.ps_requested(spec$probability)) fit$propensity <- propensity
  fit
}

# Resampling collects these counts in the caller, including parallel jobs.
.warn_limits <- function(limits, scope = "") {
  if (limits > 0)
    warning(limits, " BFGS fit(s) reached maxit", scope, ", including tuning fits. ",
            "The published protocol retains those iterates. Inspect iteration_limits ",
            "and increase maxit for a convergence check.", call. = FALSE)
}

.study <- function(object, study) {
  if (is.character(study) && length(study) == 1L && study %in% object$studies)
    return(match(study, object$studies))
  if (is.numeric(study) && length(study) == 1L && study %in% seq_along(object$studies))
    return(as.integer(study))
  stop("Specify a fitted study name or index.", call. = FALSE)
}

.method <- function(object, method) {
  if (length(method) != 1L || !is.character(method) || !(method %in% object$methods))
    stop("Choose a fitted method: ", paste(object$methods, collapse = ", "), call. = FALSE)
  method
}

coef.itr_fit <- function(object, method = object$method, ...) {
  method <- .method(object, method)
  beta <- lapply(object$models, function(x) x[[method]]$beta)
  if (!is.null(object$centers)) return(beta)
  if (isTRUE(object$standardize)) beta <- Map(.original, beta, object$scaling)
  ans <- do.call(cbind, unname(beta))
  colnames(ans) <- object$studies
  ans
}

predict.itr_fit <- function(object, newdata, study, type = c("treatment", "score", "rule"),
                            method = object$method, ...) {
  if (missing(study) && length(object$studies) == 1L) study <- 1L
  type <- match.arg(type)
  j <- .study(object, study)
  m <- .method(object, method)
  x <- .encode(newdata, object$spec)
  s <- as.vector(.features(object, x, j) %*% object$models[[j]][[m]]$beta)
  switch(type, score = s, rule = ifelse(s > 0, 1, -1),
         treatment = ifelse(s > 0, object$spec$shared, object$alternatives[[j]]))
}

summary.itr_fit <- function(object, ...) {
  do.call(rbind, lapply(seq_along(object$studies), function(j) {
    do.call(rbind, lapply(object$methods, function(m) {
      z <- object$models[[j]][[m]]
      data.frame(study = object$studies[j], n = object$n[[j]], method = m,
                 loss = if (is.null(object$loss)) "huber" else object$loss,
                 solver = if (is.null(z$solver)) "BFGS" else z$solver,
                 parameter = switch(m, IntLS = "kappa", IntLF = "kappa2", "lambda"),
                 selected = z$penalty,
                 cv_value = if (is.null(z$fold_values)) NA_real_ else
                   mean(z$fold_values[, match(z$penalty, z$grid)]),
                 objective = z$objective, evaluations = z$evaluations)
    }))
  }))
}

print.itr_fit <- function(x, ...) {
  cat("Treatment rules  |  ", x$method, "\n", sep = "")
  if (!is.null(x$protocol)) cat("Protocol ", x$protocol, "\n", sep = "")
  if (!is.null(x$loss)) cat("Loss ", x$loss, "  |  kernel ", x$kernel,
                            "  |  alpha ", x$alpha, "\n", sep = "")
  for (j in seq_along(x$studies)) cat(x$studies[j], " (n = ", x$n[[j]], ")  ",
                      x$spec$shared, " vs ", x$alternatives[[j]], "\n", sep = "")
  print(summary(x)[, c("study", "method", "parameter", "selected", "cv_value")],
        row.names = FALSE)
  invisible(x)
}
