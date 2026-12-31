# Keep a description of the model rather than a formula environment or rows.
propensity_model <- function(formula, method = c("logistic", "lasso", "ridge"),
                             folds = 3L, seed = 1235L) {
  method <- match.arg(method)
  if (!inherits(formula, "formula") || length(formula) != 2L)
    stop("Use a one-sided propensity formula such as ~ age + severity.")
  vars <- .column_terms(formula[[2L]])
  if (anyDuplicated(vars) || any(vars == "(Intercept)"))
    stop("Use distinct baseline covariates in the propensity model.")
  structure(list(covariates = vars, method = method,
                 folds = .count(folds, "folds", 3L),
                 seed = .count(seed, "seed", 0L)), class = "itr_propensity")
}

.ps_requested <- function(x) inherits(x, c("formula", "itr_propensity"))

.ps_input <- function(data, config, levels = NULL) {
  vars <- config$covariates
  if (!all(vars %in% names(data))) stop("Missing a propensity covariate.")
  if (is.null(levels)) {
    lev <- lapply(data[vars], function(x) if (is.factor(x)) as.character(base::levels(x)))
    levels <- lev[lengths(lev) > 0L]
    if (any(lengths(levels) < 2L) || any(vapply(levels, anyNA, logical(1))))
      stop("Check factor levels in the propensity model.")
  }
  list(x = .encode(data, list(covariates = vars, levels = levels)), levels = levels)
}

# Model only the observed assignment. No outcome enters this regression.
.ps_fit <- function(z, config, rows = seq_along(z$a)) {
  x <- z$ps$x[rows, , drop = FALSE]
  a <- z$a[rows]
  y <- as.numeric(a == 1)
  if (length(unique(y)) != 2L)
    stop("Both treatments are required in each propensity training split.")
  lambda <- NULL
  if (config$method == "logistic") {
    model <- stats::glm.fit(x, y, family = stats::binomial())
    if (model$rank < ncol(x) || model$df.residual <= 0L)
      stop("Rank-deficient propensity model or no residual degrees of freedom. ",
           "Check covariates and factor levels, or use ridge logistic regression.")
    margin <- (2 * y - 1) * model$linear.predictors
    if (!isTRUE(model$converged) || isTRUE(model$boundary) ||
        (all(margin >= 0) && any(margin > 0)))
      stop("Propensity model failed to converge or separates the arms. Check overlap.")
    b <- model$coefficients
  } else {
    if (!requireNamespace("glmnet", quietly = TRUE))
      stop("Install the optional glmnet package for lasso or ridge propensity models.")
    # Keep bootstrap copies of a participant in one penalty-selection fold.
    groups <- if (is.null(z$group)) rows else z$group[rows]
    first <- !duplicated(groups)
    if (min(table(a[first])) < config$folds)
      stop("Each arm needs at least 'folds' distinct participants in every ",
           "propensity training split.")
    ids <- .with_seed(config$seed, .make_folds(list(a = a[first]), config$folds))
    ids <- ids[match(groups, groups[first])]
    design <- x[, -1L, drop = FALSE]
    # glmnet requires two input columns and ignores constant columns.
    if (ncol(design) == 1L) design <- cbind(design, padding = 0)
    model <- glmnet::cv.glmnet(design, y, family = "binomial", foldid = ids,
                               alpha = if (config$method == "lasso") 1 else 0,
                               type.measure = "deviance")
    lambda <- model$lambda.min
    b <- as.numeric(stats::coef(model, s = "lambda.min"))[seq_len(ncol(x))]
  }
  if (any(!is.finite(b))) stop("Nonfinite propensity coefficients. Check treatment overlap.")
  list(coefficients = stats::setNames(as.numeric(b), colnames(x)), levels = z$ps$levels,
       method = config$method, lambda = lambda)
}

.ps_scores <- function(model, x, a, check = TRUE) {
  b <- model$coefficients
  if (!identical(colnames(x), names(b))) stop("Propensity covariate coding changed.")
  q <- stats::plogis(drop(x %*% b))
  if (any(!is.finite(q)) || any(q <= 0 | q >= 1) || any(!is.finite(1 / q)))
    stop("Estimated propensities must lie strictly between zero and one. Check overlap.")
  if (check && any(q < .01 | q > .99))
    warning("Estimated shared-arm probabilities outside [0.01, 0.99]. ",
            "Check treatment overlap and inverse weights. No probabilities were clipped.",
            call. = FALSE)
  p <- ifelse(a == 1, q, 1 - q)
  data.frame(shared_probability = q, observed_probability = p, weight = 1 / p,
             row.names = NULL)
}

.ps_summary <- function(scores, a, shared, other) {
  do.call(rbind, lapply(c(1, -1), function(k) {
    w <- scores$weight[a == k]
    q <- scores$shared_probability[a == k]
    data.frame(arm = if (k == 1) shared else other, n = length(w),
               min_shared = min(q), max_shared = max(q), max_weight = max(w),
               effective_n = sum(w / max(w))^2 / sum((w / max(w))^2), row.names = NULL)
  }))
}

# Refit once per tuning split and reuse the same probabilities across
# candidate penalties and stages. Only the full model leaves the fitting call.
.ps_prepare <- function(z, spec, id, basis) {
  model <- .ps_fit(z, spec$probability)
  scores <- .ps_scores(model, z$ps$x, z$a)
  model$diagnostics <- .ps_summary(scores, z$a, spec$shared, z$alternative)
  z$p <- scores$observed_probability
  for (k in seq_along(basis$folds)) {
    block <- basis$folds[[k]]
    split <- .ps_fit(z, spec$probability, block$index)
    p <- .ps_scores(split, z$ps$x, z$a, check = FALSE)$observed_probability
    basis$folds[[k]]$train_p <- p[block$index]
    basis$folds[[k]]$valid_p <- p[id == k]
  }
  list(data = z, model = model, basis = basis)
}

propensity_scores <- function(object, newdata = NULL, study = NULL) {
  if (!inherits(object, "itr_fit") || is.null(object$propensity))
    stop("Supply a rule fitted with a propensity formula or propensity_model().")
  if (is.null(newdata)) {
    js <- if (is.null(study)) seq_along(object$studies) else .study(object, study)
    return(do.call(rbind, lapply(js, function(j)
      data.frame(study = object$studies[[j]], object$propensity[[j]]$diagnostics))))
  }
  j <- if (is.null(study) && length(object$studies) == 1L) 1L else .study(object, study)
  spec <- object$spec
  model <- object$propensity[[j]]
  d <- .frame(newdata)
  a <- d[[spec$treatment]]
  if (is.null(a) || !is.atomic(a) || !is.null(dim(a)) || anyNA(a) ||
      !all(as.character(a) %in% c(spec$shared, object$alternatives[[j]])))
    stop("Supply the observed treatment labels for the fitted study.")
  x <- .ps_input(d, spec$probability, model$levels)$x
  .ps_scores(model, x, ifelse(as.character(a) == spec$shared, 1, -1))
}
