.column_terms <- function(x) {
  if (is.name(x) && as.character(x) != ".") return(as.character(x))
  if (is.call(x) && length(x) == 3L && identical(x[[1L]], as.name("+")))
    return(c(.column_terms(x[[2L]]), .column_terms(x[[3L]])))
  stop("Only additive column names are supported. Precompute other terms.")
}

# Read bare column names directly. No formula environment or source data
# travel with a fitted rule, and transformations cannot see held-out rows.
.inputs <- function(studies, outcome, treatment, shared_treatment, covariates,
                    probability, formula) {
  if (inherits(outcome, "formula")) {
    if (!is.null(formula)) stop("Supply one formula.")
    formula <- outcome
    outcome <- "Y"
  }
  if (!is.null(formula)) {
    if (!inherits(formula, "formula") || length(formula) != 3L ||
        !is.name(formula[[2L]]) || !is.null(covariates))
      stop("Use a formula such as Y ~ X1 + X2 and omit the covariates argument.")
    covariates <- .column_terms(formula[[3L]])
    lhs <- as.character(formula[[2L]])
    if (!identical(outcome, "Y") && !identical(outcome, lhs))
      stop("The outcome and formula conflict.")
    outcome <- lhs
  }
  estimate <- .ps_requested(probability)
  if (estimate) {
    if (inherits(probability, "formula")) probability <- propensity_model(probability)
    if (is.null(covariates))
      stop("Specify the rule covariates with an outcome formula or covariates.")
    vars <- probability$covariates
    if (any(vars %in% c(outcome, treatment)))
      stop("Exclude the outcome and treatment from the propensity covariates.")
    if (!all(vapply(studies, function(d) all(vars %in% names(d)), logical(1))))
      stop("Missing a propensity covariate in one or more studies.")
  }
  spec <- .spec(studies, outcome, treatment, shared_treatment, covariates,
                if (estimate) 0.5 else probability)
  if (estimate) spec$probability <- probability
  levels <- lapply(spec$covariates, function(v) {
    x <- studies[[1L]][[v]]
    if (!is.factor(x)) return(NULL)
    lev <- levels(x)
    if (length(lev) < 2L || anyNA(lev) || any(!nzchar(lev)) ||
        !all(vapply(studies, function(d) is.factor(d[[v]]) &&
                    identical(levels(d[[v]]), lev), logical(1))))
      stop("Declare the same factor levels in the same order in each trial.")
    lev
  })
  names(levels) <- spec$covariates
  spec$levels <- levels[lengths(levels) > 0L]
  spec
}

.encode <- function(data, spec) {
  if (!length(spec$levels)) return(.design(data, spec$covariates))
  data <- .frame(data)
  blocks <- lapply(spec$covariates, function(v) {
    lev <- spec$levels[[v]]
    if (is.null(lev)) return(.design(data, v)[, -1L, drop = FALSE])
    x <- data[[v]]
    if (!(is.factor(x) || is.character(x)) || !is.null(dim(x)) ||
        anyNA(x) || !all(as.character(x) %in% lev))
      stop("Missing or unknown level for ", v, ".")
    b <- outer(as.character(x), lev[-1L], "==") * 1
    colnames(b) <- paste0(v, "=", lev[-1L])
    b
  })
  X <- cbind("(Intercept)" = 1, do.call(cbind, blocks))
  if (anyDuplicated(colnames(X))) stop("A factor contrast duplicates another covariate name.")
  X
}

.scaling <- function(X) {
  x <- X[, -1L, drop = FALSE]
  s <- apply(x, 2L, stats::sd)
  s[s == 0] <- 1
  list(center = colMeans(x), scale = s)
}

.transform_x <- function(X, mapping) {
  if (is.null(mapping)) return(X)
  x <- X[, -1L, drop = FALSE]
  if (!identical(colnames(x), names(mapping$center))) stop("Incompatible covariate coding.")
  X[, -1L] <- sweep(sweep(x, 2L, mapping$center, "-"), 2L, mapping$scale, "/")
  X
}

.original <- function(b, mapping) {
  if (is.null(mapping)) return(b)
  b[-1L] <- b[-1L] / mapping$scale
  b[1L] <- b[1L] - sum(b[-1L] * mapping$center)
  b
}

# A linear SepL summary contains only the scoring information.
itr_rule <- function(coefficients, shared_treatment = 1, center = NULL, scale = NULL) {
  b <- coefficients
  vars <- names(b)
  if (!.numeric_vector(b) || length(b) < 2L || is.null(vars) ||
      anyNA(vars) || any(!nzchar(trimws(vars))) || anyDuplicated(vars) ||
      !identical(vars[1L], "(Intercept)"))
    stop("Use finite named coefficients starting with (Intercept).")
  vars <- vars[-1L]
  if (is.null(center) != is.null(scale)) stop("Provide both center and scale.")
  mapping <- NULL
  if (!is.null(center)) {
    clean <- function(z) {
      if (!.numeric_vector(z) || !setequal(names(z), vars) || length(z) != length(vars))
        stop("Supply one named finite value for every slope.")
      stats::setNames(as.numeric(z[vars]), vars)
    }
    mapping <- list(center = clean(center), scale = clean(scale))
    if (any(mapping$scale <= 0)) stop("Scaling divisors must be positive.")
  }
  structure(list(beta = stats::setNames(as.numeric(b), names(b)),
                 shared = .label(as.character(shared_treatment), "shared_treatment"),
                 mapping = mapping, covariates = vars, levels = list()),
            class = "itr_rule")
}

export_itr <- function(object, study = 1L) {
  if (!inherits(object, "itr_fit") || !is.null(object$centers))
    stop("Export requires a linear fit. Gaussian rules retain training profiles.")
  if (!"SepL" %in% object$methods) stop("Only SepL rules can be exported.")
  j <- .study(object, study)
  map <- object$scaling[[j]]
  rule <- itr_rule(object$models[[j]]$SepL$beta, object$spec$shared,
                   map$center, map$scale)
  # Rebuild the schema from labels alone. User-supplied vectors may carry
  # arbitrary attributes, including the records used to construct them.
  rule$covariates <- as.character(object$spec$covariates)
  rule$levels <- lapply(object$spec$levels, as.character)
  rule
}

.checked_rule <- function(rule) {
  fields <- c("beta", "shared", "mapping", "covariates", "levels")
  if (!inherits(rule, "itr_rule") || !is.list(rule) || anyDuplicated(names(rule)) ||
      !all(fields %in% names(rule)))
    stop("Supply a complete linear rule from export_itr() or itr_rule().")
  map <- rule$mapping
  if (!is.null(map) && (!is.list(map) || length(map) != 2L ||
      !setequal(names(map), c("center", "scale")) ||
      is.null(map$center) || is.null(map$scale)))
    stop("The rule's scaling map must contain both center and scale.")
  vars <- rule$covariates
  lev <- rule$levels
  valid <- function(x) is.character(x) && is.null(dim(x)) && length(x) > 0L &&
    !anyNA(x) && all(nzchar(x)) && !anyDuplicated(x)
  if (!valid(vars) || !is.list(lev) || (length(lev) &&
      (!valid(names(lev)) || !all(names(lev) %in% vars) ||
       any(lengths(lev) < 2L) || !all(vapply(lev, valid, logical(1))))))
    stop("Check the rule's covariate names and factor levels.")
  r <- itr_rule(rule$beta, rule$shared, map$center, map$scale)
  r$covariates <- as.character(vars)
  r$levels <- lapply(lev, as.character)
  r
}

.rule_scores <- function(r, X) {
  if (!setequal(names(r$beta), colnames(X))) stop("External coefficients do not match.")
  score <- as.vector(.transform_x(X[, names(r$beta), drop = FALSE], r$mapping) %*% r$beta)
  if (any(!is.finite(score))) stop("Nonfinite donor score. Check covariate units and scaling.")
  score
}

.donor_score <- function(rule, spec, X) {
  r <- .checked_rule(rule)
  if (!identical(r$shared, spec$shared) || !setequal(r$covariates, spec$covariates) ||
      !setequal(names(r$levels), names(spec$levels)) ||
      (length(r$levels) && !identical(r$levels, lapply(spec$levels[names(r$levels)], as.character))))
    stop("Check the external rule, shared arm, covariates and factor coding.")
  .rule_scores(r, X)
}

predict.itr_rule <- function(object, newdata, type = c("score", "rule"), ...) {
  type <- match.arg(type)
  r <- .checked_rule(object)
  score <- .rule_scores(r, .encode(newdata, r))
  if (type == "score") score else ifelse(score > 0, 1, -1)
}
