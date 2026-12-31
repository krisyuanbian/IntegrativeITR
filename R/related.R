.related_profiles <- function(data, vars) {
  if (!is.data.frame(data) || !nrow(data) || anyDuplicated(names(data)) ||
      !is.character(vars) || !length(vars) || anyNA(vars) || any(!nzchar(vars)) ||
      anyDuplicated(vars) ||
      any(vars %in% c("A", "Y", "p", "(Intercept)")) || !all(vars %in% names(data)))
    stop("Specify distinct measured baseline columns, excluding A, Y and p.")
  x <- .frame(data)[vars]
  if (!all(vapply(x, function(z) is.numeric(z) && is.null(dim(z)) &&
                  all(is.finite(z)), logical(1))))
    stop("Use finite numeric baseline covariates.")
  x
}

.related_trial <- function(data, vars) {
  x <- .related_profiles(data, vars)
  numeric_column <- function(v) is.numeric(v) && is.null(dim(v)) && all(is.finite(v))
  if (!all(c("A", "Y", "p") %in% names(data)) ||
      !all(vapply(data[c("A", "Y", "p")], numeric_column, logical(1))) ||
      !all(data$A %in% c(-1, 1)) || !all(data$p > 0 & data$p < 1))
    stop("Use A coded -1/+1, finite Y, and observed-arm probabilities 0 < p < 1.")
  data.frame(x, A = data$A, Y = data$Y, p = data$p, check.names = FALSE)
}

# Gao, Wang & Zeng (2024), Fusing Individualized Treatment Rules Using
# Secondary Outcomes, equation (3). https://pmc.ncbi.nlm.nih.gov/articles/PMC11450767/
# Linear FITR-IntL with fixed penalties.
#
# Each row of X is a primary trial profile. A is -1 or +1, larger Y is
# better, and p[i] is the probability of the arm actually assigned.
# Each column of secondary is a fixed secondary outcome score on those
# same profiles, with the same arm coding. Only its sign enters the fit.
# Name the prespecified nonnegative weights in omega by outcome.
# Unnamed weights are used in column order.
.gao_intl <- function(X, A, Y, p, secondary, omega, mu, lambda, intercept = FALSE) {
  n <- nrow(X)
  finite <- function(x) is.numeric(x) && all(is.finite(x))
  vector_of <- function(x, k) is.null(dim(x)) && length(x) == k && finite(x)
  if (is.null(dim(secondary))) secondary <- as.matrix(secondary)
  stopifnot(is.matrix(X), finite(X), ncol(X) > 0L, n > ncol(X) + 1L,
            vector_of(A, n), all(A %in% c(-1, 1)), length(unique(A)) == 2L,
            vector_of(Y, n), vector_of(p, n), all(p > 0 & p < 1),
            is.matrix(secondary), finite(secondary), nrow(secondary) == n,
            ncol(secondary) > 0L, vector_of(omega, ncol(secondary)), all(omega >= 0),
            vector_of(mu, 1L), mu >= 0, vector_of(lambda, 1L), lambda > 0)

  # Bind named weights to outcomes even if columns arrive in a different order.
  if (!is.null(names(omega))) {
    ids <- colnames(secondary)
    if (is.null(ids) || anyNA(ids) || any(!nzchar(trimws(ids))) ||
        anyDuplicated(ids) || anyDuplicated(names(omega)) ||
        !setequal(names(omega), ids))
      stop("Match named weights to distinct, nonempty secondary outcome names.")
    omega <- omega[ids]
  }
  # Sum the weighted agreement signs before removing the pseudo-outcome
  # baseline by ordinary least squares with an intercept.
  pseudo <- Y + mu * p * drop(sign(A * secondary) %*% omega)
  r <- stats::lm.fit(cbind(1, X), pseudo)$residuals
  label <- A * sign(r)
  weight <- abs(r) / p

  # The linear kernel uses f(x) = x^T beta. Gao's simulation code augments
  # this design with a constant, also subject to the ridge penalty.
  if (intercept) X <- cbind("(Intercept)" = 1, X)
  risk <- function(beta) {
    margin <- label * drop(X %*% beta)
    loss <- pmax(-margin, 0) + log1p(exp(-abs(margin)))
    mean(weight * loss) + lambda * sum(beta^2)
  }
  gradient <- function(beta) {
    margin <- label * drop(X %*% beta)
    g <- -weight * label * stats::plogis(-margin)
    drop(crossprod(X, g)) / n + 2 * lambda * beta
  }
  fit <- stats::optim(numeric(ncol(X)), risk, gradient, method = "BFGS",
                      control = list(reltol = 1e-12, maxit = 1000L))
  stopifnot(fit$convergence == 0L, all(is.finite(fit$par)), is.finite(fit$value))
  list(coefficients = fit$par, pseudo = pseudo, objective = fit$value)
}

# Qiu, Zeng and Wang (2024), Statistics in Precision Health, pp. 208-210.
# https://doi.org/10.1007/978-3-031-50690-1_8
#
# The studies compare the same two treatments. Code the same arm +1
# everywhere, the other -1. Y is reward (larger is better), p is the
# probability of the arm actually received. Supply numeric baseline
# columns in matching units. Each coarser panel must be available in the
# comprehensive study. Sharing assumes comparable conditional treatment
# effects across the trial populations. Train donor rules independently.
# Tune on target training data alone, then evaluate on independent,
# unaugmented trial data.

# The ABLO ramp fit removes a treatment-free baseline before computing
# assigned-arm weights. Fit that baseline within each training split,
# never on the validation outcomes or on auxiliary pseudo-observations.
.qiu_center <- function(d, vars, loss) {
  if (loss == "ramp") {
    fit <- stats::lm.fit(.design(d, vars), d$Y)
    if (fit$df.residual <= 0L)
      stop("The ramp baseline needs residual degrees of freedom.")
    d$Y <- fit$residuals
  }
  d
}

# Both losses use the original assignment and observed-arm probability.
.qiu_fit <- function(problem, penalty = 0.05, loss = "hinge", ramp_width = 1) {
  d <- problem$data
  if (!.numeric_vector(penalty) || length(penalty) != 1L || penalty <= 0)
    stop("Use one positive slope penalty.")
  X <- .design(d, problem$vars)
  mapping <- .precondition(list(train = X))
  # .fit_margin divides the weights by the total row count. Equation (4)
  # instead averages the augmented sample over the original target size.
  pr <- list(X = .transform_x(X, mapping), label = d$A * sign(d$Y),
             weight = abs(d$Y) * nrow(d) / problem$n_target / d$p)
  fit <- .fit_margin(pr, numeric(ncol(X)), penalty, NULL, 0, 1000L,
                     .loss_options(loss, ramp_width = ramp_width), mapping)
  rule <- itr_rule(stats::setNames(.original(fit$par, mapping), colnames(X)))
  rule$objective <- fit$value
  rule
}

# Page 208. Fit a rule plus a conditional mean model with A, X and A:X.
# For A = +/-1, twice the treatment and interaction terms give mu(+) - mu(-).
.qiu_donor <- function(data, vars, penalty = 0.05, loss = "hinge",
                       ramp_width = 1, weighting = "benefit") {
  d <- .related_trial(data, vars)
  if (length(unique(d$A)) != 2L)
    stop("The donor trial must include both treatment arms.")
  contrast <- NULL
  if (weighting == "benefit") {
    x <- cbind(1, as.matrix(d[vars]))
    model <- stats::lm.fit(cbind(x, x * d$A), d$Y)
    if (model$rank < 2 * ncol(x))
      stop("Each treatment arm needs a full-rank baseline design.")
    contrast <- 2 * model$coefficients[ncol(x) + seq_len(ncol(x))]
  }
  problem <- list(data = .qiu_center(d, vars, loss), vars = vars, n_target = nrow(d))
  rule <- .qiu_fit(problem, penalty, loss, ramp_width)
  list(rule = rule, vars = vars, contrast = contrast)
}

.qiu_predict <- function(donor, profiles) {
  x <- .related_profiles(profiles, donor$vars)
  arm <- stats::predict(donor$rule, x, type = "rule")
  # Signed benefit of following the fitted rule versus reversing it.
  # A margin of exactly zero is assigned to -1 throughout this example.
  benefit <- if (is.null(donor$contrast)) rep(1, nrow(x)) else
    arm * drop(cbind(1, as.matrix(x)) %*% donor$contrast)
  data.frame(arm = arm, benefit = benefit)
}

# Equation (3). Evaluate each coarse rule and benefit on the same rows
# of the comprehensive study. lambda is common or keyed by donor name.
.qiu_high <- function(high, x, donors, lambda) {
  d <- .related_trial(high, x)
  keys <- names(donors)
  if (!is.list(donors) || !length(donors) || is.null(keys) ||
      anyNA(keys) || any(!nzchar(keys)) || anyDuplicated(keys))
    stop("Use a named list of donors with distinct names.")
  if (!is.numeric(lambda) || !is.null(dim(lambda)) || !all(is.finite(lambda) & lambda >= 0))
    stop("Use nonnegative sharing weights.")
  if (length(lambda) == 1L && is.null(names(lambda))) {
    lambda <- rep(lambda, length(donors))
  } else {
    if (length(lambda) != length(donors) || !setequal(names(lambda), keys))
      stop("Supply a common lambda or one named weight per donor.")
    lambda <- lambda[keys]
  }
  for (j in seq_along(donors)) {
    aux <- .qiu_predict(donors[[j]], d[x])
    d$Y <- d$Y + lambda[j] * aux$benefit * d$A * aux$arm
  }
  list(data = d, vars = x, n_target = nrow(d))
}

# Equation (4). Project the comprehensive rows onto the coarse columns.
# Only the fitted high-resolution rule, its benefit, A and p contribute
# to the added rows. Their observed outcomes are never used as rewards.
.qiu_low <- function(low, high, z, donor, lambda) {
  d <- .related_trial(low, z)
  high <- .frame(high)
  high$Y <- numeric(nrow(high))  # only covariates, treatment and probability enter (4)
  h <- .related_trial(high, donor$vars)
  if (!all(z %in% donor$vars)) stop("The coarse panel must be a subset.")
  if (!is.numeric(lambda) || length(lambda) != 1L ||
      !is.finite(lambda) || lambda < 0) stop("Use one nonnegative sharing weight.")
  aux <- .qiu_predict(donor, h)
  h$Y <- lambda * nrow(d) / nrow(h) * aux$benefit * h$A * aux$arm
  list(data = rbind(d, h[names(d)]), vars = z, n_target = nrow(d))
}

# Store a scoring rule and the original evaluation schema. Training rows,
# secondary scores and pseudo-outcomes are not part of the returned rule.
.related_rule <- function(data, vars, rule, method, settings, extra = list()) {
  spec <- .inputs(list(data), "Y", "A", 1, vars, "p", NULL)
  target <- .trial(data, spec)
  samples <- c(list(target), extra)
  rule$spec <- spec
  rule$methods <- method
  rule$studies <- "study1"
  rule$alternatives <- "-1"
  rule$settings <- settings
  rule$n <- vapply(samples, function(s) nrow(s$X), integer(1))
  rule$cohort_id <- vapply(samples, .cohort_id, character(1))
  if (length(extra)) {
    rule$cohort_columns <- lapply(samples, function(s) colnames(s$X))
    rule$cohort_outcome <- vapply(samples, function(s) !is.null(s$y), logical(1))
  }
  class(rule) <- c("itr_related", "itr_rule")
  rule
}

coef.itr_related <- function(object, ...) object$beta

print.itr_related <- function(x, ...) {
  cat(x$methods, "linear rule for", x$n[1L], "target participants\n")
  print(x$beta)
  invisible(x)
}

fit_gao_itr <- function(data, covariates, secondary, omega, mu, lambda = 0.05,
                        intercept = FALSE) {
  if (!is.logical(intercept) || length(intercept) != 1L || is.na(intercept))
    stop("Set intercept to TRUE or FALSE.")
  d <- .related_trial(data, covariates)
  if (nrow(d) <= length(covariates) + 1L)
    stop("The baseline regression needs more observations than covariates plus one.")
  if (is.data.frame(secondary)) secondary <- as.matrix(secondary)
  if (!.numeric_vector(mu) || length(mu) != 1L || mu < 0)
    stop("Use one nonnegative mu for sharing.")
  if (!.numeric_vector(lambda) || length(lambda) != 1L || lambda <= 0)
    stop("Use one positive lambda for the primary rule.")
  if (!is.numeric(secondary) || !(is.null(dim(secondary)) || is.matrix(secondary)) ||
      NROW(secondary) != nrow(d) || NCOL(secondary) == 0L || any(!is.finite(secondary)))
    stop("Supply finite secondary scores with one row per target participant.")
  if (!.numeric_vector(omega) || length(omega) != NCOL(secondary) || any(omega < 0))
    stop("Supply one nonnegative weight per secondary rule.")
  z <- .gao_intl(as.matrix(d[covariates]), d$A, d$Y, d$p,
                 secondary, omega, mu, lambda, intercept)
  b <- if (intercept) z$coefficients else c(0, z$coefficients)
  rule <- itr_rule(stats::setNames(b, c("(Intercept)", covariates)))
  rule$objective <- z$objective
  .related_rule(d, covariates, rule, "Gao",
                list(mu = mu, lambda = lambda, omega = omega, intercept = intercept))
}

fit_qiu_itr <- function(data, covariates, donor, donor_covariates, lambda,
                        auxiliary = NULL, penalty = 0.05,
                        loss = c("hinge", "ramp"), ramp_width = 1,
                        weighting = c("benefit", "equal"), folds = 5L, seed = 1235L) {
  d <- .related_trial(data, covariates)
  other <- .related_trial(donor, donor_covariates)
  .check_arm_probabilities(other$A == 1, other$p, "donor")
  loss <- match.arg(loss)
  weighting <- match.arg(weighting)
  grid <- .grid(lambda, "lambda")
  direct <- all(donor_covariates %in% covariates)
  if (!direct && !all(covariates %in% donor_covariates))
    stop("One set of covariates must contain the other.")
  if (direct && !is.null(auxiliary))
    stop("Omit auxiliary when the target measures all donor covariates.")
  if (!direct && is.null(auxiliary))
    stop("Supply separate auxiliary records with the full donor panel.")
  # Check complete cohorts on shared variables. With discrete covariates
  # distinct cohorts can match. Partial overlap cannot be ruled out.
  common <- intersect(covariates, donor_covariates)
  sample_rows <- function(df, vars) {
    list(X = .design(df, vars), a = df$A, y = df[["Y"]], p = df$p)
  }
  same <- function(a, b, vars) {
    if (nrow(a) != nrow(b)) return(FALSE)
    id <- function(x) {
      z <- sample_rows(x, vars)
      z$y <- NULL
      .cohort_id(z)
    }
    identical(id(a), id(b))
  }
  if (same(d, other, common))
    stop("Donor and target match on the shared covariates, treatment and probability. Check for duplicate participants.")
  fitted <- .qiu_donor(other, donor_covariates, penalty, loss, ramp_width, weighting)
  extra <- list(sample_rows(other, common))
  if (!direct) {
    auxiliary <- .frame(auxiliary)
    .related_trial(transform(auxiliary, Y = 0), donor_covariates)
    .check_arm_probabilities(auxiliary$A == 1, auxiliary$p, "auxiliary")
    if (same(other, auxiliary, donor_covariates) || same(d, auxiliary, common))
      stop("The auxiliary sample matches a training sample on covariates, treatment and probability. Check for duplicate participants.")
    aux <- sample_rows(auxiliary, common)
    if (!.numeric_vector(aux$y)) aux$y <- NULL
    extra[[2L]] <- aux
  }
  # Both donor cohorts are independent of the target, so each fold
  # can use the same external fit. Recompute (4)'s size ratio in each fold.
  train <- function(rows, weight) {
    if (weight == 0) {
      problem <- list(data = rows, vars = covariates, n_target = nrow(rows))
    } else if (direct) {
      problem <- .qiu_high(rows, covariates, list(donor = fitted), weight)
    } else {
      problem <- .qiu_low(rows, auxiliary, covariates, fitted, weight)
    }
    .qiu_fit(problem, penalty, loss, ramp_width)
  }
  best <- grid[1L]
  cv <- NULL
  if (length(grid) > 1L) {
    target <- sample_rows(d, covariates)
    ids <- .with_seed(seed, .make_folds(target, folds))
    scores <- vapply(seq_len(max(ids)), function(k) {
      training <- .qiu_center(d[ids != k, , drop = FALSE], covariates, loss)
      valid <- d[ids == k, , drop = FALSE]
      vapply(grid, function(weight) {
        rule <- train(training, weight)
        arm <- stats::predict(rule, valid, type = "rule")
        .value(list(y = valid$Y, p = valid$p), arm == valid$A)
      }, numeric(1))
    }, numeric(length(grid)))
    cv <- stats::setNames(rowMeans(scores), grid)
    if (all(is.na(cv)))
      stop("No candidate matched the assigned treatment in every fold. Use fewer folds.")
    best <- grid[which.max(cv)]
  }
  rule <- train(.qiu_center(d, covariates, loss), best)
  .related_rule(d, covariates, rule, "Qiu",
                list(lambda = best, penalty = penalty, loss = loss,
                     ramp_width = ramp_width, weighting = weighting, cv_value = cv,
                     equation = if (direct) 3L else 4L), extra)
}
