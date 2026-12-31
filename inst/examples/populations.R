# Compare baseline distributions when individual profiles are available.
# Zhao, Josse and Yang (2025) motivate asking how populations differ.
# https://jmlr.org/papers/v26/23-0335.html
# The descriptive calculations below are separate from their method.
#
# Choose common baseline covariates explicitly. Harmonize units and level
# labels first. Encode categorical variables as factors at both sites.
# Inspect only nonidentifying categories suitable for aggregate reporting.
# Sample size affects observed ranges and absent levels. These checks cannot
# establish joint overlap or transportability. No rows are excluded.

compare_baselines <- function(first, second, vars) {
  if (!is.character(vars) || !length(vars) || anyNA(vars) ||
      any(!nzchar(vars)) || anyDuplicated(vars))
    stop("List distinct baseline names explicitly.")
  for (d in list(first, second)) {
    if (!is.data.frame(d) || nrow(d) < 2L || anyDuplicated(names(d)) ||
        !all(vars %in% names(d)))
      stop("Supply at least two rows and all selected columns in each trial.")
  }
  outside <- function(x, y) mean(x < min(y) | x > max(y))
  # For factors, a level indicator's mean equals its proportion.
  # Use equally weighted sample variances regardless of trial size.
  # SMD is undefined at zero pooled SD. For numeric variables,
  # frac_1_outside_2 is the fraction in trial 1 strictly outside the
  # observed range of trial 2. For factors, check absent levels instead.
  row <- function(v, x, y, level = NA_character_) {
    numeric_row <- is.na(level)
    sd_pool <- sqrt(stats::var(x) / 2 + stats::var(y) / 2)
    if (!is.finite(sd_pool)) stop("Rescale ", v, " to compute a finite variance.")
    data.frame(variable = v, level = level, mean_1 = mean(x), mean_2 = mean(y),
      pooled_sd = sd_pool,
      smd = if (sd_pool == 0) NA_real_ else (mean(x) - mean(y)) / sd_pool,
      frac_1_outside_2 = if (numeric_row) outside(x, y) else NA_real_,
      frac_2_outside_1 = if (numeric_row) outside(y, x) else NA_real_,
      absent_1 = if (numeric_row) NA else !any(x == 1),
      absent_2 = if (numeric_row) NA else !any(y == 1))
  }
  do.call(rbind, lapply(vars, function(v) {
    x <- first[[v]]
    y <- second[[v]]
    if (!is.null(dim(x)) || !is.null(dim(y)) || anyNA(x) || anyNA(y))
      stop("Use complete baseline vectors for ", v, ".")
    if (is.factor(x) && is.factor(y)) {
      labels <- union(levels(x), levels(y))
      if (anyNA(labels) || any(!nzchar(labels))) stop("Label all levels for ", v, ".")
      return(do.call(rbind, lapply(labels, function(z)
        row(v, as.numeric(x == z), as.numeric(y == z), z))))
    }
    if (!is.numeric(x) || !is.numeric(y) || !all(is.finite(x)) || !all(is.finite(y)))
      stop("Use finite numeric values or factors in both trials for ", v, ".")
    row(v, x, y)
  }))
}

population_demo <- function() {
  set.seed(504)
  north <- data.frame(age = rnorm(100, 54, 9), baseline = rnorm(100),
                      group = factor(sample(c("a", "b", "c"), 100, replace = TRUE)))
  south <- data.frame(age = rnorm(180, 61, 8), baseline = rnorm(180, 0.2),
                      group = factor(sample(c("a", "b"), 180, replace = TRUE)))
  # Select only these baseline columns from each data frame. Any participant
  # identifiers, assigned treatments and outcomes stay out of the comparison.
  vars <- c("age", "baseline", "group")
  compare_baselines(north[vars], south[vars], vars)
}

if (sys.nframe() == 0L) print(population_demo())
