library(IntegrativeITR)
for (f in c("qiu_fit", "qiu_predict", "qiu_donor", "qiu_high", "qiu_low"))
  assign(f, getFromNamespace(paste0(".", f), "IntegrativeITR"))
source(system.file("examples", "qiu.R", package = "IntegrativeITR", mustWork = TRUE))
demo <- qiu_demo()
stopifnot(identical(demo$lambda, c(0, .2)), all(is.finite(as.matrix(demo))))

# Generate donor trials with known treatment interactions. Keep the panels
# deliberately out of order. Check the signed conditional benefit directly.
set.seed(503)
trial <- function(n, q) {
  z <- runif(n, -1, 1)
  w <- runif(n, -1, 1)
  A <- ifelse(runif(n) < q, 1, -1)
  data.frame(w, p = ifelse(A == 1, q, 1 - q), A, z,
             Y = 1 + .2 * z + A * (.1 + z - .7 * w))
}
x <- c("z", "w")
train <- trial(200, .59)
rich <- qiu_donor(train, x)
coarse <- list(z = qiu_donor(trial(190, .43), "z"),
               w = qiu_donor(trial(160, .52), "w"))
high <- trial(83, .63)
low <- trial(61, .42)[c("Y", "z", "p", "A")]
donor <- qiu_predict(rich, high)
delta <- with(high, 2 * (.1 + z - .7 * w))
stopifnot(max(abs(donor$benefit - donor$arm * delta)) < 1e-10,
          identical(donor, qiu_predict(rich, high[rev(x)])))

# An independent rule can recommend the arm with the smaller fitted mean.
# Its estimated benefit must retain the negative sign.
opposite <- rich
opposite$rule <- qiu_donor(transform(train, Y = 2 + .4 * z - Y), x)$rule
other <- qiu_predict(opposite, high)
stopifnot(any(other$benefit < 0),
          max(abs(other$benefit - other$arm * delta)) < 1e-10)

# For a +/-1 candidate decision g, the direct regularized value minus
# the augmented value is a constant independent of g in both directions.
weights <- c(w = .8, z = .3)
h <- qiu_high(high, x, coarse, weights)
l <- qiu_low(low, high, "z", rich, lambda = .9)
reverse <- high[nrow(high):1L, ]
stopifnot(nrow(l$data) == nrow(high) + nrow(low),
          identical(l$data$z, c(low$z, high$z)),
          identical(l$data$p, c(low$p, high$p)),
          identical(l$data$A, c(low$A, high$A)),
          max(abs(tail(l$data$Y, nrow(high)) -
            .9 * nrow(low) / nrow(high) * donor$benefit * high$A * donor$arm)) < 1e-12,
          identical(l, qiu_low(low, transform(high, Y = 100 * Y), "z", rich, .9)),
          max(abs(rev(h$data$Y) - qiu_high(reverse, x, coarse, weights)$data$Y)) < 1e-12,
          identical(h, qiu_high(high, x, coarse, rev(weights))))
aux <- lapply(coarse, qiu_predict, profiles = high)
weighted <- function(g) {
  Reduce(`+`, lapply(names(aux), function(k)
    weights[k] * aux[[k]]$benefit * (aux[[k]]$arm == g)))
}
constant3 <- mean(weighted(-high$A) / high$p)
constant4 <- .9 * mean(donor$benefit * (donor$arm != high$A) / high$p)
reward <- function(d, g) d$Y * (d$A == g) / d$p
for (cut in c(-2, -.1, .15, 2)) {
  gh <- ifelse(high$z > cut, 1, -1)
  gl <- ifelse(low$z > cut, 1, -1)
  value3 <- mean(reward(high, gh) + weighted(gh) / high$p)
  value4 <- mean(reward(low, gl)) + .9 * mean(donor$benefit * (donor$arm == gh) / high$p)
  stopifnot(abs(value3 - mean(reward(h$data, gh)) - constant3) < 1e-12,
            abs(value4 - sum(reward(l$data, c(gl, gh))) / nrow(low) - constant4) < 1e-12)
}

# Rebuild the signed hinge objective including the original denominators.
for (problem in list(h, l)) {
  model <- qiu_fit(problem, penalty = .07)
  d <- problem$data
  score <- predict(model, d, type = "score")
  loss <- abs(d$Y) / d$p * pmax(1 - d$A * sign(d$Y) * score, 0)
  obj <- sum(loss) / problem$n_target + .07 * sum(model$beta[-1]^2)
  stopifnot(any(d$Y < 0), abs(obj - model$objective) < 1e-8)
}

# With no borrowing, adding zero-weight rows cannot change a fixed penalty.
h0 <- qiu_high(high, x, coarse, 0)
l0 <- qiu_low(low, high, "z", rich, 0)
separate <- qiu_fit(list(data = low, vars = "z", n_target = nrow(low)))
stopifnot(identical(h0$data$Y, high$Y),
          all(tail(l0$data$Y, nrow(high)) == 0),
          max(abs(qiu_fit(l0)$beta - separate$beta)) < 1e-7)
bad <- function(expr) inherits(try(expr, silent = TRUE), "try-error")
stopifnot(bad(qiu_donor(train, c("z", "A"))),
          bad(qiu_donor(train, c("z", "Y"))),
          bad(qiu_donor(train, c("z", "p"))),
          bad(qiu_high(high, x, coarse, c(.2, .3))),
          bad(qiu_high(high, "z", coarse, .2)),
          bad(qiu_low(low, high, "z", rich, -.1)),
          bad(qiu_low(low, transform(high, A = 0), "z", rich, .1)))

# Test both directions of the public interface. The supplementary records
# in (4) require only baseline covariates, treatment and its probability.
simple <- trial(140, .4)
eq3 <- fit_qiu_itr(high, x, simple, "z", .3)
eq4 <- fit_qiu_itr(low, "z", train, x, .9, auxiliary = high[c(x, "A", "p")])
expect3 <- qiu_fit(qiu_high(high, x, list(z = qiu_donor(simple, "z")), .3))
stopifnot(identical(coef(eq3), expect3$beta),
          identical(coef(eq4), qiu_fit(l)$beta),
          identical(coef(eq4), coef(fit_qiu_itr(low, "z", train, x, .9, high))),
          eq3$settings$equation == 3L, eq4$settings$equation == 4L,
          bad(fit_qiu_itr(low, "z", train, x, .2)),
          bad(fit_qiu_itr(low, "z", train, x, .2, train[nrow(train):1L, ])),
          bad(fit_qiu_itr(high, x, simple, "z", .2, low)),
          bad(fit_qiu_itr(low, "z", train, "w", .2)),
          bad(fit_qiu_itr(low, "z", train, x, -.1, high)),
          bad(evaluate_itr(eq4, low[nrow(low):1, ], conf_level = .95)),
          bad(evaluate_itr(eq4, train, conf_level = .95)))
fresh <- trial(240, .6)
for (fit in list(eq3, eq4)) {
  matches <- predict(fit, fresh, type = "rule") == fresh$A
  v <- weighted.mean(fresh$Y[matches], 1 / fresh$p[matches])
  observed <- evaluate_itr(fit, fresh, conf_level = .95)
  stopifnot(observed$method == "Qiu", abs(observed$value - v) < 1e-10)
}

# The target and donor need not have the same covariates. A donor file
# may contain extra columns even when the donor fit used only one of them.
check_reuse <- function(fit, data) {
  for (rows in list(data, data[nrow(data):1, ])) {
    reason <- tryCatch({
      evaluate_itr(fit, rows, conf_level = .95)
      ""
    }, error = conditionMessage)
    stopifnot(grepl("independent evaluation participants", reason))
  }
}
check_reuse(eq3, simple)
check_reuse(eq3, transform(simple, w = w + 1))
check_reuse(eq3, high)
check_reuse(eq4, train)
check_reuse(eq4, high) # The auxiliary outcome was omitted in fitting.
check_reuse(fit_qiu_itr(low, "z", train, x, .9, high), high)
stopifnot(is.finite(evaluate_itr(eq3, simple)$value),
          is.finite(evaluate_itr(eq3, trial(nrow(simple), .4), conf_level = .95)$value_se),
          is.finite(evaluate_itr(eq4, trial(nrow(high), .63), conf_level = .95)$value_se))

# Check for an arm-specific coding mistake once per input sample, even
# when several sharing weights and training splits are used.
warnings_for <- function(expr) {
  messages <- character()
  withCallingHandlers(force(expr), warning = function(w) {
    messages <<- c(messages, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  messages
}
miscode <- warnings_for(fit_qiu_itr(high, x, transform(simple, p = .8), "z",
                                    c(0, .3), weighting = "equal", folds = 3))
aux_error <- warnings_for(fit_qiu_itr(low, "z", train, x, c(0, .9),
                                      transform(high, p = .8), folds = 3))
stopifnot(length(miscode) == 1L, grepl("sum to one in donor", miscode),
          length(aux_error) == 1L, grepl("sum to one in auxiliary", aux_error),
          !length(warnings_for(fit_qiu_itr(low, "z", train, x, .9, high))),
          !length(warnings_for(fit_qiu_itr(low, "z", train, x, .9,
                                           transform(high, A = 1, p = .8)))),
          !length(warnings_for(fit_qiu_itr(high, x, transform(simple, p = .5 + .2 * z),
                                           "z", .3))))

# The ramp objective uses centered outcomes. In (4) the independent
# auxiliary terms use equal donor weights and the target denominator.
grid <- c(0, .25, 1)
fit_low <- function(rows, lambda, aux = high, folds = 3L) {
  fit_qiu_itr(rows, "z", train, x, lambda, auxiliary = aux, loss = "ramp",
              weighting = "equal", ramp_width = 0.5, penalty = 0.04,
              folds = folds)
}
f <- fit_low(low, .25)
donor_ramp <- qiu_donor(train, x, .04, "ramp", .5, "equal")
arms <- predict(donor_ramp$rule, high, type = "rule")
stopifnot(all(qiu_predict(donor_ramp, high)$benefit == 1))
res <- residuals(lm(Y ~ z, data = low))
target_loss <- itr_loss(low$A * sign(res) * predict(f, low), "ramp", ramp_width = .5)
aux_loss <- itr_loss(arms * predict(f, high), "ramp", ramp_width = .5)
expected <- mean(abs(res) * target_loss / low$p) + .25 * mean(aux_loss / high$p) +
  .04 * sum(coef(f)[-1]^2)
stopifnot(abs(expected - f$objective) < 1e-8,
          identical(coef(f), coef(fit_low(low, .25, transform(high, Y = -3 * Y)))),
          identical(coef(f), coef(fit_low(low, .25, high[c("z", "w", "A", "p")]))))

# Refit every candidate on each target training fold. A full-sample
# baseline or validation using augmented rewards would change this check.
ids <- rep_len(1:3, nrow(low))
cv <- fit_low(low, rev(grid), folds = ids)
values <- vapply(grid, function(lambda) {
  mean(vapply(1:3, function(k) {
    fit <- fit_low(low[ids != k, ], lambda)
    d <- low[ids == k, ]
    take <- predict(fit, d, type = "rule") == d$A
    weighted.mean(d$Y[take], 1 / d$p[take])
  }, numeric(1)))
}, numeric(1))
best <- grid[which.max(values)]
stopifnot(max(abs(cv$settings$cv_value - values)) < 1e-10,
          cv$settings$lambda == best, identical(coef(cv), coef(fit_low(low, best))))

# The donor rule needs both arms even under equal weighting. Auxiliary
# records only supply profiles for scoring and may contain a single arm.
for (arm in c(-1, 1)) {
  single_arm <- transform(simple, A = arm)
  stopifnot(bad(fit_qiu_itr(high, x, single_arm, "z", 1, weighting = "equal")),
            bad(fit_qiu_itr(high, x, single_arm, "z", 1, weighting = "benefit")),
            is.finite(fit_low(low, .25, transform(high, A = arm))$objective))
}

# The original fixed hinge fit and the ramp fit support the same tuning
# interface. A seed creates the same allocation without changing caller RNG.
state <- .Random.seed
for (loss in c("hinge", "ramp")) {
  fitted <- fit_qiu_itr(high, x, simple, "z", grid, loss = loss)
  again <- fit_qiu_itr(high, x, simple, "z", grid, loss = loss)
  stopifnot(identical(fitted, again), identical(.Random.seed, state),
            identical(coef(fitted), coef(fit_qiu_itr(high, x, simple, "z",
                       fitted$settings$lambda, loss = loss))),
            length(fitted$settings$cv_value) == length(grid))
}
stopifnot(bad(fit_qiu_itr(high, x, simple, "z", numeric())),
          bad(fit_qiu_itr(high, x, simple, "z", c(-1, 0))),
          bad(fit_qiu_itr(high, x, simple, "z", grid, folds = 1)),
          bad(fit_qiu_itr(high, x, simple, "z", 0, weighting = "weighted")),
          bad(fit_qiu_itr(high, x, simple, "z", 1, loss = "logit")),
          bad(fit_qiu_itr(high, x, simple, "z", 1, loss = "ramp", ramp_width = 0)))
