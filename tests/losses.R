library(IntegrativeITR)
u <- c(-1000, -2, -1, -0.25, 0, 0.25, 1, 2, 1000)
stopifnot(all.equal(itr_loss(u, "hinge"), pmax(1 - u, 0)),
          all.equal(itr_loss(u, "l2"), (1 - u)^2),
          all.equal(itr_loss(u, "logit"), itr_loss(u, "logit.lasso")),
          all(is.finite(itr_loss(u, "logit"))),
          abs(itr_loss(0, "logit") - log(2)) < 1e-15,
          identical(itr_loss(u, "ramp", 1), c(1, 1, 1, .75, .5, .25, 0, 0, 0)))
# The DWD branches join at 1. The smoothed ramp in Zhou et al. (2017)
# has a fixed range of 0 to 2 and is symmetric around (0, 1).
ramp <- itr_loss(u, "smooth_ramp")
stopifnot(all.equal(itr_loss(u, "squared_hinge"), pmax(1 - u, 0)^2),
          all.equal(itr_loss(u, "exponential"), exp(-u)),
          all.equal(itr_loss(u, "dwd"), c(1002, 4, 3, 2.25, 2, 1.75, 1, .5, .001)),
          all.equal(ramp, c(2, 2, 2, 1.4375, 1, .5625, 0, 0, 0)),
          all(ramp + rev(ramp) == 2),
          identical(ramp, itr_loss(u, "smooth_ramp", ramp_width = 4)))
additional <- c("squared_hinge", "exponential", "dwd", "smooth_ramp")
d <- expand.grid(x = c(-1, 1), A = c(-1, 1), noise = c(-1, 1), rep = 1:5)
d$Y <- d$A * d$x
pair <- list(a = d, b = d)

# For the balanced design, weighted margins reduce to a single slope.
# The IntLF calculation requires the true donor score, not just its sign.
for (loss in c("hinge", "ramp", "l2", "logit", "logit.lasso", "l2.lasso")) {
  fit <- fit_itr(pair, covariates = c("x", "noise"), loss = loss,
                 lambda = if (loss == "hinge") 2 else 1, kappa = 1, kappa2 = 1)
  b <- vapply(fit$methods, function(m) coef(fit, m)["x", 1], numeric(1))
  if (loss %in% c("hinge", "ramp")) stopifnot(max(abs(b - c(.5, .75, .875))) < 1e-5)
  if (loss == "l2") stopifnot(max(abs(b - c(2/3, .75, .825))) < 1e-9)
  if (loss == "logit") stopifnot(abs(2 * b[1] - 2 * plogis(-b[1])) < 1e-5)
  if (endsWith(loss, "lasso"))
    stopifnot(max(abs(coef(fit)["noise", ])) < 1e-7)
}
# Check first-order stationarity conditional on the donor and adjusted
# outcomes. Smoothed ramp uses ridge and can have local minima.
train <- simulate_itr(c(95, 120), p = 7, seed = 813)
for (shape in c("logit", "l2", "huber", additional)) {
  alpha <- if (shape == "smooth_ramp") 0 else .7
  f <- fit_itr(train, loss = shape, alpha = alpha, lambda = .12, kappa = .2, kappa2 = .3)
  z <- train[[1]]
  X <- cbind(1, as.matrix(z[, 1:7]))
  X2 <- cbind(1, as.matrix(train[[2]][, 1:7]))
  other <- coef(f, "SepL")[, 2]
  y <- z$Y + .2 * .5 * sign(z$A * drop(X %*% other))
  r <- lm.fit(X, y)$residuals
  M <- rbind(X * (z$A * sign(r)), X2 * drop(X2 %*% other))
  w <- c(2 * abs(r) / nrow(X), rep(.3 / nrow(X2), nrow(X2)))
  b <- coef(f)[, 1]
  smooth <- function(q) sum(w * itr_loss(drop(M %*% q), shape)) +
    .12 * (1 - alpha) * sum(q[-1]^2)
  gradient <- apply(diag(length(b)), 2, function(v)
    (smooth(b + 1e-6 * v) - smooth(b - 1e-6 * v)) / 2e-6)
  penalty <- c(0, rep(.12 * alpha, length(b) - 1))
  err <- ifelse(abs(b) < 1e-7, pmax(0, abs(gradient) - penalty),
                abs(gradient + penalty * sign(b)))
  stopifnot(max(err) < 2e-4,
            abs(smooth(b) + sum(penalty * abs(b)) - f$models[[1]]$IntLF$objective) < 1e-8)
}

# Check each interface through automatic tuning and resampling.
test <- simulate_itr(100, p = 7, seed = 88)
set.seed(225)
before <- .Random.seed
for (loss in c("logit", "logit.lasso", "l2", "l2.lasso", "ramp", "hinge", additional)) {
  f <- fit_itr(train, loss = loss, lambda = c(.04, .08), kappa = c(0, .2))
  stopifnot(f$protocol == "enhanced", f$loss == loss,
            all(is.finite(summary(f)$cv_value)),
            all(is.finite(summary(f)$objective)), all(is.finite(evaluate_itr(f, test)$value)))
}
g <- fit_itr(train, loss = "logit.lasso", lambda = .12, kappa = .05)
h <- fit_itr(train, loss = "logit", alpha = 1, lambda = .12, kappa = .05)
stopifnot(identical(coef(g), coef(h)))
bt <- bootstrap_itr(g, train, profiles = test, B = 3)
stopifnot(identical(bt$loss, "logit.lasso"), length(bt$stability) == 2L,
          all(bt$stability[[1]]$shared_frequency %in% (0:3 / 3)),
          identical(.Random.seed, before))
fails <- function(x) inherits(try(force(x), silent = TRUE), "try-error")
for (loss in additional) {
  stopifnot(fails(fit_itr(train, loss = loss, lambda = c(0, .1))),
            fails(fit_itr(train, loss = loss, protocol = "biometrics")),
            fails(fit_single_itr(train[[1]], method = "Q", loss = loss)))
}
# Here both arms occur, but every residual-weighted label is positive.
# For these losses, increasing the unpenalized intercept always helps.
for (loss in c("logit", "exponential", "dwd")) {
  err <- tryCatch(fit_single_itr(transform(d, Y = A), method = "RWL", covariates = "x",
                                 loss = loss, lambda = .1), error = conditionMessage)
  stopifnot(is.character(err), grepl("intercept", err))
}
stopifnot(fails(fit_itr(train, loss = "unknown")),
          fails(fit_itr(train, loss = "ramp", ramp_width = 0)),
          fails(fit_itr(train, loss = "smooth_ramp", alpha = .1)),
          fails(fit_itr(train, loss = "hinge", lambda = 0)),
          fails(fit_itr(train, loss = "logit.lasso", alpha = .5)),
          fails(fit_itr(train, kernel = "rbf", alpha = 1)))
