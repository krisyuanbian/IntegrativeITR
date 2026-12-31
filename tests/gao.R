library(IntegrativeITR)
gao_intl <- getFromNamespace(".gao_intl", "IntegrativeITR")
source(system.file("examples", "gao.R", package = "IntegrativeITR", mustWork = TRUE))
stopifnot(nrow(comparison) == 2L, all(is.finite(as.matrix(comparison))),
          all(comparison$agree_1 >= 0 & comparison$agree_1 <= 1))
for (i in seq_len(nrow(comparison))) {
  model <- gao_intl(X, A, Y, p, rules(X), c(1, 0.5), comparison$mu[i], 0.05)
  arm <- ifelse(drop(test %*% model$coefficients) > 0, 1, -1)
  reported <- unlist(comparison[i, -1], use.names = FALSE)
  expected <- c(mean(test[, 2] + arm * effect(test)), colMeans(arm == sign(rules(test))))
  stopifnot(max(abs(reported - expected)) < 1e-12)
}

# Reconstruct (3) with distinct per-row assignment probabilities, two
# secondary scores and an OLS baseline fit through the formula interface.
q <- plogis(X[, 1])
arm <- ifelse(runif(nrow(X)) < q, 1, -1)
prob <- ifelse(arm == 1, q, 1 - q)
y <- 2 + X[, 2] + arm * effect(X) + rnorm(nrow(X))
S <- rules(X)
for (mu in c(0, 0.5)) {
  g <- gao_intl(X, arm, y, prob, S, c(1, 0.5), mu, 0.05)
  adjusted <- y + mu * prob * arm * (sign(S[, 1]) + 0.5 * sign(S[, 2]))
  stopifnot(max(abs(g$pseudo - adjusted)) < 1e-12)
  r <- residuals(lm(adjusted ~ X))
  risk <- function(b) {
    margin <- arm * sign(r) * drop(X %*% b)
    -mean(abs(r) * plogis(margin, log.p = TRUE) / prob) + 0.05 * sum(b^2)
  }
  b <- g$coefficients
  step <- 1e-5
  derivative <- apply(diag(length(b)), 2, function(v)
    (risk(b + step * v) - risk(b - step * v)) / (2 * step))
  stopifnot(abs(g$objective - risk(b)) < 1e-12, max(abs(derivative)) < 1e-5)
  if (mu == 0) {
    other <- gao_intl(X, arm, y, prob, -S[, 1], 1, 0, 0.05)
    stopifnot(identical(g$pseudo, y), identical(g$coefficients, other$coefficients))
  }
}

# A single fixed rule and balanced allocation yield the same adjusted
# reward and baseline as IntLS. IntLS uses its own Huberized hinge loss.
arm <- ifelse(runif(nrow(X)) < 0.5, 1, -1)
y <- 2 + X[, 2] + arm * effect(X) + rnorm(nrow(X))
g <- gao_intl(X, arm, y, rep(0.5, nrow(X)), S[, 1], 1, 0.5, 0.05)
donor <- itr_rule(c("(Intercept)" = 0, x1 = 1, x2 = -1))
trial <- data.frame(X, A = arm, Y = y)
lsfit <- fit_itr(trial, donor = donor, lambda = 0.05, kappa = 0.5)
b <- drop(coef(lsfit))
stopifnot(max(abs(g$pseudo - (y + 0.5 * 0.5 * sign(arm * (X[, 1] - X[, 2]))))) < 1e-12)
r <- residuals(lm(g$pseudo ~ X))
margin <- arm * sign(r) * drop(cbind(1, X) %*% b)
expected <- mean(2 * abs(r) * itr_loss(margin)) + 0.05 * sum(b[-1]^2)
stopifnot(abs(lsfit$models[[1]]$IntLS$objective - expected) < 1e-10)

# Match outcome weights by label. A misspelled name must not shift weights.
named <- function(s, w) gao_intl(X, arm, y, rep(0.5, nrow(X)), s, w, 0.7, 0.05)
ref <- named(S, c(1, .5))
swap <- named(S[, 2:1], c(first = 1, second = .5))
fails <- function(expr) inherits(try(force(expr), silent = TRUE), "try-error")
stopifnot(identical(ref$pseudo, swap$pseudo),
          fails(named(S, c(first = 1, other = .5))),
          fails(named(S, c(first = 1, first = .5))),
          fails(named(unname(S), c(first = 1, second = .5))))

# The public rule should score the named test covariates in training order.
d <- data.frame(X, A = arm, Y = y, p = 0.5)
public <- fit_gao_itr(d, colnames(X), S, c(first = 1, second = .5), .7)
reordered <- fit_gao_itr(d, colnames(X), S[, 2:1], c(first = 1, second = .5), .7)
testdata <- as.data.frame(test)
stopifnot(identical(coef(public), coef(reordered)),
          abs(public$objective - ref$objective) < 1e-10,
          coef(public)[1] == 0, inherits(public, "itr_rule"),
          max(abs(predict(public, testdata[2:1]) - drop(test %*% ref$coefficients))) < 1e-10,
          predict(public, data.frame(x1 = 0, x2 = 0), type = "rule") == -1,
          fails(evaluate_itr(public, d[nrow(d):1, ], conf_level = .95)),
          fails(fit_gao_itr(d, "A", S, c(1, 1), .7)),
          fails(fit_gao_itr(d, colnames(X), S, c(1, 1), -.1)))
new <- transform(testdata, A = sample(c(-1, 1), nrow(test), TRUE),
                 p = .5, Y = x1 + x2)
match_arm <- predict(public, new, type = "rule") == new$A
value <- evaluate_itr(public, new, conf_level = .95)
stopifnot(value$method == "Gao", abs(value$value - mean(new$Y[match_arm])) < 1e-10)

# In the linear simulation code, a constant column belongs to the decision
# design and the ridge penalty covers every coefficient. The OLS baseline
# has its own intercept whether or not the decision score includes one.
intercept_fit <- function(flag)
  fit_gao_itr(d, colnames(X), S, c(first = 1, second = .5), .7,
              lambda = .05, intercept = flag)
shifted <- intercept_fit(TRUE)
b <- coef(shifted)
Z <- cbind(1, X)
adjust <- d$Y + .7 * d$p * d$A * (sign(S[, 1]) + .5 * sign(S[, 2]))
resid <- lm.fit(Z, adjust)$residuals
label <- d$A * sign(resid)
score <- drop(Z %*% b)
weight <- abs(resid) / d$p
loss <- -mean(weight * plogis(label * score, log.p = TRUE)) + .05 * sum(b^2)
grad <- colMeans(Z * (-weight * label * plogis(-label * score))) + .1 * b
stopifnot(identical(coef(intercept_fit(FALSE)), coef(public)),
          identical(names(b), c("(Intercept)", colnames(X))),
          abs(b[1]) > 1e-6, isTRUE(shifted$settings$intercept),
          max(abs(predict(shifted, d) - score)) < 1e-12,
          max(abs(grad)) < 1e-5, abs(loss - shifted$objective) < 1e-12,
          fails(intercept_fit(1)), fails(intercept_fit(NA)),
          fails(intercept_fit(c(TRUE, FALSE))))
