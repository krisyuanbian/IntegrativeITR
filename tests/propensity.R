library(IntegrativeITR)
fails <- function(expr) inherits(try(force(expr), silent = TRUE), "try-error")
near <- function(x, y, tol = 1e-9) {
  length(x) == length(y) && length(x) > 0L && all(abs(x - y) < tol)
}

# The two studies have different assignment mechanisms. Z affects assignment
# and outcome but is excluded from the treatment rule.
set.seed(905)
draw <- function(n, other, direction) {
  X1 <- runif(n, -1, 1)
  X2 <- runif(n, -1, 1)
  Z <- runif(n, -1, 1)
  q <- plogis(direction * (.4 + .8 * X1 - .25 * X2 + .9 * Z))
  arm <- ifelse(runif(n) < q, "B", other)
  Y <- 3 + Z + X2 + ifelse(arm == "B", 1, -1) * (X1 - .25 * X2) + rnorm(n)
  data.frame(X1, X2, Z, arm, Y)
}
pair <- function() list(ab = draw(240, "A", 1), bc = draw(270, "C", -1))
train <- pair()
test <- pair()
assignment <- function(d) glm(I(arm == "B") ~ X1 + X2 + Z, data = d, family = binomial())
observed <- function(m, d) {
  q <- predict(m, d, type = "response")
  ifelse(d$arm == "B", q, 1 - q)
}
fit_pair <- function(d, probability) {
  fit_itr(d, Y ~ X1 + X2, treatment = "arm", shared_treatment = "B",
          probability = probability, protocol = "enhanced", loss = "l2",
          lambda = .05, kappa = .1, kappa2 = .2)
}
fit <- fit_pair(train, ~ X1 + X2 + Z)
tab <- evaluate_itr(fit, test)
stopifnot(nrow(propensity_scores(fit)) == 4L, !"Z" %in% rownames(coef(fit)))
fixed <- train
for (j in names(train)) {
  m <- assignment(train[[j]])
  fixed[[j]]$p <- observed(m, train[[j]])
  d <- test[[j]]
  p <- observed(m, d)
  s <- propensity_scores(fit, d, study = j)
  stopifnot(near(s$shared_probability, predict(m, d, type = "response")),
            near(s$observed_probability, p), near(s$weight, 1 / p))
  for (method in fit$methods) {
    matched <- predict(fit, d[c("X1", "X2")], j, method = method) == d$arm
    value <- weighted.mean(d$Y[matched], 1 / p[matched])
    stopifnot(near(tab$value[tab$study == j & tab$method == method], value))
  }
}
reference <- fit_pair(fixed, "p")
for (method in fit$methods)
  stopifnot(near(coef(fit, method), coef(reference, method)))
stopifnot(fails(gain_itr(fit, train)),
          fails(evaluate_itr(fit, lapply(train, function(d) d[nrow(d):1, ]),
                             conf_level = .95)))

# Reconstruct each SepL tuning fold using logistic regression on that
# fold's training rows to weight both the fit and the held-out value.
d <- train$ab
one <- function(probability, data = d, ...) {
  fit_single_itr(data, Y ~ X1 + X2, treatment = "arm", positive_treatment = "B",
                 probability = probability, ...)
}
ids <- rep(1:3, length.out = nrow(d))
grid <- c(.03, .1)
tuned <- one(~ X1 + X2 + Z, folds = ids, lambda = grid)
stopifnot(tuned$protocol == "enhanced")
for (k in 1:3) {
  tr <- d[ids != k, ]
  te <- d[ids == k, ]
  m <- assignment(tr)
  tr$p <- observed(m, tr)
  te$p <- observed(m, te)
  for (i in seq_along(grid)) {
    ref <- one("p", tr, lambda = grid[i], protocol = "enhanced")
    stopifnot(near(tuned$models[[1]]$SepL$fold_values[k, i], evaluate_itr(ref, te)$value))
  }
}
stopifnot(fails(one(arm ~ X1)), fails(one(~ Y + X1)), fails(one(~ arm + X1)),
          fails(one(~ .)), fails(one(~ X1 + missing_column)),
          fails(one(~ Z, transform(d, Z = replace(Z, 1, NA_real_)))))

# Verify the pooled outer-fold value with independently refitted weights.
cv <- cv_itr(train, candidates = list(sep = list(method = "SepL"),
                                      simple = list(method = "IntLS")),
             formula = Y ~ X1 + X2, treatment = "arm", shared_treatment = "B",
             probability = ~ X1 + X2 + Z, lambda = .05, kappa = .1,
             outer = 3, inner = 2, folds = 2, seed = 44, start = "zero")
for (j in names(train)) {
  rows <- cv$predictions[cv$predictions$study == j, ]
  d0 <- train[[j]][rows$row, ]
  p <- numeric(nrow(d0))
  for (k in 1:3) {
    hold <- rows$fold == k
    p[hold] <- observed(assignment(d0[!hold, ]), d0[hold, ])
  }
  matched <- (rows$score > 0) == (d0$arm == "B")
  stopifnot(near(rows$observed_probability, p),
            near(cv$performance$value[cv$performance$study == j],
                 weighted.mean(d0$Y[matched], 1 / p[matched])))
}

# Recreate the first resample and its out-of-bag evaluation from scratch.
bt <- bootstrap_itr(fit, train, B = 3, seed = 163)
set.seed(163, "Mersenne-Twister", "Inversion", "Rejection")
idx <- lapply(train, function(x) sample.int(nrow(x), nrow(x), replace = TRUE))
tr <- Map(function(x, i) x[i, ], train, idx)
te <- Map(function(x, i) x[-unique(i), ], train, idx)
for (j in names(train)) {
  m <- assignment(tr[[j]])
  tr[[j]]$p <- observed(m, tr[[j]])
  te[[j]]$p <- observed(m, te[[j]])
}
ref <- fit_pair(tr, "p")
stopifnot(bt$successful == 3, near(bt$coefficients[, , 1], coef(ref)),
          near(bt$oob$value[bt$oob$replicate == 1], evaluate_itr(ref, te)$value))

if (requireNamespace("glmnet", quietly = TRUE)) {
  for (method in c("lasso", "ridge")) {
    ps <- propensity_model(~ X1 + X2 + Z, method = method, folds = 3, seed = 90)
    x <- one(ps, lambda = .05)
    y <- one(ps, lambda = .05)
    s <- propensity_scores(x, test$ab, study = 1)
    stopifnot(identical(s, propensity_scores(y, test$ab, study = 1)),
              all(s$shared_probability > 0 & s$shared_probability < 1),
              near(s$observed_probability, ifelse(test$ab$arm == "B",
                    s$shared_probability, 1 - s$shared_probability)))
  }
}

# Check the optimizer inputs directly without a sensitivity analysis.
init <- getFromNamespace(".sharing_start", "IntegrativeITR")
b <- c(1, 2, 3)
previous <- c(3, 2, 1)
stopifnot(identical(init("previous", b), b),
          identical(init("previous", b, previous), previous),
          identical(init("SepL", b, previous), b),
          identical(init("zero", b, previous), numeric(3)),
          identical(fit$start, "previous"),
          fails(one(~ X1, protocol = "biometrics")),
          fails(one(~ X1, start = "unknown")),
          fails(suppressWarnings(one(~ X1, data = transform(d, X1 = as.numeric(arm == "B"))))))
for (label in c("zero", "SepL")) {
  requested <- fit_itr(train, Y ~ X1 + X2, treatment = "arm", shared_treatment = "B",
                       lambda = .1, kappa = .1, kappa2 = .2, start = label)
  stopifnot(identical(requested$start, label))
}

# Hold the preceding penalties fixed to isolate each sharing stage. A shift
# of every validation outcome must shift the fold value by exactly as much.
# Full-trial starts can change the local optimum for smoothed ramp loss.
pair_data <- simulate_itr(60, p = 3, seed = 7)
fold <- rep(1:3, 20)
held <- fold == 1
shifted <- pair_data
shifted$study1$Y[held] <- shifted$study1$Y[held] + 10
training <- pair_data
training$study1 <- training$study1[!held, ]
valid <- pair_data$study1[held, ]
weights <- c(0, .1, .5)
for (stage in c("IntLS", "IntLF")) {
  fit_stage <- function(data, grid, start) {
    fit_itr(data, method = stage, loss = "smooth_ramp", lambda = .01,
            kappa = if (stage == "IntLS") grid else .1, kappa2 = grid,
            folds = if (length(grid) > 1L) list(fold, fold) else 3L, start = start)
  }
  # Reproduce each candidate using just the training rows and the donor.
  reference <- vapply(weights, function(h) {
    fitted <- fit_stage(training, h, "zero")
    arm <- predict(fitted, valid, study = "study1", type = "rule")
    mean(valid$Y[arm == valid$A])
  }, numeric(1))
  for (label in c("previous", "SepL", "zero")) {
    f <- fit_stage(pair_data, weights, label)$models$study1[[stage]]
    g <- fit_stage(shifted, weights, label)$models$study1[[stage]]
    final <- fit_stage(pair_data, f$penalty, label)$models$study1[[stage]]
    stopifnot(near(f$fold_values[1, ], reference),
              near(g$fold_values[1, ], reference + 10),
              near(f$beta, final$beta))
  }
}

# Holding rule data fixed, changing an assignment-only covariate cannot
# make training participants independent. It does invalidate a bootstrap.
altered <- train
altered$ab$Z <- -altered$ab$Z
stopifnot(fails(gain_itr(fit, altered)),
          fails(bootstrap_itr(fit, altered, B = 2)),
          fails(compare_itr(list(a = fit, b = fit_pair(test, ~ X1 + X2 + Z)), test)))
