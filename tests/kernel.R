library(IntegrativeITR)
train <- simulate_itr(c(54, 72), p = 4, seed = 713, scenario = "nonlinear")
test <- simulate_itr(120, p = 4, seed = 812, scenario = "nonlinear")
fit <- fit_itr(train, protocol = "enhanced", kernel = "rbf", lambda = c(.03, .1), kappa = c(0, .2))
stopifnot(all(lengths(coef(fit)) == c(55L, 73L)))

# Independently reconstruct cross-study scores using Euclidean distances.
kernel <- function(x, y, s) {
  a <- as.matrix(x[, 1:4])
  b <- as.matrix(y[, 1:4])
  distance <- as.matrix(dist(rbind(a, b)))
  exp(-(distance[seq_len(nrow(a)), nrow(a) + seq_len(nrow(b))] / s)^2)
}
for (j in 1:2) {
  width <- median(dist(train[[j]][, 1:4]))
  stopifnot(abs(fit$bandwidth[j] - width) < 1e-12)
  X <- cbind(1, kernel(test[[3-j]], train[[j]], width))
  for (m in fit$methods) {
    score <- drop(X %*% coef(fit, method = m)[[j]])
    pred <- predict(fit, test[[3-j]], j, type = "score", method = m)
    stopifnot(max(abs(score - pred)) < 1e-9)
  }
}

# Recalculate the fold values using a fit on each training subset.
for (i in 1:3) {
  idx <- fit$folds[[1]] == i
  sub <- list(train[[1]][!idx, ], train[[2]])
  for (lam in fit$models[[1]]$SepL$grid) {
    ref <- fit_itr(sub, protocol = "enhanced", method = "SepL", kernel = "rbf", lambda = lam)
    check <- evaluate_itr(ref, list(train[[1]][idx, ], test[[2]]))
    stopifnot(abs(check$value[1] -
      fit$models[[1]]$SepL$fold_values[i, as.character(lam)]) < 1e-9)
  }
}

for (loss in c("squared_hinge", "exponential", "dwd", "smooth_ramp",
               "hinge", "ramp", "l2", "logit")) {
  z <- fit_itr(train, kernel = "rbf", loss = loss, bandwidth = c(2, 1.5),
               lambda = .04, kappa = .15, kappa2 = .25)
  X <- cbind(1, kernel(test[[1]], train[[1]], 2))
  score <- drop(X %*% coef(z)[[1]])
  stopifnot(max(abs(score - predict(z, test[[1]], 1, type = "score"))) < 1e-9,
            all(is.finite(evaluate_itr(z, test)$benefit)))
}
bt <- bootstrap_itr(z, train, B = 3, profiles = test)
stopifnot(is.null(bt$coefficients), bt$successful == 3, bt$kernel == "rbf",
          all(is.finite(bt$stability[[1]]$score_sd)))
lin <- fit_itr(rev(train), lambda = .1, kappa = .2)
tab <- compare_itr(list(linear = lin, nonlinear = fit), test)
stopifnot(nrow(tab) == 4L, all(tab$changed_vs_first[1:2] == 0),
          all(tab$value_change[1:2] == 0), all(tab$study == rep(lin$studies, 2)))
grDevices::pdf(NULL)
plot(fit, test[[1]], study = 1)
grDevices::dev.off()
