library(IntegrativeITR)
set.seed(123)
trial <- function(n, q, theta) {
  X <- runif(n, -1, 1)
  Z <- runif(n, -1, 1)
  A <- ifelse(runif(n) < q, 1, -1)
  p <- ifelse(A == 1, q, 1-q)
  Y <- -2 + X + A * (cos(theta)*X + sin(theta)*Z) + rnorm(n)
  data.frame(X, Z, A, p, Y)
}
draw <- function(n) list(north = trial(n, .7, .9), south = trial(2*n, .4, -.3))
train <- draw(100)
test <- draw(500)
fit <- fit_itr(train, probability = "p", loss = "l2",
               lambda = .02, kappa = .35, kappa2 = 3)
sep <- gain_itr(fit, test)
all_pairs <- gain_itr(fit, rev(test), reference = "all")
steps <- gain_itr(fit, test, reference = "previous")
close_to <- function(x, y) max(abs(x-y)) < 1e-10
stopifnot(identical(sep, gain_itr(fit, test, reference = "separate")),
          identical(sep$gain, all_pairs$gain[c(1,2,4,5)]),
          identical(sep$separate_matches, all_pairs$reference_matches[c(1,2,4,5)]),
          identical(steps$gain, all_pairs$gain[c(1,3,4,6)]),
          identical(steps$reference, rep(c("SepL", "IntLS"), 2)),
          identical(all_pairs$method, rep(c("IntLS","IntLF","IntLF"), 2)),
          identical(all_pairs$reference, rep(c("SepL","SepL","IntLS"), 2)),
          identical(all_pairs$study, rep(names(test), each = 3)),
          all(steps$comparisons == 4L), all(all_pairs$comparisons == 6L),
          close_to(steps$gain_upper, steps$gain + qnorm(1-.025/4)*steps$gain_se),
          close_to(all_pairs$gain_lower,
                   all_pairs$gain - qnorm(1-.025/6)*all_pairs$gain_se))

# Check each contrast using the covariance of all four sample moments
# and the gradient of the difference of their ratios.
for (i in seq_len(nrow(all_pairs))) {
  r <- all_pairs[i, ]
  d <- test[[r$study]]
  rule <- function(m) predict(fit, d, r$study, type = "rule", method = m)
  a <- rule(r$method)
  b <- rule(r$reference)
  w <- (a == d$A)/d$p
  v <- (b == d$A)/d$p
  moments <- cbind(w*d$Y, w, v*d$Y, v)
  x <- colMeans(moments)
  grad <- c(1/x[2], -x[1]/x[2]^2, -1/x[4], x[3]/x[4]^2)
  se <- sqrt(drop(t(grad) %*% cov(moments) %*% grad)/nrow(d))
  stopifnot(close_to(r$gain, x[1]/x[2] - x[3]/x[4]), close_to(r$gain_se, se),
            close_to(r$reference_effective_n, 1/sum((v/sum(v))^2)),
            r$changed_matches == sum(a != b & a == d$A),
            r$changed_reference_matches == sum(a != b & b == d$A),
            r$to_shared == mean(a > b), r$from_shared == mean(a < b))
}

# Retain only one IntLS match among rows where IntLF and IntLS disagree.
# The two ratios still exist, but the paired interval lacks support.
full <- predict(fit, test$north, "north", type = "rule", method = "IntLF")
summary_rule <- predict(fit, test$north, "north", type = "rule", method = "IntLS")
remove <- which(full != summary_rule & summary_rule == test$north$A)[-1L]
sparse <- test
sparse$north <- test$north[-remove, ]
weak <- gain_itr(fit, sparse, reference = "all")[3, ]
stopifnot(weak$comparisons == 6L, weak$changed_reference_matches == 1L,
          is.finite(weak$gain), weak$status == "insufficient_support",
          is.na(weak$gain_se))

# Unchanged recommendations still count towards the planned family.
fixed <- fit_itr(train, probability = "p", loss = "l2",
                 lambda = .02, kappa = .35, kappa2 = 0)
flat <- gain_itr(fixed, test, reference = "all")
same <- flat$reference == "IntLS"
stopifnot(all(flat$comparisons == 6L), all(flat$status[same] == "no_changes"),
          all(is.na(flat$gain_se[same])), all(flat$gain[same] == 0))

# Only actual borrowing contrasts enter the family for mixed models.
models <- list(north = fit_itr(train$north, probability = "p", lambda = .02,
                               donor = itr_rule(c("(Intercept)" = 1, X = 0, Z = 0)),
                               kappa = .35),
               south = fit_itr(train$south, probability = "p", lambda = .02))
mixed <- gain_itr(models, test, reference = "all")
stopifnot(all(mixed$comparisons == 1L), mixed$status[2] == "no_borrowing",
          identical(mixed$reference, c("SepL", "SepL")),
          inherits(try(gain_itr(fit, test, reference = "unknown"), silent = TRUE),
                   "try-error"),
          inherits(try(gain_itr(fit, train, reference = "previous"), silent = TRUE),
                   "try-error"))
