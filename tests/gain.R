library(IntegrativeITR)
bad <- function(expr) inherits(try(expr, silent = TRUE), "try-error")

# Separate rule follows X, whereas a strong external adjustment prefers +1.
train <- expand.grid(A = c(-1, 1), X = c(-1, 1), i = 1:20)
train$Y <- train$A * train$X
train$p <- .5
fit <- fit_itr(train, covariates = "X", probability = "p", loss = "l2",
               lambda = .02, kappa = 8, donor = itr_rule(c("(Intercept)" = 1, X = 0)))
test <- expand.grid(X = c(-1, 1), i = 1:100)
test$A <- ifelse(test$i %% 10 < 7, 1, -1)
test$p <- ifelse(test$A == 1, .7, .3)
test$Y <- test$A * test$X + sin(test$i)
res <- gain_itr(fit, test)
w <- (test$A == 1) / test$p
v <- (test$A == test$X) / test$p
a <- weighted.mean(test$Y, w)
b <- weighted.mean(test$Y, v)
se <- sd(w * (test$Y - a) / mean(w) - v * (test$Y - b) / mean(v)) / sqrt(nrow(test))
stopifnot(res$status == "negative_transfer", res$changed_matches == 70,
          res$changed_separate_matches == 30, abs(res$gain - (a - b)) < 1e-10,
          abs(res$gain_se - se) < 1e-10,
          abs(res$gain_upper - (a - b + qnorm(.975) * se)) < 1e-10)

base <- fit_single_itr(train, covariates = "X", lambda = .02, probability = "p")
fits <- list(first = fit, second = fit, third = base)
samples <- list(third = test, second = transform(test, Y = -Y), first = test)
joint <- gain_itr(fits, samples)
single <- gain_itr(fits, samples, adjust = "none")
stopifnot(identical(joint$study, names(fits)), all(joint$comparisons == 2L),
          joint$status[2] == "positive_transfer", joint$status[3] == "no_borrowing",
          abs(joint$gain_upper[1] - (a - b + qnorm(.9875) * se)) < 1e-10,
          single$gain_lower[1] == res$gain_lower,
          joint$gain_lower[1] < single$gain_lower[1])
# Changed rows need support from both observed assignments.
same <- gain_itr(fit, subset(test, X == 1))
rare <- gain_itr(fit, subset(test, X == 1 | A == 1 | i == 9))
empty <- gain_itr(fit, subset(test, A == -1))
flat <- gain_itr(fit, transform(test, Y = 3))
stopifnot(same$status == "no_changes", same$gain == 0, is.na(same$gain_lower),
          rare$status == "insufficient_support", is.na(rare$gain_se),
          empty$status == "insufficient_support", is.na(empty$gain),
          flat$status == "zero_variance", flat$gain == 0, is.na(flat$gain_upper))
stopifnot(bad(gain_itr(fit, train)), bad(gain_itr(fit, test, conf_level = 1)),
          bad(gain_itr(fits, unname(samples))), bad(gain_itr(fits, samples[-1])),
          bad(gain_itr(fit_single_itr(train, method = "Q", lambda = .1), test)))

pair <- fit_itr(simulate_itr(80, seed = 11), kernel = "rbf", standardize = TRUE,
                lambda = .05, kappa = .2)
holdout <- simulate_itr(160, seed = 54)
rows <- gain_itr(pair, rev(holdout))
ref <- subset(borrowing_itr(pair, holdout), method != "SepL")
stopifnot(all(rows$comparisons == 4), identical(rows$study, ref$study),
          identical(rows$method, ref$method), identical(rows$gain, ref$gain))
