library(IntegrativeITR)

# Synthetic unequal allocation. The reference numbers below were obtained
# with the submitted Application/func.R using tools/compare-application.R.
seed <- 1235L
d <- simulate_itr(c(160, 200), p = 5, seed = seed, distribution = "normal")
set.seed(seed + 777L, "Mersenne-Twister", "Inversion", "Rejection")
for (j in 1:2) {
  q <- c(0.65, 0.4)[j]
  a <- 2 * rbinom(nrow(d[[j]]), 1L, q) - 1
  effect <- 0.2 - d[[j]]$X1 - c(2, 1.8)[j] * d[[j]]$X2
  d[[j]]$Y <- d[[j]]$Y + effect * (a - d[[j]]$A)
  d[[j]]$A <- a
  d[[j]]$P <- ifelse(a == 1, q, 1 - q)
}

# The two separate fits use consecutive draws. Both sharing stages restart
# the stream for each target. Only trial 2 changes folds between stages.
draw <- function(data) sample(3, nrow(data), replace = TRUE)
set.seed(seed + 666L)
separate <- lapply(d, draw)
sharing <- lapply(d, function(data) {
  set.seed(seed + 666L)
  draw(data)
})
rng <- .Random.seed
fit <- fit_itr(d, probability = "P", protocol = "application", seed = seed)
stopifnot(identical(.Random.seed, rng), identical(fit$protocol, "application"),
          identical(fit$folds, separate), identical(fit$sharing_folds, sharing),
          !identical(separate[[2]], sharing[[2]]),
          identical(summary(fit)$selected, c(.01, 1.5, 0, .5, 1, 0)))

test <- simulate_itr(1000L, p = 5, seed = seed + 5678L, distribution = "normal")
for (j in 1:2) {
  stages <- fit$models[[j]]
  stopifnot(identical(stages$SepL$grid, c(.01, .02, .05, .1, .2, .5)),
            identical(stages$IntLS$grid, c(0, .1, .2, .5, 1, 1.5, 2)),
            identical(stages$IntLF$grid, stages$IntLS$grid))
  counts <- vapply(c("SepL", "IntLS", "IntLF"), function(m)
    sum(predict(fit, test[[j]], j, type = "rule", method = m) == 1), integer(1))
  stopifnot(all(counts == if (j == 1L) c(528, 553, 553) else c(483, 488, 487)))
}

# Reproduce bootstrap draws by hand. Every copy of a row retains its fold
# ID separately for SepL and for the two integrated fits.
boot <- bootstrap_itr(fit, d, B = 2L, seed = 145L)
stopifnot(boot$successful == 2L, identical(.Random.seed, rng))
set.seed(145L)
for (b in 1:2) {
  indices <- lapply(d, function(data) sample.int(nrow(data), nrow(data), replace = TRUE))
  train <- Map(function(data, i) data[i, , drop = FALSE], d, indices)
  ids <- lapply(list(separate = separate, sharing = sharing), function(group)
    Map(function(id, i) id[i], group, indices))
  refit <- fit_itr(train, probability = "P", protocol = "application",
                   folds = ids, seed = NULL)
  stopifnot(identical(refit$folds, ids$separate),
            identical(refit$sharing_folds, ids$sharing),
            max(abs(coef(refit) - boot$coefficients[, , b])) < 1e-10)
}
