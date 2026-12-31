library(IntegrativeITR)
set.seed(122)
before <- .Random.seed
tr <- simulate_itr(c(90, 120), p = 4, seed = 5)
te <- simulate_itr(c(50, 70), p = 4, seed = 6)
names(tr) <- names(te) <- c("first", "second")
labels <- function(s) {
  for (i in 1:2)
    s[[i]]$A <- factor(ifelse(s[[i]]$A == 1, "B", c("A", "C")[i]))
  s
}
tr <- labels(tr)
te <- labels(te)
f <- fit_itr(tr, shared_treatment = "B", seed = 21)
f2 <- fit_itr(rev(tr), shared_treatment = "B", folds = f$folds)
stopifnot(identical(.Random.seed, before), nrow(summary(f)) == 6L,
          identical(coef(f), coef(f2)[, 2:1]),
          identical(evaluate_itr(f, te), evaluate_itr(f, rev(te))))
for (j in 1:2) {
  x <- te[[j]]
  y <- predict(f, x, study = j)
  decision <- predict(f, x, study = names(tr)[j], type = "rule")
  stopifnot(identical(y, predict(f, x[rev(names(x))], study = j)),
            all(y == ifelse(decision == 1, "B", c("A", "C")[j])))
}
boot <- bootstrap_itr(f, tr, B = 3, seed = 14)
stopifnot(boot$successful == 3L, all(is.finite(boot$se)), nrow(boot$oob) == 18L,
          identical(.Random.seed, before))
grDevices::pdf(NULL)
plot(f, main = "Coefficient estimates")
plot(f, te[[1]], study = 1, col = "red", xlab = "Separate")
points <- plot(f, te[[1]], study = "first")
grDevices::dev.off()
stopifnot(nrow(points) == 50L)
s <- simulate_itr(50, p = 3, seed = 199)
stopifnot(all(is.finite(coef(fit_itr(s, method = "IntLS")))))
fail <- function(e) inherits(try(force(e), silent = TRUE), "try-error")
stopifnot(fail(fit_itr(s[1])), fail(fit_itr(s, lambda = -1)),
          fail(fit_itr(s, folds = list(rep(1, 50), rep(1, 50)))),
          fail(fit_itr(s, shared_treatment = "other")), fail(fit_itr(s, maxit = 1)),
          fail(fit_itr(s, probability = 0.7)), fail(fit_itr(s, probability = "unknown")),
          fail(fit_itr(s, covariates = c("X1", "Y"))),
          fail(predict(f, te[[1]], study = 3)), fail(predict(f, te[[1]][-1], 1)))
scaled <- lapply(s, function(z) { z$X1 <- scale(z$X1); z })
plain <- lapply(scaled, function(z) { z$X1 <- as.numeric(z$X1); z })
a <- fit_itr(scaled, lambda = 0.1, kappa = 0.05)
b <- fit_itr(plain, lambda = 0.1, kappa = 0.05)
stopifnot(identical(coef(a), coef(b)))
for (bad in list(transform(s[[1]], Y = 0), transform(s[[1]], A = 1),
                 transform(s[[1]], X1 = NA_real_), transform(s[[1]], X1 = 1)))
  stopifnot(fail(fit_itr(list(bad, s[[2]]))))
test0 <- lapply(plain, function(z) transform(z, Y = 0))
stopifnot(all(evaluate_itr(b, test0)$value == 0))
