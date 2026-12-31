library(IntegrativeITR)
bad <- function(code) inherits(try(force(code), silent = TRUE), "try-error")
d <- simulate_itr(c(96, 108), p = 4, seed = 42)
d[[1]]$X1 <- 20 * d[[1]]$X1 + 120
d[[2]]$X1 <- 40 * d[[2]]$X1 + 180
d <- lapply(d, function(x) transform(x, sex = factor(ifelse(X4 > 0, "F", "M"))))
f <- fit_itr(d, Y ~ X1 + X2 + sex, standardize = TRUE, kappa = 0.2,
             lambda = c(0.02, 0.1), kappa2 = c(0, 0.1))
single <- fit_itr(d[[2]], lambda = .02)
stopifnot(single$method == "SepL", length(single$studies) == 1)
local_fit <- fit_itr(d[[2]], Y ~ X1 + X2 + sex, standardize = TRUE,
                     folds = unname(f$folds[2]), lambda = c(0.02, 0.1))
donor <- export_itr(local_fit)
stopifnot(identical(donor, export_itr(f, 2)),
          identical(names(donor), c("beta", "shared", "mapping", "covariates", "levels")))
target <- fit_itr(d[[1]], formula = Y ~ X1 + X2 + sex, donor = donor,
                  folds = f$folds[1], lambda = c(0.02, 0.1), standardize = TRUE,
                  kappa = 0.2)
stopifnot(identical(coef(target)[, 1], coef(f, "IntLS")[, 1]),
          nrow(summary(target)) == 2L,
          nrow(evaluate_itr(target, d[[1]])) == 2L)
# Verify the reported coefficients on the original, unscaled data.
X <- cbind(1, d[[1]]$X1, d[[1]]$X2, d[[1]]$sex == "M")
stopifnot(max(abs(X %*% coef(target) - predict(target, d[[1]], 1, "score"))) < 1e-9)
u <- fit_itr(d, Y ~ X1 + X2, lambda = .1, kappa = .2, standardize = TRUE)
manual <- itr_rule(coef(u, "SepL")[, 2])
t <- fit_itr(d[[1]], Y ~ X1 + X2, donor = manual, standardize = TRUE,
             lambda = .1, kappa = .2)
stopifnot(identical(coef(t)[, 1], coef(u, "IntLS")[, 1]))
g <- fit_itr(d, Y ~ X1 + X2, kernel = "rbf", standardize = TRUE,
             lambda = c(.03,.05), kappa = .2)
for (k in 1:3) {
  id <- g$folds[[1]] == k
  sub <- fit_itr(d[[1]][!id, ], Y ~ X1 + X2, kernel = "rbf", standardize = TRUE,
                 lambda = .03)
  v <- evaluate_itr(sub, d[[1]][id, ])$value
  stopifnot(abs(v - g$models[[1]]$SepL$fold_values[k, 1]) < 1e-9)
}
wrong <- donor
wrong$shared <- "B"
stopifnot(bad(export_itr(g)), bad(fit_itr(d[[1]], Y ~ X1 + X2 + sex, donor = wrong)),
          bad(fit_itr(d, Y ~ A + X1)), bad(fit_itr(d, Y ~ log(X2))),
          bad(fit_itr(d, Y ~ .)), bad(fit_itr(d, standardize = 1)),
          bad(predict(target, transform(d[[1]], sex = "unknown"), 1)),
          bad(itr_rule(c("(Intercept)" = 1, X = 1), center = c(X = 1), scale = c(X = 0))),
          bad(fit_itr(d[[1]], method = "IntLF", donor = donor)))
b <- bootstrap_itr(f, d, B = 4, seed = 93, profiles = d)
bt <- bootstrap_itr(target, d[[1]], B = 3, seed = 71, profiles = d[[1]])
stopifnot(length(bt$stability) == 1, all(is.finite(bt$se)))
grDevices::pdf(NULL)
s <- plot_itr(f, newdata = d[[1]], vars = c("X2", "X1"), n = 9)
tune <- plot_itr(f, "tuning", method = "SepL")
co <- plot_itr(f, "coefficients")
st <- plot_itr(b, "stability", "study1")
grDevices::dev.off()
ref <- data.frame(X1 = s$y[3], X2 = s$x[2], sex = s$reference$sex)
stopifnot(abs(s$score[2, 3] - predict(f, ref, 1, type = "score")) < 1e-8,
          sum(tune$selected) == 1, ncol(co) == 3,
          identical(st, b$stability[[1]]))
