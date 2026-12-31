library(IntegrativeITR)
bad <- function(code) inherits(try(force(code), silent = TRUE), "try-error")

# Attributes on user-supplied names or levels can contain original data.
d <- simulate_itr(c(80, 90), p = 3, seed = 16)
donor <- transform(d[[2]], group = factor(ifelse(X3 < 0, "low", "high")))
target <- transform(d[[1]], group = factor(ifelse(X3 < 0, "low", "high")))
vars <- structure(c("X1", "group", "X2"), private_rows = donor[1:2, ])
attr(donor$group, "levels") <- structure(levels(donor$group), private_rows = donor[2, ])
sender <- fit_itr(donor, covariates = vars, standardize = TRUE, lambda = .02)
rule <- unserialize(serialize(export_itr(sender), NULL))
stopifnot(identical(rule$covariates, c("X1", "group", "X2")),
          identical(rule$levels$group, c("high", "low")),
          identical(names(rule), c("beta", "shared", "mapping", "covariates", "levels")))

# Probe both levels in a different column order, with no treatment or outcome.
probe <- data.frame(X2 = c(-1, 1, 0), X1 = c(1, 0, -1), group = c("low", "high", "high"))
stopifnot(identical(predict(rule, probe, type = "rule"),
                    predict(sender, probe, type = "rule")),
          max(abs(predict(rule, probe) - predict(sender, probe, type = "score"))) < 1e-10,
          bad(predict(rule, transform(probe, group = "other"))),
          bad(predict(rule, probe["X1"])))
receive <- function(r) fit_itr(target, donor = r, covariates = names(probe),
                                standardize = TRUE, lambda = .02, kappa = .5)
stopifnot(receive(rule)$method == "IntLS")

# A missing or malformed field cannot silently switch to raw coefficients.
for (mapping in list(list(), list(centre = rule$mapping$center, sd = rule$mapping$scale),
                     list(center = NULL, scale = NULL), list(center = rule$mapping$center))) {
  broken <- rule
  broken$mapping <- mapping
  stopifnot(bad(predict(broken, probe)), bad(receive(broken)))
}
broken <- rule
broken$mapping <- NULL
stopifnot(bad(predict(broken, probe)), bad(receive(broken)))
broken <- rule
broken$levels$group <- rev(broken$levels$group)
stopifnot(bad(receive(broken)))
raw <- itr_rule(c("(Intercept)" = 0, X1 = 1))
stopifnot(identical(predict(raw, probe), probe$X1),
          identical(predict(raw, probe, type = "rule"), c(1, -1, -1)))
