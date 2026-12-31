library(IntegrativeITR)
fails <- function(expr) inherits(try(force(expr), silent = TRUE), "try-error")
d <- simulate_itr(c(80, 90), p = 3, seed = 73)
names(d) <- c("North", "South")
# Make the outcome ordering nonunique, including some exact duplicate rows.
d <- lapply(d, function(x) {
  x$Y <- round(x$Y)
  x[1:3, ] <- x[4:6, ]
  x
})
permuted <- lapply(d, function(x) x[nrow(x):1, ])
test <- simulate_itr(c(80, 90), p = 3, seed = 83)
names(test) <- names(d)
f <- fit_itr(d, lambda = .03, kappa = .3)
again <- fit_itr(permuted, lambda = .03, kappa = .3)
stopifnot(identical(f$cohort_id, again$cohort_id),
          !identical(f$training_id, again$training_id),
          fails(bootstrap_itr(f, permuted, B = 2)),
          fails(gain_itr(f, permuted)), fails(gain_itr(f, unname(rev(d)))),
          fails(evaluate_itr(f, d, conf_level = .95)),
          fails(evaluate_itr(f, permuted, conf_level = .95)),
          nrow(evaluate_itr(f, d)) == 6L,
          nrow(evaluate_itr(f, rev(test), conf_level = .95)) == 6L,
          nrow(gain_itr(f, rev(test))) == 4L)
other <- lapply(permuted, function(x) transform(x, Y2 = -Y))
stopifnot(fails(evaluate_itr(f, other, outcome = "Y2", conf_level = .9)))
# The training labels of a named list of fits may not be permuted.
single <- lapply(names(d), function(s)
  fit_itr(d[s], method = "SepL", lambda = .03))
names(single) <- rev(names(d))
stopifnot(fails(gain_itr(single, test)))
names(single) <- names(d)
stopifnot(nrow(gain_itr(single, rev(test))) == 2L)
# Use the ordered fingerprint on fits saved before cohort_id was available.
old <- f
old$cohort_id <- NULL
stopifnot(fails(gain_itr(old, d)), fails(evaluate_itr(old, d, conf_level = .9)))
cv <- cv_itr(d, lambda = .03, kappa = .3, outer = 2, inner = 2, folds = 2)
stopifnot(fails(evaluate_itr(cv, permuted)), fails(gain_itr(cv, permuted)),
          cv$iteration_limits == 0, all(cv$fold_iteration_limits == 0),
          cv$final$iteration_limits == 0)
