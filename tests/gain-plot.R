library(IntegrativeITR)
bad <- function(expr) inherits(try(expr, silent = TRUE), "try-error")
train <- simulate_itr(c(80, 120), p = 4, seed = 451)
held <- simulate_itr(c(400, 380), p = 4, seed = 452)
fit <- fit_itr(train, lambda = .05, kappa = .3, kappa2 = .5)
grDevices::pdf(NULL, width = 7, height = 4.7)
graphics::par(mar = c(3, 4.5, 2, 1))
before <- graphics::par("mar")
g <- withVisible(plot_itr(fit, "gain", newdata = rev(held), reference = "all"))
stopifnot(!g$visible, identical(g$value, gain_itr(fit, held, reference = "all")),
          identical(graphics::par("mar"), before))
p <- plot_itr(fit, "gain", newdata = held, reference = "previous",
              conf_level = .90, adjust = "none")
stopifnot(identical(p, gain_itr(fit, held, .90, "none", "previous")))

# Zero-width ranges, missing ratios and a selected procedure with no borrowing.
same <- fit_itr(train, lambda = .05, kappa = 0, kappa2 = 0, loss = "l2")
constant <- plot_itr(same, "gain", newdata = held, reference = "all")
stopifnot(all(constant$status == "no_changes"), all(constant$gain == 0))
one <- lapply(held, function(d) d[1, , drop = FALSE])
sparse <- plot_itr(fit, "gain", newdata = one)
stopifnot(all(is.na(sparse$gain_lower)), identical(sparse, gain_itr(fit, one)))
cv <- cv_itr(train, outer = 2, inner = 2, folds = 2, lambda = .05,
             kappa = .2, min_gain = 1e6)
selected <- plot_itr(cv, "gain", newdata = held)
stopifnot(identical(selected, gain_itr(cv, held)), all(selected$status == "no_borrowing"),
          bad(plot_itr(cv, "gain", newdata = held, reference = "all")),
          bad(plot_itr(fit, "gain")), bad(plot_itr(fit, "gain", newdata = train)),
          identical(graphics::par("mar"), before))
grDevices::dev.off()
