# Qiu, Zeng and Wang (2024), Statistics in Precision Health, pp. 208-210.
# https://doi.org/10.1007/978-3-031-50690-1_8
# Source this file and call qiu_demo(), or run Rscript --vanilla qiu.R.
#
# The studies compare the same two treatments. Code the same arm +1
# everywhere, the other -1. Y is reward (larger is better), p is the
# probability of the arm actually received. Supply numeric baseline
# columns in matching units. Each coarser panel must be available in the
# comprehensive study. Sharing assumes comparable conditional treatment
# effects across the trial populations. Train donor rules independently.
# The examples use fixed weights and penalties. Use training data alone
# for any tuning, then evaluate on independent, unaugmented trial data.

qiu_demo <- function() {
  set.seed(781)
  trial <- function(n, q, rich) {
    z <- runif(n, -1, 1)
    w <- runif(n, -1, 1)
    a <- ifelse(runif(n) < q, 1, -1)
    y <- 2 + z / 2 + a * (z + w / 2) + runif(n, -0.4, 0.4)
    d <- data.frame(z, A = a, Y = y, p = ifelse(a == 1, q, 1 - q))
    if (rich) d$w <- w
    d
  }
  x <- c("z", "w")
  rich_donor <- trial(180, .6, TRUE)
  coarse_donor <- trial(160, .4, FALSE)
  high <- trial(140, .6, TRUE)
  low <- trial(95, .4, FALSE)
  test_high <- trial(1200, .6, TRUE)
  test_low <- trial(1200, .4, FALSE)
  # Compare sharing to no sharing within each trial on the same participants.
  # These two fixed settings illustrate the equations in one simulation.
  do.call(rbind, lapply(c(0, .2), function(lambda) {
    fit_high <- IntegrativeITR::fit_qiu_itr(high, x, coarse_donor, "z", lambda)
    fit_low <- IntegrativeITR::fit_qiu_itr(low, "z", rich_donor, x, lambda,
                                             auxiliary = high)
    data.frame(lambda,
      comprehensive_value = IntegrativeITR::evaluate_itr(fit_high, test_high)$value,
      coarse_value = IntegrativeITR::evaluate_itr(fit_low, test_low)$value)
  }))
}

if (sys.nframe() == 0L) print(qiu_demo())
