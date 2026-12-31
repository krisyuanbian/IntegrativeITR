library(IntegrativeITR)

# Generated with the submitted Simulation/func.R using seed 1239 and the
# original CV grids and splits. Both studies select nonzero borrowing at
# both stages. Only synthetic-data coefficients are stored here.
seed <- 1239L
d <- simulate_itr(n = 100L, seed = seed, distribution = "normal")
ids <- lapply(c(666L, 6666L), function(offset) {
  set.seed(seed + offset)
  sample(3, 100L, replace = TRUE)
})
fit <- fit_itr(d, folds = ids)
penalties <- c(0.01, 2, 2, 0.005, 2, 2)
expected <- c(0.1444930141, -0.5341206169, -0.9206611948, -0.2401692033,
  0.0626918844, 0.1200253202, 0.1325047915, 0.1537825321, -0.0741140058,
  0.0313258399, 0.0685317997, 0.3470633811, -0.7802637215, -1.2501769106,
  -0.1845400741, -0.0101402361, 0.2630638761, 0.0508583483, 0.1315475876,
  0.0212412963, 0.163552076, -0.0064281349, 0.4374633984, -0.9371598921,
  -1.5433943852, -0.2016240686, -0.0136862348, 0.2485459993, 0.0751936651,
  0.1277600047, 0.0653552629, 0.2230198545, -0.0539811934, 0.0943789792,
  -0.3273334132, -0.4218072851, 0.0640452309, -0.008418131, 0.0301117334,
  -0.0327667898, -0.0542119677, 0.1013623311, 0.0235470956, -0.107233777,
  0.0726909152, -0.4990261776, -0.5985311396, 0.0616220893, -0.0227149115,
  0.038681799, 0.0088192406, 0.0584181962, 0.1553657325, 0.0270145426,
  -0.1125889397, 0.0827471546, -0.5393189087, -0.6964506198, 0.0165012005,
  0.0211111351, 0.0672066317, 0.0400323598, 0.0961985808, 0.1376550439,
  0.0512565713, -0.0614225822)
# Trial 1 followed by trial 2, each in SepL, IntLS and IntLF order.
actual <- unlist(lapply(fit$models, function(x) lapply(x, function(m) m$beta)))
stopifnot(identical(summary(fit)$selected, penalties), length(actual) == 66L,
          max(abs(unname(actual) - expected)) < 1e-6)
