# Bian et al. (2026), Biometrics, doi 10.1093/biomtc/ujag083
# Uniform inputs and the original X3 transformation in both samples.
# Add --published only to reproduce the original mixed-distribution simulation.
# Rscript --vanilla replication/compare-methods.R [--published] [optional-output.csv]
# Set MC_CORES before running R to parallelize seeds on Unix.
library(IntegrativeITR)
args <- commandArgs(trailingOnly = TRUE)
published_design <- "--published" %in% args
args <- setdiff(args, "--published")
stopifnot(length(args) <= 1L, !any(startsWith(args, "--")))
design <- if (published_design) "published" else "uniform-x3"
cat("Covariate design:", design, "\n")
methods <- c("SepL", "IntLS", "IntLF")
settings <- rbind(expand.grid(n2 = c(100L, 200L, 300L), rho = c(.9, .7, .5)),
                  data.frame(n2 = 100L, rho = .3))
one_seed <- function(seed) {
  # The original driver generates both test samples in sequence without
  # drawing outcomes or treatments. Reuse the profiles across settings.
  set.seed(seed + 5678L, "Mersenne-Twister", "Inversion", "Rejection")
  test <- lapply(1:2, function(j) {
    x <- matrix(runif(100000L * 10L, -1, 1), ncol = 10L)
    # Match simulate_itr() in both the package and published designs.
    x[, 3] <- .8 * x[, 3] + .2 * x[, 1]
    u <- x[, 1]
    v <- x[, 2]
    main <- if (j == 1L) 1 + 2 * u + v^2 + u * v else
      1 + 2 * u^2 + 1.5 * v + .5 * u * v
    list(x = cbind(1, x), main = main)
  })
  do.call(rbind, lapply(seq_len(nrow(settings)), function(i) {
    n2 <- settings$n2[i]
    rho <- settings$rho[i]
    d <- simulate_itr(c(100L, n2), rho = rho, seed = seed,
                      distribution = if (published_design) "normal" else "uniform")
    f <- fit_itr(d, protocol = "biometrics", seed = seed)
    beta <- lapply(methods, function(m) coef(f, method = m))
    # With signed arms, the optimal mean reward is main + abs(effect).
    # Choosing the other arm loses twice the magnitude of the half-contrast.
    do.call(rbind, lapply(1:2, function(j) {
      x <- test[[j]]$x
      effect <- .2 - x[, 2] - 2 * c(1, rho)[j] * x[, 3]
      b <- vapply(beta, function(m) m[, j], numeric(ncol(x)))
      wrong <- (x %*% b > 0) != (effect > 0)
      loss <- 2 * colMeans(abs(effect) * wrong)
      value <- mean(test[[j]]$main + abs(effect)) - loss
      data.frame(seed, n1 = 100L, n2, rho, trial = j, method = methods,
                 loss, value, design, row.names = NULL)
    }))
  }))
}
cores <- if (.Platform$OS.type == "windows") 1L else as.integer(Sys.getenv("MC_CORES", "1"))
results <- do.call(rbind, parallel::mclapply(1235:1434, one_seed,
                    mc.cores = cores, mc.set.seed = FALSE))
stopifnot(nrow(results) == 12000L, all(is.finite(results$loss)), all(results$loss >= 0),
          all(is.finite(results$value)))
if (length(args)) write.csv(results, args[1], row.names = FALSE)

v <- matrix(results$loss, ncol = 200L)
rmse <- matrix(sqrt(rowMeans(v^2)), ncol = 3L, byrow = TRUE,
               dimnames = list(NULL, methods))
labels <- results[seq(1, nrow(v), 3), c("rho", "n2", "trial")]
values <- matrix(rowMeans(matrix(results$value, ncol = 200L)), ncol = 3L,
                 byrow = TRUE, dimnames = list(NULL, methods))
cat("Mean expected outcome across 200 simulated pairs. Higher is better.\n")
print(data.frame(labels, round(values, 3)), row.names = FALSE)
reduction <- 100 * (1 - rmse[, 2:3] / rmse[, 1])
colnames(reduction) <- c("IntLS_pct", "IntLF_pct")
cat("Value RMSE and percentage reduction from SepL. Negative means worse.\n")
print(data.frame(labels, round(rmse, 3), round(reduction, 1)), row.names = FALSE)

# Compare against paper targets only under the original design.
if (published_design) {
  # Web Table C.1 reports estimated minus optimal value (negative loss).
  check <- t(apply(-v[1:6, ], 1, function(x)
    c(mean(x), sd(x), quantile(x, c(.025, .975), names = FALSE))))
  published <- rbind(c(-.112, .087, -.360, -.022), c(-.095, .067, -.281, -.022),
                     c(-.092, .064, -.266, -.020), c(-.188, .131, -.490, -.038),
                     c(-.154, .110, -.402, -.031), c(-.142, .102, -.399, -.028))
  cat("Web Table C.1 (rho = 0.9, n1 = n2 = 100) summaries matching to three decimals",
      sum(round(check, 3) == published), "of 24\n")
  # Rounded value RMSEs from the original saved Figure 1 simulations, in
  # the same setting, trial and method order as the first 18 rows above.
  figure1 <- matrix(c(
    .1418,.1162,.1117, .2283,.1892,.1742, .1418,.1229,.1119, .1170,.1032,.0978,
    .1418,.1202,.1067, .0884,.0804,.0784, .1418,.1256,.1223, .2419,.1988,.1813,
    .1418,.1266,.1185, .1382,.1174,.1118, .1418,.1222,.1135, .1060,.0938,.0900,
    .1418,.1346,.1357, .2619,.2141,.1943, .1418,.1316,.1268, .1657,.1406,.1320,
    .1418,.1264,.1244, .1369,.1194,.1151), ncol = 3, byrow = TRUE)
  cat("Figure 1 simulation RMSEs matching to four decimals",
      sum(round(rmse[1:18, ], 4) == figure1), "of 54\n")
  # In this symmetric design the benefit error equals twice the value error.
  divergent <- rmse[labels$rho == .3, ]
  reference <- rbind(c(.142, .153, .162), c(.283, .243, .229))
  benefit <- rbind(c(.284, .306, .323), c(.566, .486, .458))
  cat("Section 4.2 RMSEs matching to three decimals",
      sum(round(divergent, 3) == reference) + sum(round(2 * divergent, 3) == benefit),
      "of 12\n")
  stopifnot(all(round(check, 3) == published), all(round(rmse[1:18, ], 4) == figure1),
            all(round(divergent, 3) == reference), all(round(2 * divergent, 3) == benefit))
}
