# Qiu, Zeng & Wang (2024), Sections 3.1--3.3, DOI 10.1007/978-3-031-50690-1_8.
# Adaptation of the chapter, not a transcription of its tables.
# From a checkout with the current IntegrativeITR installed:
# Rscript --vanilla replication/qiu.R qiu-comparison.csv 200 1
# Optional arguments: output file, number of replicates, number of workers.
library(IntegrativeITR)
args <- commandArgs(trailingOnly = TRUE)
output <- if (length(args)) args[1] else "qiu-comparison.csv"
reps <- if (length(args) >= 2L) as.integer(args[2]) else 200L
workers <- if (length(args) >= 3L) as.integer(args[3]) else 1L
stopifnot(reps >= 2L, workers >= 1L)
if (.Platform$OS.type == "windows") workers <- 1L

test_n <- 100000L
high <- paste0("X", 1:6)
low <- high[1:4]
mix_high <- c(.4, .1, .4, .1)
mix_low <- c(.2, .3, .2, .3)
validation <- list(c(.25, .25, .25, .25), c(.2, .2, .3, .3),
                   c(.5, 0, .5, 0), c(0, .5, 0, .5))

draw <- function(n, mix) {
  group <- sample.int(4L, n, replace = TRUE, prob = mix)
  # Follow the fourth centroid in Qiu et al. (2018), ExampleCode.m.
  # The 2024 chapter, p. 212, instead prints +0.5 for the fourth group.
  center <- c(1, .5, -1, -.5)[group]
  x <- matrix(rnorm(6L * n), n, dimnames = list(NULL, high))
  x[, 1:3] <- x[, 1:3] + center
  # Equation (5), including its common +1 offset. The latent group and
  # potential means are retained for evaluation only, never for fitting.
  a1 <- c(1, .6, .5, .3)[group]
  a2 <- c(.5, .3, 1, .6)[group]
  base <- 1 + .5 * x[, 4]
  plus <- base + c(.8, .3, 0, 0)[group] + a1 * x[, 5]
  minus <- base + c(0, 0, .8, .3)[group] + a2 * x[, 5]
  arm <- sample(c(1, -1), n, replace = TRUE)
  y <- ifelse(arm == 1, plus, minus) + rnorm(n, sd = sqrt(.25 + a1^2))
  list(data = data.frame(x, A = arm, p = .5, Y = y), plus = plus, minus = minus)
}

# Set the ramp width and cost to values on the ABLO example's grid.
# For a target of n = 200, C = 0.5 corresponds to 1/(2*C*n) = 0.005
# in the package's average loss. Only the sharing weight is tuned here.
# The treatment-free baseline uses least squares in each training split
# instead of the bagged regression trees in the 2018 MATLAB example.
learn <- function(target, x, donor, z, seed, auxiliary = NULL) {
  fit <- function(weights, grid) {
    fit_qiu_itr(target, x, donor, z, lambda = grid, auxiliary = auxiliary,
                penalty = .005, loss = "ramp", ramp_width = 1,
                weighting = weights, folds = 5L, seed = seed)
  }
  grid <- c(0, .25, .5, 1, 2)
  list(Separate = fit("benefit", 0), "Int-Equal" = fit("equal", grid),
       "Int-Ben" = fit("benefit", grid))
}

assess <- function(fit, sample) {
  # The optimal arm maximizes the true conditional mean given the group
  # and all covariates. Each rule uses only its own set of covariates.
  arm <- predict(fit, sample$data, type = "rule")
  diff <- sample$plus - sample$minus
  c(value = mean(ifelse(arm == 1, sample$plus, sample$minus)),
    benefit = mean(arm * diff), accuracy = mean(arm * diff > 0))
}

one <- function(i) {
  set.seed(1247L + i, "Mersenne-Twister", "Inversion", "Rejection")
  rich <- draw(200L, mix_high)$data
  sparse <- draw(200L, mix_low)$data[c(low, "A", "p", "Y")]
  # Keep the people used to score the high-resolution rule in (4)
  # independent of those whose outcomes trained it.
  extra <- draw(200L, mix_high)$data[c(high, "A", "p")]
  rules <- list(high = learn(rich, high, sparse, low, 2100L + i),
                low = learn(sparse, low, rich, high, 3100L + i, extra))
  tests <- lapply(validation, function(mix) draw(test_n, mix))
  by_target <- lapply(names(rules), function(direction) {
    fits <- rules[[direction]]
    do.call(rbind, lapply(seq_along(tests), function(setting) {
      metrics <- t(vapply(fits, assess, numeric(3), sample = tests[[setting]]))
      data.frame(direction, setting, method = names(fits), metrics,
                 row.names = NULL)
    }))
  })
  do.call(rbind, by_target)
}

results <- parallel::mclapply(seq_len(reps), one, mc.cores = workers,
                               mc.set.seed = FALSE)
stopifnot(all(vapply(results, is.data.frame, logical(1))))
out <- results[[1L]][c("direction", "setting", "method")]
for (key in c("value", "benefit", "accuracy")) {
  mat <- vapply(results, function(row) row[[key]], numeric(nrow(out)))
  out[[key]] <- rowMeans(mat)
  out[[paste0(key, "_se")]] <- apply(mat, 1, sd) / sqrt(reps)
}
out$replicates <- reps
out$n_test <- test_n
write.csv(out, output, row.names = FALSE)
