# Rscript --vanilla tools/compare-application.R /path/to/Application/func.R 100
# Run the submitted functions on synthetic trials. The application driver,
# clinical data, preprocessing and participant splits are outside this check.
library(IntegrativeITR)
args <- commandArgs(trailingOnly = TRUE)
if (!length(args)) stop("Supply the path to code_submission/Application/func.R")
ref <- new.env(parent = globalenv())
sys.source(args[1], envir = ref)
synthetic_pair <- function(seed, allocation_seed) {
  d <- simulate_itr(c(160, 200), p = 5, seed = seed, distribution = "normal")
  set.seed(allocation_seed)
  for (j in 1:2) {
    a <- d[[j]]
    pi <- c(0.65, 0.4)[j]
    A <- 2 * rbinom(nrow(a), 1L, pi) - 1
    tau <- 0.2 - a$X1 - c(2, 1.8)[j] * a$X2
    a$Y <- a$Y + tau * (A - a$A)
    a$A <- A
    a$P <- ifelse(A == 1, pi, 1 - pi)
    d[[j]] <- a
  }
  d
}

# Keep the fixed-penalty comparison with the original synthetic example.
d <- synthetic_pair(823, 311)
fit <- fit_itr(d, probability = "P", protocol = "application",
               lambda = 0.02, kappa = 0.3, kappa2 = 0.7)
x <- lapply(d, function(a) cbind(1, as.matrix(a)))
# Columns 1:6 form the design. Columns 7, 8, 9 are A, Y, P.
sep <- lapply(x, function(z)
  ref$solve_SepL(numeric(6), z, 0.02, 8, 9, 7, 1:6, 1))
for (j in 1:2) {
  other <- 3 - j
  ls <- ref$solve_IntLS(sep[[j]], x[[j]], 0.02, 0.3, 8, 9, 7, 1:6, 1, sep[[other]])
  lf <- ref$solve_IntLF(ls, x[[j]], 0.02, 0.3, 0.7, 8, 9, 7, 1:6, 1, sep[[other]], x[[other]])
  b <- do.call(cbind, lapply(fit$models[[j]], function(z) z$beta))
  err <- max(abs(b - cbind(sep[[j]], ls, lf)))
  cat("Trial", j, "maximum coefficient difference", err, "\n")
  stopifnot(err < 1e-6)
}

# Application/run.R draws SepL folds successively from one random stream.
# Each subsequent stage restarts that stream separately for each target.
tuned_reference <- function(x, seed) {
  lambda <- c(.01, .02, .05, .1, .2, .5)
  kappa <- c(0, .1, .2, .5, 1, 1.5, 2)
  set.seed(seed + 666L)
  separate <- lapply(x, function(z) {
    lam <- ref$cv_SepL(numeric(6), z, 3, lambda, 8, 9, 7, 1:6, 1)
    b <- ref$solve_SepL(numeric(6), z, lam, 8, 9, 7, 1:6, 1)
    list(lam = lam, b = b)
  })
  lapply(1:2, function(j) {
    z <- x[[j]]
    other <- x[[3-j]]
    donor <- separate[[3-j]]$b
    lam <- separate[[j]]$lam
    b <- separate[[j]]$b
    set.seed(seed + 666L)
    s <- ref$cv_IntLS(b, z, lam, 3, kappa, 8, 9, 7, 1:6, 1, donor)
    ls <- ref$solve_IntLS(b, z, lam, s, 8, 9, 7, 1:6, 1, donor)
    set.seed(seed + 666L)
    h <- ref$cv_IntLF(ls, z, lam, s, 3, kappa, 8, 9, 7, 1:6, 1, donor, other)
    lf <- ref$solve_IntLF(ls, z, lam, s, h, 8, 9, 7, 1:6, 1, donor, other)
    list(penalty = c(lam, s, h), beta = cbind(b, ls, lf))
  })
}

compare_tuned <- function(seed) {
  trials <- synthetic_pair(seed, seed + 777L)
  x <- lapply(trials, function(a) cbind(1, as.matrix(a)))
  reference <- tuned_reference(x, seed)
  fit <- fit_itr(trials, probability = "P", protocol = "application", seed = seed)
  test <- simulate_itr(1000L, p = 5, seed = seed + 5678L, distribution = "normal")
  do.call(rbind, lapply(1:2, function(j) {
    stages <- fit$models[[j]]
    penalties <- vapply(stages, function(m) m$penalty, numeric(1))
    beta <- do.call(cbind, lapply(stages, function(m) m$beta))
    profiles <- test[[j]][paste0("X", 1:5)]
    rule <- vapply(c("SepL", "IntLS", "IntLF"), function(m)
      predict(fit, profiles, study = j, type = "rule", method = m), numeric(nrow(profiles)))
    scores <- cbind(1, as.matrix(profiles)) %*% reference[[j]]$beta
    data.frame(seed = seed, trial = j,
               penalty_matches = sum(penalties == reference[[j]]$penalty),
               max_abs_error = max(abs(beta - reference[[j]]$beta)),
               decisions = length(rule), changes = sum(rule != ifelse(scores > 0, 1, -1)))
  }))
}

reps <- if (length(args) > 1L) as.integer(args[2]) else 100L
stopifnot(reps > 0L)
results <- do.call(rbind, lapply(1234L + seq_len(reps), compare_tuned))
cat("Tuned synthetic pairs", reps, "\n")
print(aggregate(cbind(penalty_matches, decisions, changes) ~ trial, results, sum))
cat("Largest tuned coefficient difference", max(results$max_abs_error), "\n")
failures <- subset(results, penalty_matches != 3 | changes != 0 | max_abs_error >= 1e-6)
if (nrow(failures)) {
  print(failures, row.names = FALSE)
  stop("Application comparison differed from the supplied functions.")
}
