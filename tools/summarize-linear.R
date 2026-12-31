# From the package root, summarize the output of replication/compare-methods.R.
# Rscript --vanilla tools/summarize-linear.R raw.csv [summary.csv]
args <- commandArgs(trailingOnly = TRUE)
if (!length(args) || length(args) > 2L)
  stop("Supply a raw results CSV and optionally an output CSV.")
d <- read.csv(args[1L], stringsAsFactors = FALSE, check.names = FALSE)
design <- unique(d$design)
if (length(design) != 1L || !design %in% c("uniform-x3", "published"))
  stop("Supply results for one labeled design from replication/compare-methods.R.")
filename <- if (design == "uniform-x3") "uniform-linear.csv" else "biometrics-linear.csv"
out <- if (length(args) == 2L) args[2L] else file.path("inst", "extdata", filename)
if (basename(out) %in% c("uniform-linear.csv", "biometrics-linear.csv") &&
    basename(out) != filename) stop("Output filename conflicts with the covariate design.")
if (normalizePath(args[1L]) == normalizePath(out, mustWork = FALSE))
  stop("Use a different file for the summary.")

methods <- c("SepL", "IntLS", "IntLF")
seeds <- 1235:1434
expected <- expand.grid(seed = seeds, method = methods, trial = 1:2,
                        n2 = c(100, 200, 300), rho = c(.9, .7, .5, .3),
                        stringsAsFactors = FALSE)
expected <- expected[expected$rho != .3 | expected$n2 == 100, ]
expected$n1 <- 100

if (anyDuplicated(names(d)) || !all(c(names(expected), "loss", "value") %in% names(d)) ||
    nrow(d) != nrow(expected) || anyNA(d[names(expected)]))
  stop("Expected 12,000 rows with seed, n1, n2, rho, trial, method, loss and value.")
if (!is.numeric(d$loss) || any(!is.finite(d$loss)) || any(d$loss < 0))
  stop("Every loss must be finite and nonnegative.")
if (!is.numeric(d$value) || any(!is.finite(d$value)))
  stop("Every value must be finite.")

# Compare every sorted key with the complete design. Equal group counts
# alone would miss a duplicated seed that displaced another one.
d <- d[order(-d$rho, d$n2, d$trial, match(d$method, methods), d$seed), ]
for (key in names(expected)) {
  if (!all(d[[key]] == expected[[key]]))
    stop("Missing, duplicate or unexpected seed, trial, method or design.")
}

# Each column is one method in one trial and design, ordered by seed.
loss <- matrix(d$loss, nrow = length(seeds))
value <- matrix(d$value, nrow = length(seeds))
# The same test profiles and optimal rule underlie all three fitted rules.
optimal <- value + loss
separate <- seq.int(1L, ncol(optimal), by = length(methods))
if (any(abs(optimal - optimal[, rep(separate, each = length(methods))]) > 1e-10))
  stop("Loss plus value must agree across methods for each trial and seed.")
rmse <- sqrt(colMeans(loss^2))
if (any(!is.finite(rmse))) stop("Non-finite RMSE.")
first <- seq.int(1L, nrow(d), by = length(seeds) * length(methods))
summary_rows <- d[first, c("n1", "n2", "rho", "trial")]
summary_rows$replicates <- length(seeds)
per_method <- function(x) {
  as.data.frame(matrix(sprintf("%.9f", x), ncol = length(methods), byrow = TRUE),
                stringsAsFactors = FALSE)
}
# Keep the original RMSE columns and append the mean policy values.
summary_rows[methods] <- per_method(rmse)
summary_rows[paste0("value_", methods)] <- per_method(colMeans(value))
write.csv(summary_rows, out, row.names = FALSE, quote = FALSE)
