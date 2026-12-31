library(IntegrativeITR)

# A balanced factorial design gives exact slopes at all three stages.
z <- expand.grid(x = c(-1, 1), A = c(-1, 1), rep = 1:10)
z$Y <- z$x * z$A
d <- list(one = z, two = z)
f <- fit_itr(d, covariates = "x", lambda = 0.5, kappa = 1, kappa2 = 2)
for (m in f$methods) {
  b <- coef(f, m)
  stopifnot(max(abs(b[1, ])) < 1e-7,
            max(abs(b[2, ] - c(SepL = 1/2, IntLS = 3/5, IntLF = 8/11)[[m]])) < 1e-5)
}
e <- evaluate_itr(f, d)
stopifnot(all(e$value == 1), all(e$opposite == -1), all(e$benefit == 2),
          all(e$shared_rate == 0.5))
f0 <- fit_itr(d, covariates = "x", lambda = 0.5, kappa = 0)
stopifnot(max(abs(coef(f0) - coef(f0, "SepL"))) < 1e-6)

# Conditional probability of the observed arm, unequal across rows.
w <- transform(z, P = 0.5)
g <- fit_itr(list(w, w), covariates = "x", probability = "P", method = "SepL",
             lambda = 0.5)
test <- data.frame(x = 1, A = c(1, 1, -1, -1), Y = c(2, 4, 8, 10),
                   P = c(0.25, 0.5, 0.5, 0.25))
v <- evaluate_itr(g, list(test, test))
stopifnot(max(abs(v$value - 8/3)) < 1e-12, max(abs(v$benefit + 20/3)) < 1e-12)
empty <- transform(test, A = -1)
u <- suppressWarnings(evaluate_itr(g, list(empty, empty)))
stopifnot(all(is.na(u$value)), all(is.na(u$benefit)), all(is.finite(u$opposite)))

# Directional derivative of the full objective including nonuniform weights.
s <- simulate_itr(c(60, 83), p = 4, seed = 41)
z <- s[[1L]]
P <- ifelse(z$A > 0, 0.65, 0.35)
trial <- list(X = cbind(1, as.matrix(z[, 1:4])), y = z$Y, a = z$A, p = P)
x <- cbind(1, as.matrix(s[[2]][, 1:4]))
b <- c(0.4, -0.1, 0.7, 0.22, -0.6)
donor <- rev(b)
ext <- list(X = x, score = drop(x %*% donor))
getinternal <- function(name) getFromNamespace(name, "IntegrativeITR")
prep <- getinternal(".prepare")(trial, donor)(0.4)
objective <- function(theta) getinternal(".risk")(theta, prep, 0.03, ext, 0.2)
gr <- getinternal(".gradient")(b, prep, 0.03, ext, 0.2)
numeric_gr <- apply(diag(length(b)), 1, function(v)
  (objective(b + v * 1e-6) - objective(b - v * 1e-6)) / 2e-6)
stopifnot(max(abs(gr - numeric_gr)) < 1e-6)
