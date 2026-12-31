library(IntegrativeITR)
d <- simulate_itr(c(75, 94), p = 3, seed = 1241)
x <- lapply(simulate_itr(c(97, 53), p = 3, seed = 525),
            function(z) z[c("X3", "X1", "X2")])
names(d) <- names(x) <- c("North", "South")
for (j in 1:2) {
  d[[j]]$A <- ifelse(d[[j]]$A == 1, "B", c("A", "C")[j])
  d[[j]]$X2 <- d[[j]]$X2 * j + j
}
for (k in c("linear","rbf")) {
  fit <- fit_itr(d, shared_treatment = "B", kernel = k, standardize = TRUE,
                 lambda = .05, kappa = .3)
  a <- agreement_itr(fit, rev(x))
  stopifnot(identical(a, agreement_itr(fit, x)), nrow(a) == 6L,
            all(rowSums(a[4:7]) == a$n),
            all(a$agreement == (a$both_shared + a$neither_shared) / a$n))
  for (j in 1:2) {
    donor <- predict(fit, x[[j]], 3-j, method = "SepL") == "B"
    for (m in fit$methods) {
      target <- predict(fit, x[[j]], j, method = m) == "B"
      b <- a[a$study == names(d)[j] & a$method == m, ]
      stopifnot(b$agreement == mean(target == donor),
                b$target_only == sum(target & !donor),
                b$donor_only == sum(!target & donor))
    }
    if (k == "linear") {
      local <- fit_itr(d[j], donor = export_itr(fit, 3-j), shared_treatment = "B",
                       standardize = TRUE, lambda = .05, kappa = .3)
      b <- agreement_itr(local, x[[j]])
      ref <- a[a$study == names(d)[j] & a$method != "IntLF", ]
      rownames(ref) <- NULL
      stopifnot(identical(b, ref))
    }
  }
}
rule <- itr_rule(c("(Intercept)"=0, X1=0, X2=0, X3=0), "B")
f <- fit_itr(d[1], donor=rule, shared_treatment="B", lambda=.05, kappa=.3)
a <- agreement_itr(f, x[[1]])
stopifnot(all(a$donor_zero==a$n), all(a$both_shared+a$donor_only==0))
fails <- function(expr) inherits(try(force(expr), silent=TRUE),"try-error")
stopifnot(fails(agreement_itr(fit, list(West=x[[1]], East=x[[2]]))),
          fails(agreement_itr(fit, list(x[[1]]["X1"], x[[2]]))),
          fails(agreement_itr(fit_itr(d[[1]], shared_treatment="B"), x[[1]])))
