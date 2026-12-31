library(IntegrativeITR)
d <- simulate_itr(c(64, 72), seed = 41)
test <- simulate_itr(c(80, 90), seed = 42)
for (kernel in c("linear", "rbf")) {
  pair <- fit_itr(d, method = "SepL", kernel = kernel, standardize = TRUE,
                  lambda = c(.02, .1))
  for (j in 1:2) {
    one <- fit_single_itr(d[[j]], kernel = kernel, standardize = TRUE,
                          lambda = c(.02, .1), folds = unname(pair$folds[j]))
    stopifnot(identical(one$models[[1]], pair$models[[j]]),
              identical(predict(one, test[[j]]), predict(pair, test[[j]], j)),
              identical(predict(one, test[[j]], type = "score"),
                        predict(pair, test[[j]], j, type = "score")),
              identical(evaluate_itr(one, test[[j]])$value, evaluate_itr(pair, test)$value[j]))
  }
}
pdf(NULL)
points <- plot(one, test[[2]])
dev.off()
stopifnot(identical(points$treatment, predict(one, test[[2]])))
bad <- function(expr) inherits(try(expr, silent = TRUE), "try-error")
stopifnot(bad(fit_single_itr(d)), bad(predict(pair, test[[1]])),
          bad(fit_single_itr(d[[1]], method = "IntLS")))
custom <- transform(d[[1]], response = Y, arm = ifelse(A == 1, "B", "C"))
fit <- fit_single_itr(custom, formula = response ~ X1 + X2, treatment = "arm",
                      positive_treatment = "B", lambda = .05)
stopifnot(all(predict(fit, custom) %in% c("B", "C")))

# The single-trial interface uses the specified arm as +1 for all five methods.
custom$response <- custom$Y - min(custom$Y) + 1
for (m in c("SepL", "OWL", "RWL", "AOL", "Q")) {
  single <- fit_single_itr(custom, response ~ X1 + X2, treatment = "arm",
                           positive_treatment = "C", method = m, lambda = .05)
  reference <- fit_itr(custom, response ~ X1 + X2, treatment = "arm",
                       shared_treatment = "C", method = m, lambda = .05)
  score <- predict(single, custom, type = "score")
  stopifnot(identical(coef(single), coef(reference)),
            identical(score, predict(reference, custom, type = "score")),
            identical(predict(single, custom), ifelse(score > 0, "C", "B")))
}
stopifnot(!"shared_treatment" %in% names(formals(fit_single_itr)),
          bad(fit_single_itr(d[[1]], shared_treatment = 1)),
          bad(fit_single_itr(d[[1]], positive_treatment = 1, shared_treatment = 1)))
