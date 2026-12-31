# Run from the package root after installing IntegrativeITR and DTRlearn2.
library(IntegrativeITR)
stopifnot(requireNamespace("DTRlearn2", quietly = TRUE))
trial <- function(n, allocation) {
  x <- matrix(runif(n * 4, -1, 1), n, dimnames = list(NULL, paste0("X", 1:4)))
  a <- ifelse(runif(n) < allocation, 1, -1)
  tau <- x[, 1] - 0.5 * x[, 2]
  y <- 4 + x[, 3] + a * tau + runif(n, -1, 1)
  list(data = data.frame(x, A = a, Y = y, p = ifelse(a == 1, allocation, 1 - allocation)),
       x = x, tau = tau)
}
run <- function(seed, allocation) {
  set.seed(seed)
  train <- trial(240, allocation)
  test <- trial(100000L, allocation)
  d <- train$data
  methods <- c("SepL", "OWL", "RWL", "AOL")
  rules <- sapply(methods, function(m) {
    f <- fit_single_itr(d, probability = "p", method = m, loss = "l2", lambda = 0)
    predict(f, test$data, type = "rule")
  })
  ref <- DTRlearn2::owl(train$x, list(d$A), list(d$Y), nrow(d), K = 1,
                        pi = list(d$p), res.lasso = FALSE, loss = "l2")
  reference <- as.numeric(as.matrix(predict(ref, test$x, K = 1)$treatment[[1]]))
  stopifnot(length(reference) == nrow(test$data), all(reference %in% c(-1, 1)))
  rules <- cbind(rules, DTRlearn2 = reference)
  data.frame(seed, allocation, method = colnames(rules),
             accuracy = colMeans(rules == sign(test$tau)),
             regret = colMeans(abs(test$tau) - rules * test$tau),
             agreement = colMeans(rules == reference), row.names = NULL)
}
results <- do.call(rbind, lapply(c(.5, .7), function(p)
  do.call(rbind, lapply(101:300, run, allocation = p))))
stopifnot(nrow(results) == 200L * 2L * 5L,
          all(is.finite(as.matrix(results[c("accuracy", "regret", "agreement")]))))
print(packageVersion("DTRlearn2"))
print(aggregate(cbind(accuracy, regret, agreement) ~ allocation + method, results, mean))
write.csv(results, "tools/single-results.csv", row.names = FALSE)
