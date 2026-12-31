# Gao, Wang & Zeng (2024), Fusing Individualized Treatment Rules Using
# Secondary Outcomes, equation (3). https://pmc.ncbi.nlm.nih.gov/articles/PMC11450767/
# Linear FITR-IntL with fixed penalties. Run with Rscript --vanilla gao.R.
# Synthetic trial. Both secondary scores are known functions chosen before
# fitting. For estimated secondary rules, train them on independent data.
set.seed(417)
profiles <- function(n) cbind(x1 = runif(n, -1, 1), x2 = runif(n, -1, 1))
effect <- function(x) x[, 1] - 0.5 * x[, 2]
rules <- function(x) cbind(first = x[, 1] - x[, 2], second = x[, 1] + 0.2 * x[, 2])
X <- profiles(200)
A <- ifelse(runif(nrow(X)) < 0.7, 1, -1)
p <- ifelse(A == 1, 0.7, 0.3)
Y <- X[, 2] + A * effect(X) + rnorm(nrow(X))
test <- profiles(2000)

# In this simulation the conditional mean under a recommended arm d is
# x2 + d * effect(x). A zero decision score selects -1 in this example.
comparison <- do.call(rbind, lapply(c(0, 0.5), function(mu) {
  fit <- IntegrativeITR::fit_gao_itr(
    data.frame(X, A, Y, p), c("x1", "x2"), secondary = rules(X),
    omega = c(first = 1, second = 0.5), mu = mu, lambda = 0.05
  )
  d <- predict(fit, as.data.frame(test), type = "rule")
  agreement <- unname(colMeans(d == sign(rules(test))))
  data.frame(mu, primary_value = mean(test[, 2] + d * effect(test)),
             agree_1 = agreement[1], agree_2 = agreement[2])
}))
print(comparison)
