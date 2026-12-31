# Standalone check using DTRlearn2 only. No IntegrativeITR installation needed.
# Keep the cost fixed so tuning cannot explain a change in the fitted rule.
print(vapply(c("DTRlearn2", "WeightSVM", "kernlab"),
             function(x) as.character(packageVersion(x)), character(1)))
set.seed(101)
n <- 110L
draw <- function(n) matrix(runif(4*n, -1, 1), n, 4)
H <- draw(n)
A <- ifelse(runif(n) < .5, 1, -1)
Y <- 4 + H[,3] + A*(H[,1] - .5*H[,2]) + runif(n, -1, 1)
test <- draw(1000)
label <- A * sign(residuals(lm(Y ~ H)))
original <- seq_len(n)
swapped <- original
j <- which(label != label[1])[1]
swapped[c(1,j)] <- c(j,1)

decisions <- function(i, solver) {
  set.seed(99)
  ref <- DTRlearn2::owl(H = H[i,], AA = A[i], RR = Y[i], n = n, K = 1,
                        pi = rep(.5, n), res.lasso = FALSE, loss = "hinge",
                        kernel = "linear", c = 4, solver = solver)
  result <- predict(ref, H = test, K = 1)
  as.numeric(result$treatment[[1]])
}
for (solver in c("svm", "ipop")) {
  a <- decisions(original, solver)
  b <- decisions(swapped, solver)
  stopifnot(length(a) == nrow(test), length(b) == nrow(test),
            all(c(a, b) %in% c(-1, 1)))
  cat(solver, "gave the same recommendation on", sum(a == b),
      "of", length(a), "profiles after swapping two training rows.\n")
}
