# Compare two sites sharing linear summaries with a joint IntLS fit.
# In a real exchange each site retains its own original trial records.
library(IntegrativeITR)
train <- simulate_itr(c(120, 180), p = 5, seed = 233)
test <- simulate_itr(c(600, 600), p = 5, seed = 981)
names(train) <- names(test) <- c("North", "South")
for (i in 1:2) {
  other_arm <- c("A", "C")[i]
  train[[i]]$A <- ifelse(train[[i]]$A == 1, "B", other_arm)
  test[[i]]$A <- ifelse(test[[i]]$A == 1, "B", other_arm)
}

# Each site uses its own randomization-stratified folds. The exported
# summary carries the covariate coding, centering and scale for that site.
separate <- lapply(seq_along(train), function(i)
  fit_itr(train[i], method = "SepL", shared_treatment = "B",
          standardize = TRUE, seed = 220 + i))
rules <- lapply(separate, export_itr)

# Both sites agree on the shared arm, units and invented test profiles.
# The sender computes reference scores. The receiver checks these against
# the exported rule before using it. No trial records or fitted models are
# needed for the receiving site's check.
probe <- data.frame(X1 = c(-1, 0, 1), X2 = c(0, 1, -1), X3 = c(1, 0, 0),
                    X4 = c(0, -1, 0), X5 = c(0, 0, 1))
expected <- lapply(separate, predict, newdata = probe, method = "SepL", type = "score")
for (j in seq_along(rules)) {
  received <- predict(rules[[j]], probe)
  stopifnot(identical(rules[[j]]$shared, "B"), max(abs(received - expected[[j]])) < 1e-9)
}

# Each target reuses its own local folds. Matching the trial-specific
# folds matters when comparing local fits with the central calculation.
folds <- lapply(separate, function(x) x$folds[[1L]])
names(folds) <- names(train)
local_fits <- lapply(seq_along(train), function(i)
  fit_itr(train[i], donor = rules[[3 - i]], shared_treatment = "B",
          standardize = TRUE, folds = folds[i]))
names(local_fits) <- names(train)
print(gain_itr(local_fits, test)[c("study", "method", "value", "gain", "status")])

# With synthetic data we can also fit centrally and check the match.
joint <- fit_itr(train, method = "IntLS", shared_treatment = "B",
                 standardize = TRUE, folds = folds)
for (nm in names(train)) {
  for (stage in c("SepL", "IntLS")) {
    local_scores <- predict(local_fits[[nm]], test[[nm]], type = "score", method = stage)
    joint_scores <- predict(joint, test[[nm]], study = nm, type = "score", method = stage)
    stopifnot(max(abs(local_scores - joint_scores)) < 1e-9,
              identical(local_scores > 0, joint_scores > 0))
  }
}

# Compare aggregate counts computed at each site with the joint result.
central <- agreement_itr(joint, test)
for (nm in names(local_fits)) {
  site <- agreement_itr(local_fits[[nm]], test[[nm]])
  expected <- central[central$study == nm, ]
  rownames(expected) <- NULL
  stopifnot(identical(site, expected))
}
