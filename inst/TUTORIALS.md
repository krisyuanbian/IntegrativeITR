# IntegrativeITR tutorials

Read the [six tutorials online](https://yuanbian.netlify.app/integrativeitr/articles/index.html) or run
`vignette(package = "IntegrativeITR")` to see the installed guides.
To open one, use its name in `vignette("borrowing", package = "IntegrativeITR")`.

| Name | Guide |
|---|---|
| `borrowing` | Two trials with a shared treatment |
| `assignment` | Treatment probabilities and propensity scores |
| `tuning` | Loss functions, penalties and starting values |
| `evaluation` | Evaluate and validate treatment rules |
| `related` | Integrative learning with secondary outcomes or different sets of covariates |
| `single-trial` | Learning individualized treatment rules from a single trial |

The following example runs even if you installed the package without
the guides.

## Comparing trial-specific rules

In these simulated trials, Study 1 compares treatments A and B and
Study 2 compares B and C. Both trials assign patients to their two
treatments with equal probability. We’ll compare the rules learned
from each trial alone with those learned by sharing information.

**Separate learning (SepL)** uses only the trial’s own data. **Simple
integrative learning (IntLS)** also uses the other trial’s fitted
SepL rule. **Full integrative learning (IntLF)** uses individual-level
data from that trial to compare the rules on each participant’s
baseline covariates.

## Prepare separate training and evaluation samples

By default, `simulate_itr()` draws independent uniform inputs from −1 to 1
and sets `X3 = 0.8 * U3 + 0.2 * X1`, where `U3` is the third draw. The training and evaluation samples below
use the same distribution and different seeds.

```r
library(IntegrativeITR)

two_trials <- function(n, seed) {
  trials <- simulate_itr(n, p = 5, rho = 0.8, seed = seed)
  names(trials) <- c("study1", "study2")
  for (j in 1:2) {
    trials[[j]]$arm <- ifelse(trials[[j]]$A == 1, "B", c("A", "C")[j])
    trials[[j]]$A <- NULL
  }
  trials
}

train <- two_trials(c(120, 180), seed = 233)
test <- two_trials(c(100000, 100000), seed = 981)
fit <- fit_itr(train, outcome = "Y", treatment = "arm",
               shared_treatment = "B", covariates = paste0("X", 1:5),
               folds = 3, seed = 220)
summary(fit)
```

For real studies, harmonize measures across trials before borrowing.
Learn any imputation, screening or scaling from training data alone.
Repeat data-dependent preprocessing within each outer split. The fitting
routine assumes that covariate definitions are already fixed.

## Compare recommendations for the same profiles

```r
profiles <- test$study1[1:6, paste0("X", 1:5)]
data.frame(
  study1_separate = predict(fit, profiles, "study1", method = "SepL"),
  study1_joint = predict(fit, profiles, "study1"),
  study2_joint = predict(fit, profiles, "study2")
)
coef(fit, method = "SepL")
coef(fit, method = "IntLF")
plot(fit, head(test$study2, 400), study = "study2")
```

Study 1 can recommend A or B. Study 2 can recommend B or C. If sharing
changes a recommendation, the next question is whether the change
helps patients. We use independent outcomes to estimate that benefit.

## Evaluate all three methods

```r
show_results <- function(x) {
  numeric_cols <- vapply(x, is.numeric, logical(1))
  x[numeric_cols] <- round(x[numeric_cols], 3)
  print(x, row.names = FALSE)
}
results <- evaluate_itr(fit, test)
show_results(results)
```

- **value** estimates mean reward under the rule, using normalized inverse probability weights on observed matches.
- **opposite** uses observations that received the opposite treatment, with their own normalization.
- **benefit** subtracts the opposite rule's value from the fitted rule's value.
- **shared_rate** is the fraction assigned to B by the rule.
- **changed_from_SepL** measures how often the fitted rule disagrees with the separate rule within the same trial.

A high value on the folds used to tune a penalty can be optimistic. Use
the independent results above to compare methods. When a group is empty,
its mean is undefined and the corresponding entry is missing.

## Inspect tuning and stability

```r
stage <- fit$models$study1$IntLF
data.frame(kappa2 = stage$grid, mean_value = round(colMeans(stage$fold_values), 3))

boot <- bootstrap_itr(fit, train, B = 200, seed = 91)
boot$successful
boot$se
table(boot$errors, useNA = "ifany")
head(boot$oob)
```

Every bootstrap draw refits both trials. Duplicate copies of a row stay
in the same validation fold. The out-of-bag estimates can be noisy when
few participants remain. Inspect failed draws before interpreting the results.

## Reproduce a particular fit

Use the same folds, candidate order, row order and covariate coding. In
the example above the seed reproduces the split. You can also pass the
saved fold labels directly.

```r
again <- fit_itr(train, treatment = "arm", shared_treatment = "B",
                 covariates = paste0("X", 1:5), folds = fit$folds)
stopifnot(isTRUE(all.equal(coef(fit), coef(again))))
```

For fixed penalties, specify one number for each stage. The value of
`kappa2` defaults to the vector supplied as `kappa`. To disable both forms
of borrowing, set both to zero or stop at SepL.

## Inspect the loss before choosing it

The weighted classification margin combines the trial's signed treatment,
the sign of its adjusted residual and the fitted decision score.
IntLF also applies the loss to the product of the two trial scores on
individual-level data from the other study. Only the slope penalty changes between
`logit` and `logit.lasso`, or between `l2` and `l2.lasso`.

```r
margin <- c(-1, 0, 1, 2)
shapes <- c("huber", "hinge", "squared_hinge", "l2", "logit",
            "exponential", "dwd", "ramp", "smooth_ramp")
losses <- sapply(shapes, function(m) itr_loss(margin, m))
round(cbind(margin, losses), 3)
```

Squared hinge and squared loss agree through a margin of 1. Beyond
1, squared hinge stays at zero and squared loss starts to rise again.
Both ramp losses cap the penalty for large errors. Only the linear
ramp uses `ramp_width`. Open the tuning vignette to plot the nine curves.

## Compare sparse and nonlinear rules

Use the same rows and fold labels for each candidate. Each trial selects
its own penalties. This comparison requests enhanced mode so each training
split uses its own median pairwise distance. The donor's score is always
evaluated with its own centers and bandwidth.

```r
a <- simulate_itr(c(100, 120), p = 5, seed = 27, scenario = "nonlinear")
b <- simulate_itr(100000, p = 5, seed = 29, scenario = "nonlinear")
original <- fit_itr(a)
sparse <- fit_itr(a, loss = "logit", alpha = 0.7, folds = original$folds)
nonlinear <- fit_itr(a, kernel = "rbf", folds = original$folds, protocol = "enhanced")
fits <- list(original = original, sparse = sparse, nonlinear = nonlinear)
show_results(compare_itr(fits, b))
coef(sparse)
nonlinear$bandwidth
plot(nonlinear, head(b$study2, 400), study = "study2")
```

Keep the reference model first. Compare held-out values in the original
outcome units. Different losses have different objective scales, and
a smaller training objective across losses is not evidence of a better rule.
The Gaussian method builds a dense matrix for each training split.
Use a linear fit for an inexpensive baseline and avoid including record
identifiers or post-treatment variables among the covariates.

## Check how often a recommendation changes

```r
profiles <- lapply(b, function(study) study[1:5, paste0("X", 1:5)])
stability <- bootstrap_itr(sparse, a, B = 200, profiles = profiles, seed = 58)
stability$stability$study1
```

Each row corresponds to one fixed profile. A shared frequency near one
half indicates sensitivity to resampling. The frequency measures how often
the fitted rule selects the common treatment. It does not estimate
response probability or individual benefit. For Gaussian rules, use the same patients
to compare scores across bootstrap samples because the kernel centers vary.
