# IntegrativeITR

IntegrativeITR learns an individualized treatment rule (ITR) for each
of two randomized trials that share a treatment. You can also analyze
a single trial with `fit_single_itr()` using separate learning (SepL),
outcome weighted learning (OWL), residual weighted learning (RWL),
augmented outcome weighted learning (AOL) or single-stage Q-learning.

## Try two simulated trials

Study 1 compares A with B and Study 2 compares B with C. Each trial
randomizes 100 patients equally between its two treatments. We chose
a pair of trials where both sharing steps help (seed 1249). We evaluate
the rules on 100,000 new patients per trial. The [validation report](https://yuanbian.netlify.app/integrativeitr/VALIDATION.html#how-representative-is-the-worked-example)
compares this example with the averages across 200 pairs.

In both samples we draw ten independent uniform inputs from −1 to 1
and set `X3 = 0.8 * U3 + 0.2 * X1`, where `U3` is the third draw.
Higher outcomes are better.

```r
library(IntegrativeITR)

make_pair <- function(n, seed) {
  d <- simulate_itr(n, rho = 0.9, seed = seed, distribution = "uniform")
  names(d) <- c("study1", "study2")
  d$study1$A <- ifelse(d$study1$A == 1, "B", "A")
  d$study2$A <- ifelse(d$study2$A == 1, "B", "C")
  d
}
train <- make_pair(c(100, 100), seed = 1249)
test <- make_pair(100000, seed = 103001)
model <- Y ~ X1 + X2 + X3 + X4 + X5 + X6 + X7 + X8 + X9 + X10
fit <- fit_itr(train, formula = model, shared_treatment = "B", seed = 1249)
penalties <- summary(fit)[c("study", "method", "parameter", "selected")]
penalties$selected <- sprintf("%.3f", penalties$selected)
print(penalties, row.names = FALSE)
patients <- test$study1[1:6, paste0("X", 1:10)]
predict(fit, patients, study = "study1")
```

The output shows the penalties each study selected. For a prediction,
supply the patient’s baseline covariates and specify the study.
Study 1’s rule chooses A or B. Study 2’s rule chooses B or C.

**Separate learning (SepL)** uses Study 1’s own data. **Simple
integrative learning (IntLS)** also uses Study 2’s fitted SepL rule.
**Full integrative learning (IntLF)** also uses individual-level data
from Study 2 to compare both rules on each patient’s baseline
covariates. To fit both rules, `fit_itr()` needs the covariates,
treatment assignments and outcomes from both trials. If Study 2 can
share only its fitted linear rule, use IntLS with `donor`.

## Compare decisions about B

```r
x <- lapply(test, function(d) d[paste0("X", 1:10)])
a <- agreement_itr(fit, x)
a$agreement <- sprintf("%.1f%%", 100 * a$agreement)
a[c("study", "method", "agreement")]
```

Each comparison uses the same patient profiles and holds the other
study’s rule at SepL. When one rule recommends A and the other recommends
C, both agree about avoiding B. To learn whether sharing improves
outcomes, we need an independent evaluation sample.

## Measure what sharing adds

```r
g <- gain_itr(fit, test, reference = "all")
g$changes <- round(g$n * g$changed)
estimates <- c("gain", "gain_lower", "gain_upper")
g[estimates] <- lapply(g[estimates], function(x) sprintf("%.3f", x))
g[c("study", "method", "reference", "changes", estimates, "status")]
if (interactive()) plot_itr(fit, "gain", newdata = test, reference = "all")
```

A positive gain favors the first rule in the comparison. All three
comparisons use the same independent participants within a trial.

| Comparison | What it measures |
|---|---|
| IntLS minus SepL | Gain from adding the other trial's fitted rule to separate learning |
| IntLF minus IntLS | Additional gain from using individual-level covariates from the other trial |
| IntLF minus SepL | Overall gain relative to learning separately |

Compared with SepL, IntLF increased estimated value by **0.036** in
Study 1 and **0.174** in Study 2. The additional gain from IntLF over
IntLS was 0.035 in Study 1 and 0.089 in Study 2. The
interval for IntLS versus SepL in Study 1 includes zero. See
`vignette("borrowing", package = "IntegrativeITR")` for averages
across all 200 pairs.

The default intervals account for six planned comparisons and treat
the fitted rules as fixed. Keep the evaluation sample independent of
training, tuning and selection. Simulation results alone cannot establish
clinical benefit.

## Use your own data

Use one row per participant in each study. Harmonize arm
labels, baseline covariates, units and outcome direction. Specify
baseline covariates explicitly to exclude identifiers and information
collected after treatment assignment. For unequal randomization, supply the
probability of the arm each participant received. For example, if
Study 1 allocated 60% to B, use 0.60 for B and 0.40 for A. See
`?observed_probability` and `?fit_itr`.

For observational studies, estimate treatment probabilities separately
in each study and check overlap. See
`vignette("assignment", package = "IntegrativeITR")` for a worked
example and the assumptions needed for causal interpretation.

## Choose a loss

`fit_itr()` uses the Huberized hinge loss (`"huber"`) by default.
Other choices are `"hinge"`, `"squared_hinge"`, `"l2"`, `"logit"`,
`"exponential"`, `"dwd"`, `"ramp"` and `"smooth_ramp"`. With a linear
rule, `"logit.lasso"` and `"l2.lasso"` add lasso regularization.
For Q-learning, omit `loss`. Use `?itr_loss` for definitions and
`vignette("tuning", package = "IntegrativeITR")` to compare the curves.

## Find the next step

You can also [read all six tutorials online](https://yuanbian.netlify.app/integrativeitr/articles/index.html).

- Use `?cv_itr` to compare prespecified procedures within each trial.
- Use `?export_itr` to exchange a fitted linear rule when permitted.
- Use `?fit_single_itr` to analyze one trial with SepL, OWL, RWL, AOL or Q-learning.
- Run `vignette("single-trial", package = "IntegrativeITR")` to compare
  these five methods and predict a treatment for new patients.
- Run `vignette("borrowing", package = "IntegrativeITR")` to fit rules for two trials.
- Run `vignette("evaluation", package = "IntegrativeITR")` to evaluate and validate rules.
- Run `vignette("related", package = "IntegrativeITR")` for worked examples
  using `fit_gao_itr()` for secondary outcomes and `fit_qiu_itr()` for trials
  with different sets of covariates.
- Run `file.show(system.file("TUTORIALS.md", package = "IntegrativeITR"))`
  for additional examples installed with the package.

## Citation

If you use IntegrativeITR in your research, please cite the methods paper and the R package.

Bian, Y., Zeng, D., Yang, H.-J., Williams, L. M., & Wang, Y. (2026).
[Integrative learning of individualized treatment rules from multiple studies with partially overlapping treatments](https://doi.org/10.1093/biomtc/ujag083).
*Biometrics, 82*(2), ujag083.

Bian, Y., Zeng, D., & Wang, Y. (2026). *IntegrativeITR: Integrative learning of individualized treatment rules across trials*. R package version 0.1.0.

```r
citation("IntegrativeITR")
```
