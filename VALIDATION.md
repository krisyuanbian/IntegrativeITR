# Validation of IntegrativeITR

[Two trials](#linear-simulation) · [Related integrative methods](#related-integrative-methods) · [Biometrics reproduction](#biometrics-reproduction) · [Single-trial benchmarks](#benchmark-against-other-learning-procedures) · [DTRlearn2](#dtrlearn2-comparison) · [Optimization](OPTIMIZATION.md)

## Linear simulation

In both training and testing, we draw ten independent inputs `U1`
through `U10` uniformly from −1 to 1. We use each draw directly
except for the third covariate, which we set to
**`X3 = 0.8 * U3 + 0.2 * U1`**. This makes `X3` correlated with `X1`.
It stays between −1 and 1 and is more concentrated near zero than
a uniform draw.

We use the treatment contrasts, sample sizes and fitting procedure
from [Bian et al. (2026)](https://doi.org/10.1093/biomtc/ujag083).
The [original simulation](#biometrics-reproduction) uses a different
covariate distribution. We report its replication separately below.

### Mean value

The homepage starts with 100 patients in Study 1 (A or B) and 200
in Study 2 (B or C). We simulated 200 pairs with similar treatment
effects (ρ = 0.9). For each pair, we evaluated the fitted rules on
100,000 independent test participants per trial. The table shows
the expected outcome under each rule in Study 1, averaged over pairs.

| Method | Mean value | Mean gain vs. SepL |
|:--|--:|--:|
| Separate learning (SepL) | 2.360 | Reference |
| Simple integrative learning (IntLS) | 2.371 | +0.011 |
| Full integrative learning (IntLF) | 2.377 | +0.017 |

We evaluated all three rules on the same test patients. In Study 1,
mean value increased from SepL to IntLS to IntLF. This order held in
61 of the 200 pairs. IntLF improved on SepL in 152 pairs, tied in 19
and did worse in 29.

IntLF gained 0.005 over IntLS on average in Study 1. In Study 2,
the estimated gain of 0.0002 was smaller than its Monte Carlo standard
error of 0.0004. The simulation gives little evidence of an additional
gain in Study 2.

### Error relative to the optimal rule

The root mean square error (RMSE) measures how far the fitted rule’s
value falls short of the optimal value across the 200 pairs. Lower
RMSE is better. Study 1 has 100 patients throughout.

| Trial evaluated | Study 2 size | ρ | SepL | IntLS | IntLF |
|:--|--:|--:|--:|--:|--:|
| Study 1 | 200 | 0.9 | 0.081 | 0.065 | 0.058 |
| Study 1 | 200 | 0.7 | 0.081 | 0.070 | 0.065 |
| Study 1 | 200 | 0.5 | 0.081 | 0.082 | 0.080 |
| Study 1 | 300 | 0.9 | 0.081 | 0.066 | 0.059 |
| Study 1 | 100 | 0.9 | 0.081 | 0.068 | 0.064 |
| Study 2 | 100 | 0.9 | 0.088 | 0.071 | 0.063 |
| Study 1 | 100 | 0.3 | 0.081 | 0.100 | 0.106 |
| Study 2 | 100 | 0.3 | 0.121 | 0.110 | 0.106 |

At the homepage settings, IntLS reduced RMSE in Study 1 by **19.3%**
and IntLF by **28.0%** relative to SepL. In Study 2, the corresponding reductions were
6.5% and 8.3%. When Study 2 enrolled 300 patients instead, sharing
still helped Study 1 but increased RMSE in Study 2 by 2.5% for IntLS
and 4.6% for IntLF.

When treatment effects differed more, sharing could help one trial
and hurt the other. The table gives the mean gain over SepL.

| Trial evaluated | Study 2 size | ρ | IntLS gain | IntLF gain |
|:--|--:|--:|--:|--:|
| Study 1 | 200 | 0.5 | −0.003 | −0.001 |
| Study 1 | 100 | 0.3 | −0.015 | −0.019 |
| Study 2 | 100 | 0.3 | +0.006 | +0.008 |

### How representative is the worked example?

The fitting and evaluation tutorials use **100 patients per trial**
and ρ = 0.9. Across 200 pairs, the mean gain from IntLF over IntLS
was 0.004 in Study 1 and 0.006 in Study 2.

We deliberately chose a favorable example (seed 1249) using the
known conditional mean outcomes on independent test patients. Both
trials gained at least 0.001 in value at each step from SepL to IntLS
to IntLF. The evaluation tutorial then estimated value from observed
outcomes in a fresh randomized sample (seed 103001). The gains for
Study 2 were much larger than the average across all 200 pairs.

| Gain over SepL | Study 1 IntLS | Study 1 IntLF | Study 2 IntLS | Study 2 IntLF |
|:--|--:|--:|--:|--:|
| Mean over all 200 pairs | +0.008 | +0.012 | +0.015 | +0.021 |
| Seed 1249, known expected outcomes | +0.003 | +0.038 | +0.084 | +0.177 |
| Seed 1249, fresh sample estimates | +0.001 | +0.036 | +0.084 | +0.174 |
| Seed 1248, known expected outcomes | −0.030 | −0.026 | +0.004 | +0.025 |

Seed 1248 was the first pair for which both studies selected positive
weights for both sharing steps using training data alone. Sharing
reduced value in Study 1 even though it improved value in Study 2.
Use the averages across all 200 pairs to judge performance.

### Reproduce the results

The [simulation script](replication/compare-methods.R) uses the original
seeds 1235 through 1434 and three-fold tuning. It evaluates all rules
on the same participants within each trial without drawing test outcomes.
The difference between optimal and fitted value is the sum of the absolute
treatment contrasts for participants who would receive the inferior
treatment, divided by the test sample size. We square each replicate’s
gap, average the 200 squares and take the square root.

```sh
Rscript --vanilla replication/compare-methods.R losses.csv
Rscript --vanilla tools/summarize-linear.R losses.csv results.csv
```

To reproduce the first table in R, pair the methods by seed.

```r
results <- read.csv("losses.csv")
d <- subset(results, trial == 1 & n2 == 200 & rho == 0.9)
v <- unclass(xtabs(value ~ seed + method, d))
gain <- v[, c("IntLS", "IntLF")] - v[, "SepL"]
colMeans(v[, c("SepL", "IntLS", "IntLF")])
colMeans(gain)
```

The worked example uses the first seed that meets the gain criterion
in both trials.

```r
equal <- subset(results, n2 == 100 & rho == 0.9)
v <- unclass(xtabs(value ~ seed + trial + method, equal))
steps <- cbind(v[, , "IntLS"] - v[, , "SepL"],
               v[, , "IntLF"] - v[, , "IntLS"])
rownames(steps)[apply(steps >= 0.001, 1, all)]
```

Compare `results.csv` with [all 20 trial comparisons](inst/extdata/uniform-linear.csv).
The [summary script](tools/summarize-linear.R) checks the design,
seed and method for each of the 12,000 rows. The three method columns
give RMSE and the `value_` columns give mean value.

## Related integrative methods

The [tutorial](vignettes/related.Rmd) illustrates how to fit a rule
when studies differ in their outcomes or the covariates they measure.
The comparisons below use simulated patients. Repeating the clinical
analyses would require participant records from EMBARC for Gao’s study
and from EMBARC and HEAL for Qiu’s. The [EMBARC data archive](https://doi.org/10.15154/e99n-np66)
requires an application. We could not locate public participant data
for [HEAL](https://clinicaltrials.gov/study/NCT01179568). The source
repository includes the simulation scripts. The package includes the
simulation summaries and no participant records from either trial.

### Secondary outcomes

Does encouraging agreement with a secondary rule improve the primary
outcome? We compared linear FITR-IntL with a rule fitted to the primary
outcome alone (SepL) using the design of
[Gao, Wang and Zeng (2024), Table A.3](https://arxiv.org/html/2402.08828v3#as1_A1.T3).
Here SepL is the Gao fit with `mu = 0`. Both fits use logistic loss
and a penalized intercept. This comparison covers FITR-IntL only.

In each of 200 repetitions, we simulated both outcomes for 200 patients
randomized equally to the two treatments. We trained the secondary rule
on an independent sample of 800 patients. We held the
patients and errors fixed across seven settings. Increasing ρ from 0.4
to 1 changed the coefficient of X2 in the secondary treatment effect
and made the two optimal rules agree more often.

We followed the authors’ [Python code](https://github.com/DqGao/Fused-Individualized-Treatment-Rule/blob/main/Code/FITRLinear.py)
for the data generation and tuning steps. The authors’ code runs 400 repetitions.
We used 200 to match the other comparisons in this package. To use
the authors’ repetition count, pass `400` as the second argument to
`replication/gao.R`. The code and the article differ in several details.

* The code uses `X3 = 0.8 * U3 + 0.2 * U1` with ten independent uniform
  draws on [−1, 1]. Each outcome error has variance 0.5 and their
  covariance is 0.2. Appendix A.2 uses `0.8 * U3 + U1`, variance 0.2 and
  covariance 0.1.
* Four-fold cross-validation selects each ridge penalty using normalized
  inverse probability weighted value. The Python function `cv_lam` indexes
  both samples by the primary trial size. We therefore tune the secondary
  penalty on the first 200 records and refit on all 800.
* We regress each outcome on the primary trial’s baseline covariates
  and use the correlation of the residuals to weight the secondary rule.
  We hold that correlation and the primary penalty fixed while selecting
  the sharing weight `mu` on a new four-fold split.
* We evaluate the optimal, separate and fused rules on three independent
  samples of 100,000 patients each. Sampling variation can make a fitted
  rule appear better than the optimum. Following the Python calculation,
  we set negative gaps to zero before computing value RMSE.

| ρ | Change in RMSE with FITR-IntL vs. SepL | Change in Table A.3 |
|:--|--:|--:|
| 0.9 | −30.5% | −32.1% |
| 0.7 | −22.8% | −23.0% |
| 0.4 | +19.4% | +8.6% |

At ρ = 0.9 the reduction in error corresponded to a gain of 0.010 in
mean primary outcome. At ρ = 0.4 the fitted rule agreed more often
with the optimal secondary rule but lost value on the primary outcome.
To assess the secondary outcome itself, measure it in the test sample.

The R implementation uses a different random number stream, optimizer
initialization and stopping tolerances. On one fixed 200-patient sample
we checked 36 penalty combinations against an independent solution of
the authors’ objective. The largest absolute difference in objective
value was 9.1 × 10⁻¹³. All 7,200 treatment recommendations agreed.
We also recalculated the [14 summary rows](inst/extdata/gao-comparison.csv)
from the 2,800 individual results.

### Different sets of covariates

Can a trial learn from a second trial that measured more covariates?
We adapted the simulation in
[Qiu, Zeng and Wang (2024)](https://doi.org/10.1007/978-3-031-50690-1_8)
and studied both directions of sharing. In each of 200 repetitions, we simulated
two randomized trials of 200 patients. One measured six covariates and
the other measured the first four. Both trials drew patients from the
same four subgroups in different proportions.

We used the outcome model in equation (5) and the four test populations
on page 213. We retained the constant 1 in the equation. Adding this
constant raises every rule’s value by one unit and leaves the benefit
and gain unchanged. For the fourth subgroup, the first three covariates had
mean −0.5, as in the [2018 ABLO example](https://doi.org/10.1111/biom.12773).
The chapter gives +0.5 on page 212. When learning a rule based on four covariates,
we applied the rule based on six covariates to 200 additional independent patients
from the donor population. We used their covariates, treatment and
assignment probability. Their outcomes played no part in fitting.

We compared separate learning with equal weighting of donor recommendations
(Int-Equal) and weighting by their estimated benefit (Int-Ben). We used
linear least squares for the baseline in place of the bagged trees in
the 2018 example. We fixed the ramp width at 1 and the slope penalty at
0.005. Five-fold cross-validation selected the sharing weight from
0, 0.25, 0.5, 1 and 2 using the observed outcomes in the target trial.
Zero allows the trial to learn its rule separately.

Each test population included 100,000 new patients per repetition. We
used the simulated mean outcome under each treatment to measure value,
benefit and accuracy. The optimal treatment for the accuracy comparison
uses the patient’s underlying subgroup and all covariates. Fitted rules
use only the covariates available in the target trial.

In the population with equally common subgroups, Int-Ben increased
mean value from 1.442 to 1.470 with four covariates and from 1.458 to
1.472 with six. The [full results](inst/extdata/qiu-comparison.csv)
include all four populations and both directions of sharing.

We checked the objectives in both directions against equations (3)
and (4), including the sample sizes used to weight the additional
records. We also refit the candidate rules fold by fold to verify
the selected weight. A second run reproduced all 24 rows.

### Run the simulations

Install IntegrativeITR and run the [Gao script](replication/gao.R)
and the [Qiu script](replication/qiu.R) from the package source directory.
The final argument to the Gao script saves the results for each
repetition. The final argument to the Qiu script sets the worker count.

```sh
Rscript --vanilla replication/gao.R gao-comparison.csv 200 gao-runs.csv
Rscript --vanilla replication/qiu.R qiu-comparison.csv 200 1
```

## Checks for version 0.1.0

The direct comparisons below were repeated with the 0.1.0 source build.
The release follows the original simulation and application protocols. The additional checks concern
how estimates are interpreted and how rules travel between sites.

* The [two-site example](replication/summary-sharing.R) verifies exported
  scores on simulated patient profiles. For the same trial folds, target-only and
  joint calculations have matching SepL and IntLS scores and agreement counts.
* The [quickstart](replication/quickstart.R) repeats the 100-patient
  worked example in each trial. In Study 2, agreement about B with
  Study 1’s fitted SepL rule rose from 71.6% under SepL to 85.4%
  under IntLF. The estimated gain was 0.174 (adjusted interval 0.161
  to 0.187). Agreement alone cannot establish that patients benefit.
* Use independent participants to evaluate a rule. For ordinary fits,
  `borrowing_itr()`, `compare_itr()` and the default `evaluate_itr()`
  accept training data and can give optimistic estimates. `gain_itr()`
  and `evaluate_itr()` with intervals reject recognizable copies of
  entire training cohorts even after row reordering. Check for partial
  overlap yourself. Bootstrap resampling requires the original row order.
* The [optimization audit](OPTIMIZATION.md) independently bounds the
  fixed-stage objectives and separates extra optimization from retuning.
  Bootstrap and nested validation report how often fits hit their limits.

## Biometrics reproduction

These checks reproduce the original study separately from the
example above. In the original linear code, training
covariates start as independent standard normal draws and test
covariates as uniform draws between −1 and 1. In **both** samples the
code then replaces `X3` with `0.8 * X3 + 0.2 * X1`. Sections 4.1 and
4.2 of the [paper](https://doi.org/10.1093/biomtc/ujag083) describe
the training design and test sample size without specifying a separate
test distribution.

Run the following commands to check the original design. The `--published`
option preserves its data generation and benchmark checks. The output
matches the [archived summary](inst/extdata/biometrics-linear.csv),
including all 54 Figure 1 RMSEs, 24 Web Table C.1 entries and 12
Section 4.2 RMSEs at the reported precision.

```sh
Rscript --vanilla replication/compare-methods.R --published original.csv
Rscript --vanilla tools/summarize-linear.R original.csv original-summary.csv
```

The package uses separate scripts to check the published estimators
against the submitted functions. These comparisons use synthetic trials.
For the application settings, pass `protocol = "application"`.

| Check | Result |
|---|---|
| 200 linear pairs, 100 participants per trial | All 1,200 penalty choices and 1,200,000 decisions agreed. Maximum coefficient difference was zero. |
| 100 synthetic pairs with application settings and unequal randomization | All 600 penalty choices and 600,000 decisions agreed. Maximum coefficient difference was zero. |
| Five Gaussian pairs with fixed penalties | 30,000 of 30,000 decisions agreed. The largest absolute objective difference at common coefficients was 2.22 × 10⁻¹⁶. |
| Five Gaussian pairs with tuned penalties | All 30 penalty choices and 30,000 decisions agreed. |

Each decision count includes three stages on 1,000 independent profiles
per trial and replicate. The application comparison uses samples of
160 and 200 participants with 65% and 40% allocation to the shared arm.
It checks the stage-specific folds and grids on synthetic inputs.

### Web Table C.1

[Run the replication](replication/biometrics.R) for the linear setting
with ρ = 0.9 and 100 participants per study. We use the original training design and 100,000 test profiles per trial.
These summaries of value minus optimal value across 200 training pairs
match the six reference rows to three decimals.

| Trial | Method | Mean bias | SD | 2.5% | 97.5% |
|---|---|---:|---:|---:|---:|
| 1 | SepL | −0.112 | 0.087 | −0.360 | −0.022 |
| 1 | IntLS | −0.095 | 0.067 | −0.281 | −0.022 |
| 1 | IntLF | −0.092 | 0.064 | −0.266 | −0.020 |
| 2 | SepL | −0.188 | 0.131 | −0.490 | −0.038 |
| 2 | IntLS | −0.154 | 0.110 | −0.402 | −0.031 |
| 2 | IntLF | −0.142 | 0.102 | −0.399 | −0.028 |

### Gaussian simulation and convergence

For SK1-1, 200 replications at τ = 2.3 and 100 participants per trial
gave mean SepL loss in value (SD) of **0.374 (0.187)** and
**0.526 (0.208)**. Both matched the reference to three decimals.
The submitted 100-iteration limit was reached in 3,879 of 6,400
Gaussian SepL optimizations, including cross-validation. Agreement with
the submitted results does not establish convergence. See the
[optimizer comparison](OPTIMIZATION.md) and [sensitivity script](replication/convergence.R).

## Confidence interval coverage

How often does a nominal 95% confidence interval contain the true value
or benefit? For each allocation, we evaluated a fixed Q-learning rule on
1,000 independent samples of 500 participants. The covariate X takes
values −1 and +1 with equal probability. The outcome is 0.5 X + A X
plus standard normal noise, where A denotes the assigned treatment.
We can calculate the true value exactly by averaging the expected outcome
under the rule over both values of X. With 1,000 samples, the Monte Carlo
standard error at 95% coverage is about 0.7 percentage points.

| Allocation | Mean value | Mean SE | Value coverage | Benefit coverage |
|:--|--:|--:|--:|--:|
| 50/50 | 1.000 | 0.071 | 96.6% | 94.7% |
| 70/30 | 1.002 | 0.077 | 94.7% | 95.7% |

## Benchmark against other learning procedures

How often does a rule choose the treatment with the higher expected
outcome? We compared the [single-trial methods](vignettes/single-trial.Rmd)
with three other R packages. DTRlearn2 fits a linear Q-learning rule.
The [grf](https://doi.org/10.1214/18-AOS1709) causal forest estimates
the treatment difference for each patient. The
[policytree](https://doi.org/10.21105/joss.02232) package uses scores
from that forest to learn a treatment rule with at most four leaves.

We averaged accuracy over 200 simulated training samples per setting.
For each sample, we compared the rules on the same 100,000 independent
test patients. A correct decision counts equally whether the two treatments differ greatly or
only slightly in expected outcome.

The linear and curved settings each use 180 participants and six
covariates. The wide setting has 90 participants and 120 covariates.
Each trial assigns treatment +1 with probability 0.7 and treatment −1
otherwise. The covariates and the error are independent uniform draws
from −1 to 1. The outcome equals X₃ plus the treatment sign times a
signal, plus the error. The signal is X₁ − X₂/2 in the linear and wide
settings and 1.5 × (X₁² + X₂² − 0.6) in the curved setting.

For SepL, RWL and AOL, “three folds” means that each patient’s baseline
prediction comes from a model fitted on the other two folds. With
in-sample fitting, each patient contributes to their own prediction.

| Procedure | Linear | Curved | Wide |
|:--|--:|--:|--:|
| SepL, in-sample | 94.1% | 80.9% | 61.3% |
| SepL, three folds | 94.1% | 80.7% | 61.2% |
| RWL, in-sample | 94.0% | 81.7% | 60.7% |
| RWL, three folds | 94.0% | 81.4% | 61.0% |
| AOL, in-sample | 94.3% | 80.4% | 63.1% |
| AOL, three folds | 94.3% | 80.6% | 63.6% |
| Q | 94.0% | 80.0% | 66.0% |
| DTRlearn2 linear Q | 95.1% | 49.8% | — |
| grf causal forest | 88.0% | 58.6% | 51.7% |
| policytree depth two | 87.8% | 71.2% | 73.9% |

The policy tree had the highest accuracy in the wide setting.
Cross-fitting changed accuracy by less than one percentage point in
every setting. Interpret small differences with care. The methods
received different amounts of tuning, and we used the known shape
of the treatment effect to choose the IntegrativeITR kernel.

We used the following settings for each package.

* **IntegrativeITR** used squared loss and a nuisance penalty of 0.1
  where applicable. Three-fold cross-validation selected the rule
  penalty from 0.005, 0.05 and 0.5. We chose the Gaussian kernel in
  advance for the curved setting and the linear kernel elsewhere.
* **DTRlearn2 2.1** used unpenalized linear Q-learning. We omitted it
  in the wide setting.
* **grf 2.6.1** fitted a causal forest with 300 trees and the known
  treatment assignment probability.
* **policytree 1.2.5** used scores from the causal forest, a tree of
  depth two and a split step of five.

Run [the comparison script](tools/benchmark-robust.R) to regenerate the
[individual results](tools/robust-results.csv). The confidence interval
study uses `tools/coverage.R`.

### When does curvature matter?

The comparison above gave IntegrativeITR the advantage of knowing
when to use a Gaussian kernel. To isolate the effect of that choice,
we fitted linear and Gaussian Q-learning rules to the same patients
when the treatment effect was curved.

| Treatment effect and Q-learning rule | Accuracy (50/50) | Accuracy (70/30) |
|:--|--:|--:|
| Linear effect, linear rule | 94.5% | 94.0% |
| Curved effect, linear rule | 50.7% | 50.7% |
| Curved effect, Gaussian rule | 81.8% | 80.0% |
| Wide design, linear ridge rule | 66.7% | 66.0% |

In the [second simulation](tools/expanded-results.csv), we again used
200 repetitions and 100,000 test patients per repetition. We kept the
same signals, training sample sizes and penalties, added 5 to each outcome and
included equal randomization. With a curved treatment effect, switching
to a Gaussian kernel raised accuracy by about 30 percentage points
under either allocation. In practice, compare `kernel = "linear"` and
`kernel = "rbf"` on validation data before evaluating the selected rule
on a separate test sample. Run the [simulation script](tools/benchmark-expanded.R)
to repeat this comparison.

## DTRlearn2 comparison

How much does adjusting for baseline symptoms affect a treatment rule?
We compared [single-trial rules](vignettes/single-trial.Rmd#choose-a-method)
on the same simulated patients. IntegrativeITR uses observed relief
for outcome weighted learning (OWL) and residuals for residual weighted
learning (RWL). For a single decision with hinge loss,
[`DTRlearn2::owl()`](https://doi.org/10.32614/CRAN.package.DTRlearn2)
uses residuals from a lasso regression by default. Setting
`res.lasso = FALSE` uses ordinary least squares (OLS). The closest
comparison in IntegrativeITR is `method = "RWL", loss = "hinge"`.

Each cell gives the **mean relief if everyone followed the fitted rule**.
Higher is better. For each combination of allocation and kernel, we
repeated the comparison 200 times, using 110 training patients and
100,000 independent test patients each time. Giving everyone treatment B
yielded mean relief of 4.000.
Choosing the better treatment for every patient yielded 4.542.

| Allocation (B/A) | Kernel | OWL | RWL | DTRlearn2 (OLS) | DTRlearn2 (lasso) |
|:--|:--|--:|--:|--:|--:|
| 50/50 | Linear | 4.288 | 4.522 | 4.522 | 4.523 |
| 70/30 | Linear | 4.240 | 4.512 | 4.504 | 4.506 |
| 50/50 | Gaussian | 4.186 | 4.253 | 4.253 | 4.262 |
| 70/30 | Gaussian | 4.174 | 4.244 | 4.242 | 4.242 |

With equal allocation, linear RWL and DTRlearn2 with OLS differed on
only 140 of 20 million recommendations. With 70/30 allocation, RWL
gave more weight to the less common arm in the baseline regression.
The two rules differed on 515,256 recommendations (2.6%). Mean relief
was 0.008 units higher with RWL.

### Reproduce the comparison

We drew four covariates and an independent error uniformly from −1 to 1.
Treatment T was +1 for B and −1 for A. Relief was
`4 + X3 + T * (X1 - X2 / 2) + error`. Because we know the mean outcome
under either treatment, we can evaluate a rule by replacing T with its
recommendation and omitting the error.

Both packages used hinge loss and the probability of the observed
treatment. We fixed `lambda = 1/8` in IntegrativeITR and `c = 4` in
DTRlearn2 with `K = 1` and `solver = "ipop"`. For Gaussian fits we used
`bandwidth = sqrt(2)` and `sigma = 0.5`, respectively. The treatment
difference was linear by design, and raw outcomes and residuals have
different scales. The ranking can change with different penalties or
a different outcome model.

To summarize the [800 paired fits](inst/extdata/dtrlearn2-matched.csv)
from the installed package, run the following code.

```r
b <- read.csv(system.file("extdata", "dtrlearn2-matched.csv",
                          package = "IntegrativeITR", mustWork = TRUE))
aggregate(cbind(value_raw, value_rwl, value_ols, value_lasso) ~
            kernel + allocation, b, mean)
unequal <- subset(b, kernel == "linear" & allocation == 0.7)
delta <- unequal$value_rwl - unequal$value_ols
c(difference = mean(delta), disagreement = mean(1 - unequal$ipop_vs_rwl))
```

To refit every rule, run `Rscript --vanilla tools/compare-dtrlearn2.R`
from the source directory. The [comparison script](tools/compare-dtrlearn2.R)
uses seeds 101–300 and writes the results to `inst/extdata/dtrlearn2-matched.csv`.
We used DTRlearn2 2.1, WeightSVM 1.7-16, kernlab 0.9-33 and glmnet 5.2.
The [row-order check](tools/check-dtrlearn2-order.R) tests how the
choice of solver affects recommendations after reordering the data.

## Two-trial study with enhanced settings

The [R script](tools/benchmark-pair.R) simulates 200 pairs for each of
four effect correlations. The [4,800 rows](tools/pair-results.csv) give
three comparisons per trial for each pair. Run
`Rscript --vanilla tools/benchmark-pair.R` from the source project with
IntegrativeITR 0.1.0 installed. The script uses the enhanced protocol for this simulation.

Each training pair contains 100 participants randomized to A or B
with P(B) = 0.6 and 300 randomized to B or C with P(B) = 0.4.
Both trials share the same conditional mean under B,
4 + (X5 + X6)/2, and eight independent standard normal covariates.
Let U = (X1 − 0.5 X2)/√1.25 and V = (X3 − 0.5 X4)/√1.25.
B minus A is U. B minus C is ρU + √(1 − ρ²)V. Observed outcomes add
independent standard normal noise. The fitted rules use observed-arm
assignment probabilities, the default Huberized hinge and three-fold tuning.

For each pair of trials we evaluated all methods on the same 100,000
independent test patients using the known mean outcome under each
recommended treatment. The table shows mean gains per patient. The
last column counts how often IntLF yielded higher, lower or equal
value compared with SepL.

| Trial | Effect correlation | IntLS − SepL | IntLF − IntLS | IntLF − SepL | Higher / lower / equal vs SepL |
|---|---:|---:|---:|---:|---:|
| A vs B | 1 | 0.027 | 0.004 | 0.032 | 177 / 8 / 15 |
| A vs B | 0.5 | −0.013 | −0.001 | −0.014 | 77 / 100 / 23 |
| A vs B | 0 | −0.024 | −0.009 | −0.033 | 33 / 122 / 45 |
| A vs B | −1 | −0.018 | −0.004 | −0.022 | 2 / 93 / 105 |
| B vs C | 1 | −0.001 | −0.001 | −0.002 | 100 / 68 / 32 |
| B vs C | 0.5 | −0.009 | −0.003 | −0.012 | 42 / 112 / 46 |
| B vs C | 0 | −0.008 | −0.004 | −0.013 | 39 / 117 / 44 |
| B vs C | −1 | −0.006 | −0.004 | −0.010 | 11 / 125 / 64 |

These are simulation averages. They cannot isolate the effect of sample
size because assignment probabilities also differ. A negative total
does not imply that every training sample led to harm. The script also
integrates each fitted linear rule over the Gaussian population. The
mean gains from the two approaches differed by less than 0.001 in all
24 comparisons.
