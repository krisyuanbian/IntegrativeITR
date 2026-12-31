# Development and replication

[Validation results](VALIDATION.md) · [Two-trial quickstart](replication/quickstart.R) · [Exchange a rule](replication/summary-sharing.R)

## Build from source

Use R 4.1 or later and Pandoc. Install the dependencies in R.

```r
install.packages(c("digest", "knitr", "rmarkdown", "survival", "jsonlite", "glmnet"))
```

From the package root, build the archive and run the checks in a terminal.
Building the archive first ensures the installed package includes all six
HTML vignettes.

```sh
R CMD build .
R CMD check --no-manual IntegrativeITR_0.1.0.tar.gz
R CMD INSTALL IntegrativeITR_0.1.0.tar.gz
Rscript --vanilla tools/check-installed.R
Rscript --vanilla tools/check-iteration-limits.R
```

The second script needs two local workers and checks convergence reporting.
The installed-package check verifies the version, both citations, help
topics, Markdown walkthroughs and vignettes. To run the PDF checks on a
computer with LaTeX and the necessary fonts, use
`R CMD check --as-cran IntegrativeITR_0.1.0.tar.gz`.

## Reproduce the two-trial examples

Run the scripts from the checkout after installing the built archive.

```sh
Rscript --vanilla replication/biometrics.R --quick
Rscript --vanilla replication/quickstart.R
Rscript --vanilla replication/summary-sharing.R
Rscript --vanilla replication/overview.R
```

The quickstart fits rules for `study1` (A or B) and `study2` (B or C)
using 100 patients per trial. It uses the [favorable teaching example](VALIDATION.md#how-representative-is-the-worked-example)
(seed 1249) and checks six differences in value on 100,000 new patients
per trial (seed 103001). The overview script uses the same example to
produce `man/figures/paired-gain.png`.

The summary-sharing example fits a separate rule at each of two
simulated sites, `North` and `South`. The two sites
exchange coefficients and covariate coding, then fit IntLS locally.
Using synthetic data, the script verifies that the local and central
SepL and IntLS scores agree to within 1e−9 when folds and transformations
match. A real exchange requires authorization and compatible measurements.

## Reproduce the validation studies

The [homepage simulation](replication/compare-methods.R) generates
independent uniform inputs on [−1, 1] for training and testing. In both
samples it sets `X3 = 0.8 * U3 + 0.2 * X1` using the third draw `U3`.
It uses the ten combinations of study size and treatment effects
from Figure 1 and Section 4.2 with this new covariate distribution.
The first command fits 200 pairs per setting. The second checks all
12,000 values and losses and regenerates the
[20 trial comparisons](inst/extdata/uniform-linear.csv).

```sh
Rscript --vanilla replication/compare-methods.R losses.csv
Rscript --vanilla tools/summarize-linear.R losses.csv
```

To reproduce the original linear simulation, run
`Rscript --vanilla replication/compare-methods.R --published original.csv`.
That option switches the training inputs to standard normal draws and
retains the same transformation of X3 in both samples. Compare its summary with
[the archived results](inst/extdata/biometrics-linear.csv).

Run `Rscript --vanilla replication/biometrics.R` without `--quick` for the
200-pair check of Web Table C.1. The
[optimizer comparison](OPTIMIZATION.md) includes a separate Gaussian
sensitivity analysis. Run `Rscript --vanilla replication/convergence.R`
to compare the BFGS limits and `Rscript --vanilla tools/repro_RMSE_trace.R --nonlinear`
to check the Gaussian SepL results against the publication.

| Question | Command |
|---|---|
| How do single-trial rules compare? | `Rscript --vanilla tools/benchmark-single.R` |
| How do the rules compare with other packages? | `Rscript --vanilla tools/benchmark-robust.R` |
| When does a Gaussian kernel help? | `Rscript --vanilla tools/benchmark-expanded.R` |
| When does agreement with a secondary rule help? | `Rscript --vanilla replication/gao.R` |
| How do the two weighting methods compare across covariate sets? | `Rscript --vanilla replication/qiu.R` |
| What happens when the trials disagree? | `Rscript --vanilla tools/benchmark-pair.R` |
| How do expected outcomes and recommendations compare with DTRlearn2? | `Rscript --vanilla tools/compare-dtrlearn2.R` |
| Are paired computations reproducible with two workers? | `Rscript --vanilla tools/benchmark.R --parallel` |
| How often do independent evaluation intervals cover? | `Rscript --vanilla tools/coverage.R` |

For each setting in the method comparisons, we repeated the simulation
200 times and evaluated each rule on 100,000 independent test patients.
Use `MC_CORES` to control the number of workers for scripts that support it.

`replication/gao.R` prints the comparison. Pass a filename to save it,
for example `Rscript --vanilla replication/gao.R gao-comparison.csv`.
`replication/qiu.R` writes `qiu-comparison.csv` by default.
`tools/benchmark-pair.R` and `tools/coverage.R` regenerate the corresponding
results in `tools/`. The comparison script `tools/compare-dtrlearn2.R`
writes `inst/extdata/dtrlearn2-matched.csv` and uses DTRlearn2,
WeightSVM, kernlab and glmnet. The [DTRlearn2 comparison](VALIDATION.md#dtrlearn2-comparison)
describes the simulation and the package versions. For the
two-trial study the same seeds are used across scenarios. Its gains
integrate out the test assignments and outcomes. The quickstart instead
uses observed randomized assignments, so the two examples have different
sources of variation.

## Check the website

Install pkgdown and build the matching source archive as described above.
The site uses the installed package and the simulation tables in the
repository. Run the following commands from the package root.

```sh
Rscript --vanilla tools/build-site.R
python3 -m http.server 8050 --bind 127.0.0.1 --directory docs
```

Open the local server in a browser. Check that each of the six tutorials
opens from the menu. Change the study, sample size and similarity settings
on the homepage and in the two-trial guide. The latter also displays mean
value. For the secondary outcome and covariate examples, compare the
displayed results with the files in `inst/extdata`. Search for `gain_itr`
and open its help page.

### Share a preview

Use Python 3 and Beautiful Soup to build a single HTML file containing
the guides, figures and interactive examples. Open it in a browser for
interactive charts and search. A static view preserves the text and
tables when scripts are disabled.

```sh
python3 -B tools/preview/share.py docs ../IntegrativeITR-preview.html
```

For a preview before publication, add `--pre-release` to the command.
This hides links to the future GitHub repository and marks the
installation instructions for use after release.

## Automated checks

The GitHub Actions workflow runs on pushes to `main` and branches matching `review-v*`
and on pull requests. It builds the archive on R release, then checks
that same archive on Linux with R-devel and Windows with R release.
The Linux job includes PDF checks. Both platforms run the installed
examples and compare serial and parallel output. Each run stores its
review artifacts for 14 days. None of these jobs deploys a website.

## Additional fitting examples

The R examples below can be run in order after installation. Use
independent data for final evaluation if any earlier comparisons guide
model selection.

### One randomized trial

Fit a separate learning (SepL) rule and evaluate it on independent participants.
Use `positive_treatment` to specify the arm coded as +1. By default,
`predict()` returns the original treatment labels.

```r
library(IntegrativeITR)
trial <- simulate_itr(c(100, 100), seed = 1235)[[1]]
heldout <- simulate_itr(100000, seed = 2026)[[1]]
one <- fit_single_itr(trial, positive_treatment = 1)
head(predict(one, heldout))
plot(one, head(heldout, 400))
evaluate_itr(one, heldout)
```

Choose a weighting method with `method`. SepL is the default. OWL requires
nonnegative rewards. RWL and AOL also allow signed outcomes.

```r
q <- fit_single_itr(trial, method = "Q")
residual <- fit_single_itr(trial, method = "RWL")
augmented <- fit_single_itr(trial, method = "AOL")
compare_itr(list(SepL = one, RWL = residual, AOL = augmented, Q = q), heldout)
```

The single-trial vignette compares the five methods under unequal
randomization and evaluates the selected rule on an independent sample.

### Two trials

```r
library(IntegrativeITR)
train <- simulate_itr(c(100, 150), seed = 1235)
test  <- simulate_itr(100000, seed = 2026)

fit <- fit_itr(train)
summary(fit)
coef(fit)
head(predict(fit, test$study1, study = "study1"))
evaluate_itr(fit, test)
plot(fit, head(test$study1, 400), study = "study1")
```

The scatter plot compares the separate rule on the horizontal axis with
the integrated rule on the vertical axis. A triangle marks a participant
whose recommended arm changes. Points above zero on the vertical axis
favor the shared treatment under the integrated rule.

### Choose a loss and compare rules

`fit_itr()` keeps the original linear Huberized hinge as its default.
All stages use the selected loss, including the agreement term in IntLF.

| Choose `loss` | Interpretation |
| --- | --- |
| `"huber"` | Huberized hinge with a linear tail below −1 |
| `"hinge"` | Standard hinge, solved as a convex quadratic program |
| `"squared_hinge"` | Squared hinge, zero at margins of 1 or more |
| `"l2"` | Squared error relative to a margin of 1 |
| `"logit"` | Logistic margin loss |
| `"exponential"` | Exponential penalty for negative margins |
| `"dwd"` | Distance-weighted discrimination, linear below 1 and reciprocal above |
| `"ramp"` | Linear ramp with transition width `ramp_width` |
| `"smooth_ramp"` | Smoothed ramp with a fixed transition from −1 to 1 |

For a linear rule with a differentiable convex loss, choose `alpha = 1`
for lasso or `alpha = 0.5` for equal parts ridge and lasso. The
`"logit.lasso"` and `"l2.lasso"` presets set `alpha = 1`. The intercept
stays unpenalized. Ordinary hinge, both ramps and all Gaussian fits use
ridge. Use positive `lambda` values unless fitting `"huber"` or `"l2"`.
Both ramps are nonconvex, so a solution can be a local minimum.

```r
sparse <- fit_itr(train, loss = "logit.lasso", folds = fit$folds)
curved <- fit_itr(train, kernel = "rbf", folds = fit$folds, protocol = "enhanced")
compare_itr(list(original = fit, sparse = sparse, curved = curved), test)
```

Compare value within each trial. The last two columns show how often
the recommended treatment changed and how much estimated value changed
relative to the first model. If this comparison guides model selection,
reserve a separate sample for final evaluation.

**Data handling.** Gaussian kernel fits retain each study's training
covariates as kernel centers. Keep the fitted objects with the same
access controls as the source data.

### Choose how to borrow

| Stage | Information used for the target trial | Parameter chosen in this stage |
| --- | --- | --- |
| SepL | Target outcomes, assignments and covariates | Slope penalty `lambda` |
| IntLS | Also uses the other trial's separate decision rule | Outcome adjustment `kappa` |
| IntLF | Also uses individual-level data from the other trial to assess agreement | Agreement penalty `kappa2` |

By default, both trials run through all three stages. Each trial tunes its own
penalties. Set `method = "SepL"` or `method = "IntLS"` to stop earlier.
The fitted object retains the separate rules for comparison.
To see what changed, use `borrowing_itr(fit, test)`. It reports the fraction
switching in each direction, effective match counts and changes in estimated
value within each trial. Zero gain is possible even with positive penalties.

### Exchange a linear rule without exchanging trial records

The second site estimates its own linear SepL rule. The first site receives
only the rule and uses its own trial data. Specify covariates explicitly.

```r
model <- Y ~ X1 + X2 + X3
remote <- fit_itr(train[[2]], model, standardize = TRUE)
rule <- export_itr(remote)
target <- fit_itr(train[[1]], model, donor = rule, standardize = TRUE)
borrowing_itr(target, test[[1]])
```

The exported rule includes covariate names, encoding, coefficients, shared
arm and any centering and scaling. Check the outcome direction, covariate
units and authorization to exchange a summary. Use `itr_rule()` for external
named coefficients. Gaussian rules cannot be exported. IntLF needs both
datasets.

### Select models without reusing the evaluation outcomes

```r
choices <- list(independent = list(method = "SepL"),
                integrated = list(method = "IntLF"),
                curved = list(kernel = "rbf", method = "IntLF"),
                sparse = list(loss = "logit.lasso", method = "IntLS"))
cv <- cv_itr(train, candidates = choices, formula = model, standardize = TRUE,
             outer = 3, inner = 2, folds = 2, seed = 77, min_gain = .02,
             lambda = c(.02, .1), kappa = c(0, .5))
cv$performance
cv$selections
head(predict(cv, test[[1]], study = "study1"))
gain_itr(cv, test)
```

Each outer split holds participants out of both studies. Within the
remaining rows, all candidates use the same inner splits and retune
their penalties. Each trial keeps its own winner and that winner's donor.
With `min_gain = .02` the winner must improve inner validation value
by more than 0.02 over the independent candidate. Otherwise that trial
uses the independent rule. Choose the margin before examining validation
outcomes. Omitting it preserves ordinary highest-value selection. The
final choices use all training rows. Estimate their gain on fresh data.

### Inspect tuning and stability

```r
plot_itr(fit, "boundary", newdata = test[[1]], vars = c("X1", "X2"))
plot_itr(fit, "coefficients")
plot_itr(fit, "tuning", method = "IntLF")
profiles <- lapply(test, function(d) d[1:20, paste0("X", 1:10)])
boot <- bootstrap_itr(fit, train, profiles = profiles, B = 200, seed = 70)
plot_itr(boot, "stability")
```

Both `cv_itr()` and `bootstrap_itr()` accept `workers = 2` for local parallel
processing. The default is serial. Startup overhead can outweigh the
benefit on small samples.

### Regularization and independent inference

```r
fit <- fit_single_itr(trial, method = "AOL", nuisance_lambda = .1,
                      crossfit = 3, crossfit_seed = 2026)
evaluate_itr(fit, heldout, conf_level = .95)
```

These intervals condition on the trained rule. See the tuning and
evaluation tutorials for assumptions and examples.
