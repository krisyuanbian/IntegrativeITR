# IntegrativeITR <img src="man/figures/logo.png" align="right" width="120" alt="IntegrativeITR logo" />

<div class="intro">
IntegrativeITR uses data from two trials with partially overlapping
treatments to learn individualized treatment rules (ITRs), one for each
trial. The package also supports various single-trial ITR methods and
integrative learning in observational studies, studies with secondary
outcomes, and trials that measure different sets of covariates.
</div>

<div class="guide-links">
<a href="#installation">Install in R</a>
<a href="articles/borrowing.html">Tutorials</a>
<a href="#when-does-sharing-help">Compare methods</a>
<a href="reference/index.html">Functions</a>
</div>

## When does sharing help?

We simulated 200 pairs of trials for each setting, varying the sample
sizes and the similarity of treatment effects across trials. Sharing
information generally helped most when sample sizes were small and
treatment effects were similar.

A rule’s value is the expected outcome if everyone follows it.
The root mean square error (RMSE) measures how far that value falls
short of the optimal value across trial pairs. Lower RMSE is better.

<iframe class="paper-demo" title="Compare value RMSE across three treatment rules by study" src="biometrics.html"></iframe>

## Installation

Use R 4.1 or later to install the package from GitHub.

```r
if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
remotes::install_github("krisyuanbian/IntegrativeITR")
```

The [six tutorials](articles/index.html) are available online.

<details>
<summary>Install the tutorials for offline use</summary>

The standard GitHub installation skips the local guides. To build
them, install [Pandoc](https://pandoc.org/installing.html) if needed
and run the following commands in R.

```r
install.packages(c("knitr", "rmarkdown", "survival"))
remotes::install_github("krisyuanbian/IntegrativeITR",
                        build_vignettes = TRUE, force = TRUE)
vignette("borrowing", package = "IntegrativeITR")
```

</details>

## Choose a method

| Study design | Function |
|:--|:--|
| [Two trials with a shared treatment](articles/borrowing.html) | `fit_itr()` |
| [A primary outcome and secondary outcomes](articles/related.html#secondary-outcomes) | `fit_gao_itr()` |
| [Trials with different sets of covariates](articles/related.html#different-predictor-panels) | `fit_qiu_itr()` |
| [One randomized trial](articles/single-trial.html) | `fit_single_itr()` |

For a single trial, you can compare SepL, OWL, RWL, AOL and Q-learning.
For [observational studies](articles/assignment.html#estimate-propensity-scores-in-observational-studies),
you can supply propensity scores or estimate them separately in each study.

## Fit treatment rules in R

Simulate two trials with 100 and 200 patients and fit SepL, IntLS and IntLF.

```r
library(IntegrativeITR)

trials <- simulate_itr(c(100, 200), rho = 0.9, seed = 1242,
                       distribution = "uniform")
fit <- fit_itr(trials)
summary(fit)
```

See [Two trials with a shared treatment](articles/borrowing.html)
for a step-by-step example.

## Citation

If you use IntegrativeITR in your research, please cite the methods paper and the R package.

Bian, Y., Zeng, D., Yang, H.-J., Williams, L. M., & Wang, Y. (2026).
[Integrative learning of individualized treatment rules from multiple studies with partially overlapping treatments](https://doi.org/10.1093/biomtc/ujag083).
*Biometrics, 82*(2), ujag083.

Bian, Y., Zeng, D., & Wang, Y. (2026). *IntegrativeITR: Integrative learning of individualized treatment rules across trials*. R package version 0.1.0.

```r
citation("IntegrativeITR")
```
