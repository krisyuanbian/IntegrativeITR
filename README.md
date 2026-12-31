# IntegrativeITR <img src="man/figures/logo.png" align="right" width="120" alt="IntegrativeITR logo" />

IntegrativeITR uses data from two trials with partially overlapping
treatments to learn individualized treatment rules (ITRs), one for each
trial. The package also supports various single-trial ITR methods and
integrative learning in observational studies, studies with secondary
outcomes, and trials that measure different sets of covariates.

[Start the two-trial tutorial](https://yuanbian.netlify.app/integrativeitr/articles/borrowing.html) · [Browse all six tutorials](https://yuanbian.netlify.app/integrativeitr/articles/index.html)

## When does sharing help?

We simulated 200 pairs of trials with similar treatment effects (ρ = 0.9).
Study 1 enrolled 100 patients and Study 2 enrolled 200. A rule’s
**value** is the expected outcome when patients follow it. We used
root mean square error (RMSE) to measure how close each rule came to
the best possible value. Lower RMSE is better.

In Study 1, both integrative methods reduced RMSE compared with
separate learning (SepL).

| Method | Information from Study 2 | RMSE | RMSE reduction |
|---|---|---:|---:|
| Separate learning (SepL) | None | 0.081 | Reference |
| Simple integrative learning (IntLS) | The fitted rule | 0.065 | 19.3% |
| Full integrative learning (IntLF) | The fitted rule and individual-level covariate data | 0.058 | 28.0% |

## Installation

Use R 4.1 or later to install the package from GitHub.

```r
if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
remotes::install_github("krisyuanbian/IntegrativeITR")
```

The [six tutorials](https://yuanbian.netlify.app/integrativeitr/articles/index.html) are available online.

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
| [Two trials with a shared treatment](https://yuanbian.netlify.app/integrativeitr/articles/borrowing.html) | `fit_itr()` |
| [A primary outcome and secondary outcomes](https://yuanbian.netlify.app/integrativeitr/articles/related.html#secondary-outcomes) | `fit_gao_itr()` |
| [Trials with different sets of covariates](https://yuanbian.netlify.app/integrativeitr/articles/related.html#different-predictor-panels) | `fit_qiu_itr()` |
| [One randomized trial](https://yuanbian.netlify.app/integrativeitr/articles/single-trial.html) | `fit_single_itr()` |

For a single trial, you can compare SepL, OWL, RWL, AOL and Q-learning.
For [observational studies](https://yuanbian.netlify.app/integrativeitr/articles/assignment.html#estimate-propensity-scores-in-observational-studies),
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

See [Two trials with a shared treatment](https://yuanbian.netlify.app/integrativeitr/articles/borrowing.html)
for a step-by-step example.

The table above summarizes all 200 pairs. This example uses one pair.
See the guides to [choosing a loss and tuning penalties](https://yuanbian.netlify.app/integrativeitr/articles/tuning.html)
and [evaluating rules on new patients](https://yuanbian.netlify.app/integrativeitr/articles/evaluation.html) for next steps.

## Package authors

Yuan Bian (maintainer), Donglin Zeng and Yuanjia Wang.
IntegrativeITR is licensed under the [GNU General Public License, version 3 only](LICENSE).

## Citation

If you use IntegrativeITR in your research, please cite the methods paper and the R package.

Bian, Y., Zeng, D., Yang, H.-J., Williams, L. M., & Wang, Y. (2026).
[Integrative learning of individualized treatment rules from multiple studies with partially overlapping treatments](https://doi.org/10.1093/biomtc/ujag083).
*Biometrics, 82*(2), ujag083.

Bian, Y., Zeng, D., & Wang, Y. (2026). *IntegrativeITR: Integrative learning of individualized treatment rules across trials*. R package version 0.1.0.

```r
citation("IntegrativeITR")
```
