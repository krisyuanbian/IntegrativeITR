# How IntegrativeITR fits the published rules

**Each stage of the published procedure solves a convex problem.** The
[Biometrics procedure](https://doi.org/10.1093/biomtc/ujag083) uses
`stats::optim(method = "BFGS")` with an analytic gradient. BFGS is a
general-purpose optimizer. Convexity follows from the objective it minimizes.

## Why the agreement term is convex

Fix the training sample, the donor’s separate rule and the penalty values.
The Huberized hinge is convex and continuously differentiable. Its derivative
increases from −1 to 0 as the margin moves from −1 to 1 and stays constant
outside that interval.

* **SepL** takes a nonnegative weighted average of this loss and adds a
  quadratic penalty. The Gaussian kernel matrix is positive semidefinite,
  so its quadratic penalty is convex too.
* **IntLS** uses the sign of the donor’s SepL score to adjust each target
  patient’s outcome. The residual signs and weights stay fixed during
  optimization.
* **IntLF** also uses individual-level data from the donor trial. For
  each participant it computes both scores from baseline covariates and
  applies the loss to their product. The donor score is fixed, so even
  a negative donor score leaves the product affine in the target coefficients.

This reasoning covers one fit at a time. It does not extend to jointly
optimizing both rules or choosing penalties by cross-validation.

The size of the donor score matters for IntLF. Multiplying every donor
score by two leaves the recommendations and the IntLS adjustment
unchanged, but it can change the IntLF fit. The package follows
Algorithm 2 of Bian et al. (2026). Section 3 of the paper uses the sign
of the donor score for the theoretical analysis.

## Which other losses are convex?

The same convexity argument applies to all seven losses in
[Zhou and Kosorok (2017)](https://arxiv.org/abs/1711.10654).
These include squared hinge (`"squared_hinge"`), exponential
(`"exponential"`) and distance-weighted discrimination (`"dwd"`).
Squared hinge stops penalizing the score at a margin of 1.
Squared loss (`"l2"`) increases again above 1.

For exponential loss, large negative margins can cause numerical
overflow. The optimizer minimizes the logarithm of one plus the entire
penalized objective. This transformation preserves the minimizer, and
the fitted model reports the objective on its original scale.

Both ramp losses are nonconvex. The linear ramp (`"ramp"`) uses a
difference-of-convex algorithm. The smoothed ramp (`"smooth_ramp"`)
uses the loss in [Zhou et al. (2017)](https://doi.org/10.1080/01621459.2015.1093947).
IntegrativeITR fits the smoothed ramp with L-BFGS-B and an analytic
gradient. Convergence can indicate a local minimum. The starting
coefficients can influence the fitted rule.

## How other R packages fit treatment rules

* **DynTxRegime 4.16** uses the [same Huberized hinge](https://github.com/cran/DynTxRegime/blob/6bd99159869e4725189618588679b7ed54f6617f/R/L_HuberHingeSurrogate.R#L28-L43)
  and [BFGS with a gradient](https://github.com/cran/DynTxRegime/blob/6bd99159869e4725189618588679b7ed54f6617f/R/L_Surrogate.R#L76-L89)
  for `owl(surrogate = "huber")`. Its [ordinary hinge path](https://github.com/cran/DynTxRegime/blob/6bd99159869e4725189618588679b7ed54f6617f/R/P_class_.owl.R#L254-L333)
  uses `kernlab::ipop()`.
* **DTRlearn2 2.1** [defaults to the ordinary hinge](https://github.com/cran/DTRlearn2/blob/9467b8c378b4488d22417b35ed9134ef99d1b11c/R/owl.R#L114-L123)
  in `owl()`. Its [weighted SVM solver](https://github.com/cran/DTRlearn2/blob/9467b8c378b4488d22417b35ed9134ef99d1b11c/R/wsvm_solve.R#L20-L32)
  calls `WeightSVM::wsvm()` by default or `kernlab::ipop()` with `solver = "ipop"`.
* **personalized 0.2.8** solves the [ordinary hinge dual quadratic program](https://github.com/cran/personalized/blob/a6413a0c5c060f47db8c1ca00de497a34de3ed53/R/weighted_svm.R#L180-L254)
  in `weighted.ksvm()` using its own conditioned interior-point solver.

## How to check convergence

For a differentiable convex objective, a zero gradient establishes global
optimality. A successful BFGS exit alone gives no such certificate.

To reproduce the original Gaussian analysis, `protocol = "biometrics"`
uses the direct kernel expansion and the original 100-iteration limit.
It warns and retains finite estimates at that limit. Inspect
`fit$iteration_limits`, which includes tuning fits, and
`fit$models[[1]]$IntLF$convergence` for the first trial’s final IntLF fit.

In both published protocols, SepL starts at zero. By default
(`start = "previous"`), IntLS starts from the full target trial’s SepL
fit and IntLF starts from its IntLS fit. For a Gaussian rule, each
tuning fold keeps the intercept and the coefficients for its training
centers. Held-out outcomes can therefore influence the starting point.
If BFGS stops early, that influence may persist in the fitted scores.
We have not measured its effect on penalty selection. Use the fold
values for tuning and estimate performance on independent participants
or in the outer folds of `cv_itr()`.

With `start = "zero"`, both integrative stages start at zero. With
`start = "SepL"`, both start from the target study’s SepL fit.
Under `protocol = "enhanced"`, `start` applies only to the final fits.
During tuning, every solver that accepts starting coefficients receives
zeros in each fold. This keeps held-out outcomes out of the starting
coefficients, including for unstandardized linear rules. It matters
particularly for smoothed ramp loss, where different starting values
can lead to different local minima.

Repeat the same call with only `maxit` increased, for example to 1000.
Compare the chosen penalties and predictions on identical held-out profiles.
Switching to the enhanced protocol also changes fold assignment, tie
handling, kernel coordinates and default bandwidth estimation. A
comparison across protocols cannot isolate the effect of the starting
point or iteration limit.

### Five-pair Gaussian check

The [sensitivity script](replication/convergence.R) repeats the same
five pairs of synthetic trials at 100 and 1,000 BFGS iterations. The
number of fits hitting the limit fell from 315 to 71, including tuning.
Seven of 30 selected penalties and 1,309 of 30,000 recommendations
changed. These counts measure sensitivity to optimization, with no
claim of improved treatment value.

Inspect the largest absolute gradient component of a final fit with
`fit$models[[1]]$IntLF$gradient_max`. Its scale depends on the
coordinates and measurement units. Check it alongside the convergence
code and held-out recommendations.

### Independent check of fixed objectives

With the installed package and the optional kernlab package, run
`Rscript --vanilla tools/check-objectives.R` from the source checkout.
The [audit](tools/check-objectives.R) reconstructs the loss and gradient,
including the unpenalized intercept, and solves the dual quadratic
program with `kernlab::ipop()`. It checks bounds on each final objective.
The five trial pairs per kernel have 100 participants per trial.

For each of the 30 Gaussian fits, the audit also restarts BFGS at the
saved coefficients for up to 1,000 additional iterations. The donor
scores, kernel and selected penalties stay fixed. On the reference run,
15 fits had reached the original limit. The largest numerical upper
bound on excess objective fell from 0.020 to 3.910 × 10⁻⁶, and 173 of
30,000 recommendations changed. For the 30 linear fits, the original
largest bound was less than 4 × 10⁻⁹ and no decisions changed.
These numbers measure optimization error and decision sensitivity.
The full rerun above also allows donor rules and selected penalties to change.

For nested validation inspect `fold_iteration_limits` and, when refitting,
`final$iteration_limits`. For bootstrap results inspect
`draw_iteration_limits`. Both objects report a combined
`iteration_limits` count across completed fits. Failed bootstrap draws
have missing counts. Check the recorded errors too.
