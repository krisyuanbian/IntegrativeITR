# IntegrativeITR 0.1.0

IntegrativeITR learns a treatment rule for each of two randomized trials
that share a treatment. It also fits and compares rules for a single trial.

## Simulations and tutorials

* `simulate_itr()` starts with independent uniform draws from −1 to 1 by
  default. In both training and test samples, the third covariate is
  `X3 = 0.8 * U3 + 0.2 * X1`, where `U3` is the initial third draw.
  Use `distribution = "normal"` to reproduce the original training design.
* Use `fit_gao_itr()` for linear FITR-IntL with secondary outcomes and
  `fit_qiu_itr()` for two trials with different sets of covariates.
  The Gao example includes a penalized intercept to match the authors’
  simulation. The Qiu example uses ramp loss, compares equal and benefit
  weighting, and selects the sharing penalty by cross-validation.
  The related methods guide includes the simulation results for both methods.
* The two-trial tutorial shows how to use a linear rule reported in a paper.
  The loss plot lets you compare individual curves or groups of losses.

## Learn treatment rules

* Compare separate learning (SepL), simple integrative learning (IntLS)
  and full integrative learning (IntLF). IntLS uses the other trial’s
  fitted rule. IntLF also uses individual-level data from that trial
  to compare the rules using each participant’s baseline covariates.
* Select the application settings or enhanced fitting options explicitly.
  Linear and Gaussian fits retain tuning results and iteration counts.
* Use `positive_treatment` in `fit_single_itr()` to identify the treatment
  coded as +1. This replaces `shared_treatment` in earlier previews.
  Continue to use `shared_treatment` in `fit_itr()` for two trials.
* For a single trial, compare SepL, outcome weighted learning (OWL),
  residual weighted learning (RWL), augmented outcome weighted learning
  (AOL) and single-stage Q-learning.

## Check the evidence for sharing

* Compare separate and integrated rules on independent participants.
  Inspect paired gains, interval estimates and the number of matches.
* Measure agreement about the shared treatment with `agreement_itr()`.
  Check exported linear scores at the receiving site.
* For Qiu’s method, check for complete copies of donor records before
  reporting confidence intervals. Inspect warnings about assignment
  probabilities in both donor and auxiliary samples.
* Use nested validation and bootstrap resampling to assess selection
  and stability. Inspect iteration limits by fold or draw.

## Observational studies and fitting options

* Choose among nine margin losses for weighted classification, including
  squared hinge, exponential, distance-weighted discrimination and
  smoothed ramp. Huberized hinge remains the default.
* Estimate treatment probabilities separately in each study with logistic
  regression, optionally using lasso or ridge. Inspect overlap, inverse
  weights and effective sample sizes with `propensity_scores()`.
* Choose how the optimizer starts IntLS and IntLF. The default keeps the
  published sequence. Both stages can also start from zero or from SepL.
  In the enhanced protocol, tuning folds start from zero so held-out
  outcomes cannot influence the initial coefficients. The requested
  starting values still apply to the final fit.
