\name{fit_itr}
\alias{fit_itr}
\title{Learn treatment rules from one trial or two trials sharing a treatment}
\description{
Supply one data frame to fit a single rule (default \code{SepL}) or
a list of two data frames to fit one rule per trial (default \code{IntLF}).
Both trials must include the shared treatment, but the other treatment
may differ. Higher outcomes are better.
}
\usage{
fit_itr(studies, outcome = "Y", treatment = "A", shared_treatment = 1,
        covariates = NULL, probability = 0.5,
        method = c("IntLF", "IntLS", "SepL", "OWL", "RWL", "AOL", "Q"),
        lambda = c(0.005, 0.01, 0.02, 0.05, 0.1, 0.2),
        kappa = c(0, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1, 2),
        kappa2 = kappa, folds = 3L, seed = 1235L, maxit = NULL,
        loss = "huber", alpha = NULL, ramp_width = 2,
        kernel = c("linear", "rbf"), bandwidth = NULL,
        formula = NULL, standardize = FALSE, donor = NULL,
        nuisance_lambda = 0, crossfit = 1L, crossfit_seed = 2026L,
        protocol = c("biometrics", "application", "enhanced"),
        start = c("previous", "zero", "SepL"))
}
\arguments{
  \item{studies}{A list of two data frames with one row per independent
  participant. Distinct trial names are recommended. For a single data frame choose
  a standalone method or supply an external donor for IntLS.}
  \item{outcome}{Name of a finite numeric reward varying within each training trial. Negate a loss first. An additive formula can also be passed here.}
  \item{treatment}{Name of the observed treatment column.}
  \item{shared_treatment}{Label present in both studies, encoded internally
  as +1. Each other treatment is encoded as -1 in its own study.}
  \item{covariates}{Character vector naming corresponding finite numeric
  baseline covariates or factors with identical declared levels and ordering.
  Factors use the first level as reference. The default uses all remaining columns. Explicitly
  select covariates to exclude identifiers and post-treatment measurements.
  Supply the same coding, order of contrasts and units in both trials.
  Single-column numeric matrices from scale() are accepted.
  The function supplies the intercept.}
  \item{probability}{Use 0.5 for equal randomization. Otherwise give the name
  of a column holding the probability of each person's \emph{observed} arm.
  For a shared-arm probability of 0.6 use 0.6 on shared and 0.4 on other rows.
  See \code{\link{observed_probability}}. A warning flags noncomplementary
  probabilities when each arm has a single distinct value.
  In observational studies, use a one-sided baseline formula or
  \code{\link{propensity_model}} and specify the rule covariates explicitly.}
  \item{method}{Last integration stage to fit. All earlier stages are retained.
  For one trial, OWL, RWL, AOL and Q fit standalone rules as described in
  \code{\link{fit_single_itr}}.}
  \item{lambda}{Slope penalty or candidate vector, excluding the intercept.
  Use positive values. Huberized hinge and squared loss also accept zero,
  subject to the design requirements for Q-learning.}
  \item{kappa}{Nonnegative penalty or candidate vector for borrowing the other rule.}
  \item{kappa2}{Nonnegative penalty or candidate vector for the additional
  agreement loss. IntLF evaluates both rules on individual-level data
  from the other trial using each participant's baseline covariates.}
  \item{folds}{Number of folds or one vector of consecutive
  fold labels starting at 1 per trial. For two trials supply a list.
  One trial accepts its fold vector directly or wrapped in a list. For the application protocol, provide separate stage splits as
  \code{list(separate = ids1, sharing = ids2)}, each a list with one vector per trial.
  Ordinary explicit folds apply to all stages. Ignored when all penalties are fixed.}
  \item{seed}{Simulation replicate seed for local randomization. NULL uses the current random stream. The application protocol needs a seed or explicit folds.}
  \item{maxit}{Maximum iterations per optimizer call. NULL uses 100 for the published protocols and 1000 for enhanced fits. For \code{"ramp"}, this also
  limits the number of outer difference-of-convex updates.}
  \item{loss}{Margin loss for weighted classification. The default is
  the published Huberized hinge. See \code{\link{itr_loss}} for all nine
  choices. For Q-learning, omit this argument.}
  \item{alpha}{Linear slope penalty mixing parameter from 0 (ridge)
  to 1 (lasso). Defaults to 1 for the two lasso presets and 0 otherwise.
  Positive values require a linear classification rule with
  \code{"huber"}, \code{"squared_hinge"}, \code{"l2"}, \code{"logit"},
  \code{"exponential"} or \code{"dwd"}.}
  \item{ramp_width}{Positive width of the linear transition for
  \code{"ramp"} only. The transition for \code{"smooth_ramp"} is fixed
  between -1 and 1.}
  \item{kernel}{Use a linear rule or a Gaussian radial basis function (RBF).}
  \item{bandwidth}{For RBF, one positive width or two in study order or
  named by study. NULL uses the full training trial median pairwise distance
  for the Biometrics protocol and training-fold medians for enhanced fits.}
  \item{formula}{Optional additive formula such as \code{Y ~ age + sex + EEG1}.
  Use bare names with a response. Omit \code{covariates} when using a formula.
  Compute interactions and transformations separately. The dot shortcut
  is excluded to avoid including treatment or identifiers.}
  \item{standardize}{If TRUE, center and divide each encoded covariate by
  its training sample standard deviation separately by trial and training
  fold. A constant covariate in a resample has zero slope.
  Default FALSE preserves the original fit.}
  \item{nuisance_lambda}{Nonnegative fixed ridge penalty on standardized
  nuisance slopes. Zero uses unpenalized regression. Independent of lambda.}
  \item{crossfit}{Positive integer. One uses in-sample nuisance residuals.
  Larger values predict held-out nuisance folds inside each training split.
  These options apply to SepL, IntLS, IntLF, RWL and AOL. Bootstrap copies
  stay in one nuisance group. Use positive nuisance_lambda for wide designs.}
  \item{crossfit_seed}{Local nonnegative integer seed for stratified nuisance folds.}
  \item{protocol}{Use the published simulation conventions (default), the
  submitted two-trial linear application conventions, or the enhanced
  settings for extensions. Standalone OWL, RWL, AOL or Q, other losses, nonzero
  alpha, estimated propensities, standardization, nuisance ridge and cross-fitting automatically
  use enhanced mode when protocol is omitted. Explicit incompatible
  published protocols produce an error.}
  \item{start}{Initial coefficients for iterative integrative fits.
  The default \code{"previous"} starts IntLS from the target study's SepL
  coefficients and IntLF from IntLS. Use \code{"zero"} to start both at
  zero or \code{"SepL"} to start both directly from SepL. SepL always
  starts at zero. In the enhanced protocol, \code{start} applies only
  to the final fits. Tuning folds use zero starting coefficients for
  solvers that accept an initial vector.
  Omit for \code{"hinge"}, \code{"ramp"} and squared loss with ridge.}
  \item{donor}{A linear SepL summary from \code{\link{export_itr}} or
  \code{\link{itr_rule}}. Supply a single target trial. This selects IntLS.}
}
\details{
Separate learning (SepL) fits a decision function in each trial. It removes a
weighted linear main effect using weights \eqn{(1-p)/p}, where \eqn{p} is the
probability of the observed assignment. It minimizes the chosen margin loss
with weights \eqn{|r|/p} for residual \eqn{r}, labels \eqn{A\,\mathrm{sign}(r)}
and slope penalty \eqn{\lambda ((1-\alpha)\sum b_j^2 + \alpha\sum |b_j|)}.
The default Huberized hinge is zero above 1,
\eqn{(1-u)^2/4} on \eqn{[-1,1]}, and \eqn{-u} below -1.

When \code{crossfit} exceeds one, each training split is subdivided
into folds stratified by treatment. Each baseline regression uses only
the other folds to normalize its weights, center and scale its covariates,
and fit the slopes and intercept. With weights normalized to sum to one,
the objective is the weighted sum of squared residuals plus
\code{nuisance_lambda} times the sum of squared standardized slopes.
The intercept is unpenalized. RWL uses weights proportional to
\eqn{1/p}. AOL fits an unweighted regression in each arm. For IntLS
and IntLF the same folds apply to the baseline regression of the adjusted
outcome. Cross-fitting leaves the order of learning the rules unchanged.

Simple integrative learning (IntLS) uses the other trial's fitted SepL
rule as a summary. It adds \eqn{\kappa p\,\mathrm{sign}(A f_{other}(X))} to the outcome
before refitting the nuisance regression. Full integrative learning
(IntLF) also uses individual-level data from the other trial. For each
participant in that trial, it computes the two decision scores from
baseline covariates and applies the loss to their product. Both methods
hold the other trial's SepL rule fixed. Multiplying its scores by a
positive constant leaves the IntLS adjustment unchanged but can change
the IntLF fit.
When standardizing, a score uses its own trial's transformation on both
populations. Provide covariates in harmonized units. To fit IntLF,
\code{fit_itr()} needs covariates, treatment assignments and outcomes
from both trials to estimate their separate rules. If only the other
trial's fitted linear rule is available, use IntLS with \code{donor}.

The Gaussian kernel is \eqn{K(x,z)=\exp(-\|x-z\|^2/s^2)}, with
bandwidth \eqn{s}. The fitted score is an intercept plus a weighted
sum of kernels. The main-effect regression remains linear. Gaussian fits
retain training covariates as kernel centers and require quadratic memory.

Each trial tunes one penalty per stage by maximizing the equally weighted
mean of fold-specific normalized inverse probability weighted values.
Fixed penalties skip tuning. A candidate must have matches in every fold.
The input order of the trials matters for the published random streams.
\describe{
  \item{\code{biometrics}}{For each trial, sample fold labels independently
  with replacement using the replicate seed plus 666 or 6666. Reuse
  that trial's labels at each stage. For the linear rule use the grids
  in the usage above. For \code{kernel = "rbf"}, the defaults become
  \code{lambda = c(.0001, .001, .01, .1, .2)} and
  \code{kappa = c(0, .05, .1, .2, .5, 1, 1.5)}. Use the original direct
  Gaussian expansion with a full-trial bandwidth, even in tuning.}
  \item{\code{application}}{For two linear trials the default grids are
  \code{lambda = c(.01, .02, .05, .1, .2, .5)} and
  \code{kappa = c(0, .1, .2, .5, 1, 1.5, 2)}. Draw the two SepL fold
  vectors successively from the seed plus 666. Restart that stream for
  each trial at the borrowing stages. Supply already prepared training data.}
  \item{\code{enhanced}}{Use treatment-stratified folds, a sorted grid
  and the smallest penalty within \eqn{10^{-12}\max(1,|v|)} of the highest
  validation value \eqn{v}. Reuse the preceding fit exactly at zero added
  penalty. Use fold-specific widths and positive Gram eigenvalues above
  a relative cutoff of \eqn{10^{-12}} for Gaussian fits. Internal rescaling
  can improve numerical conditioning without changing penalty units.}
}
Both published protocols use the first strict maximum in the supplied
grid and refit even at zero additional penalty. A zero validation score
matches neither arm in these protocols. Prediction always assigns zero
to the alternative. Explicit grids override the defaults, and
\code{kappa2} defaults to the selected grid for \code{kappa}.
A published random split can be empty or lack an arm in training.
In that event supply a different seed or valid folds.

Both published protocols preserve the original initialization by default.
Each IntLS and IntLF tuning fold starts from the preceding stage fitted
to the full target trial. Held-out outcomes can influence these starting
values. The effect on penalty selection when BFGS stops early has not
been measured. With \code{protocol = "enhanced"}, starting coefficients
in each tuning fold are independent of the full-trial fit.
Use the fold values for tuning and estimate performance on independent
participants or in the outer folds of \code{\link{cv_itr}}.

The published Gaussian solver warns when the BFGS iteration cap is
reached and retains the finite iterate for reproducibility. Check
\code{iteration_limits} and repeat with a larger \code{maxit} to assess
sensitivity.
}
\value{
An \code{itr_fit} object with the column specification, trial sizes, arm
labels, fitted methods, \code{protocol}, \code{folds} (SepL),
\code{sharing_folds} and \code{models}. For each study
and method, \code{models} contains \code{beta}, the selected stage
\code{penalty}, objective, solver, work count, candidate grid and
fold values (NULL for fixed penalties). Work counts indicate function
evaluations for quasi-Newton solvers, one solve for QR or total interior
iterations for \code{"hinge"} and \code{"ramp"}. The \code{"ramp"}
fit also includes \code{dc_steps}.
Published fits record the full-data BFGS \code{convergence} code,
\code{gradient_max} (largest absolute gradient component), and
\code{iteration_limits} including tuning fits. The top-level count
sums across trials and stages. RBF models store the fitted bandwidths and training centers. Linear
models do not store the training covariates. The object also records
\code{maxit} and two fingerprints of each training trial.
\code{training_id} checks original row order for bootstrap resampling.
\code{cohort_id} allows evaluation checks to detect complete copies after
row reordering. Neither fingerprint detects partial overlap.
For integrative fits, \code{start} records the initialization option.
With estimated assignment, \code{propensity} contains one fitted model per
study. See \code{\link{propensity_scores}} for diagnostics.
The scaling maps are available
in \code{scaling}. Linear \code{coef()} returns coefficients on the original
scale while the stored stage vectors use the fitting scale.
}
\references{
Bian, Y., Zeng, D., Yang, H.-J., Williams, L. M., & Wang, Y. (2026).
Integrative learning of individualized treatment rules from multiple
studies with partially overlapping treatments.
\emph{Biometrics, 82}(2), ujag083. \doi{10.1093/biomtc/ujag083}.
}
\seealso{\code{\link{simulate_itr}}, \code{\link{predict.itr_fit}},
\code{\link{evaluate_itr}}, \code{\link{bootstrap_itr}}}
\examples{
training <- simulate_itr(seed = 1235)
fit <- fit_itr(training)
summary(fit)
coef(fit, method = "IntLS")
test <- simulate_itr(200, seed = 77)
evaluate_itr(fit, test)
}
