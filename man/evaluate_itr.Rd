\name{evaluate_itr}
\alias{evaluate_itr}
\title{Estimate rule value and benefit in independent samples}
\description{Compare fitted rules within each study.}
\usage{
evaluate_itr(object, studies, methods = object$methods, outcome = object$spec$outcome,
             conf_level = NULL)
}
\arguments{
  \item{object}{A fit from \code{\link{fit_itr}}, \code{\link{fit_single_itr}},
  \code{\link{fit_gao_itr}} or \code{\link{fit_qiu_itr}}, or a refitted
  \code{\link{cv_itr}} result.}
  \item{studies}{Held-out data frames (one for each fitted trial) in training order or with matching
  study names. Include the observed outcome, treatment, covariates and any
  assignment probability column used for training.}
  \item{methods}{Fitted methods to compare on the same observations.
  Omit for \code{cv_itr} to evaluate the final winner in each trial.}
  \item{conf_level}{Optional pointwise normal confidence level strictly
  between zero and one. NULL returns point estimates only.}
  \item{outcome}{Evaluation outcome column. Higher is better.}
}
\details{
For an observational fit, supply the same baseline assignment covariates
used during training. The function applies the fitted study-specific
propensity model. Intervals condition on these estimates. See
\code{\link{propensity_model}} for assumptions and limitations.

Value is the sum of observed rewards divided by their assignment
probabilities among matches, divided by the sum of inverse probabilities
in the same group. The opposite rule uses the nonmatches with a separate
normalization. Empty groups produce NA and a warning. Use data independent
of model fitting, covariate selection and penalty tuning.
When you request intervals, the function checks for complete copies of
the training samples, even if rows are reordered. For \code{fit_qiu_itr()},
the check also covers donor and auxiliary samples using the covariates
shared with the target trial. If auxiliary outcomes were unavailable,
the check uses the shared covariates, treatment and assignment probability.
With discrete covariates, distinct samples can match on these fields.
The check cannot detect partial overlap or establish independence.
Refitted \code{cv_itr} objects also check point estimates. Other fits
allow descriptive in-sample point estimates without intervals.

For a fixed rule and independent rows with known assignment probabilities,
let \eqn{W_i} equal the match indicator divided by the observed-arm
probability. The estimated influence for value \eqn{V} is
\eqn{W_i (Y_i - V) / \bar{W}}. The opposite rule uses the same formula
with its own weights and value. Benefit uses
the difference of the two influences. Standard errors use their sample
standard deviation divided by the square root of sample size. Intervals
exclude training uncertainty and may be unreliable with few matches.
}
\value{
A data frame with study, method, sample size, number of matches, value,
opposite-rule value, benefit (value minus opposite), fraction choosing
the shared or positive arm and fraction differing from SepL (NA when SepL was not fitted).
For \code{cv_itr}, a candidate column identifies the winner. Its
comparator is the designated SepL candidate if a minimum gain was specified,
otherwise the winner's own SepL stage.
If requested, also returns the level, effective group sizes (squared sum
of weights over sum of squares), standard errors and lower and upper
limits for value, opposite and benefit. Intervals require at least two
observations per contributing group.
}
\examples{
fit <- fit_itr(simulate_itr(seed = 78), lambda = 0.02, kappa = 0.1)
evaluate_itr(fit, simulate_itr(200, seed = 162))
}
