\name{bootstrap_itr}
\alias{bootstrap_itr}
\title{Assess variability by resampling both trials}
\description{Resample independent participants with replacement within
each trial, repeat tuning, and evaluate on out-of-bag observations.}
\usage{
bootstrap_itr(object, studies, B = 100L, seed = 2026L, maxit = NULL,
              profiles = NULL, workers = 1L)
}
\arguments{
  \item{object}{A fit from \code{\link{fit_itr}}.}
  \item{studies}{Original training data in their original row order.}
  \item{B}{Number of independent resampling repetitions, at least two.}
  \item{seed}{Optional local random seed. NULL advances the caller's stream.}
  \item{maxit}{Maximum iterations per optimizer call. NULL inherits
  the original fit's setting.}
  \item{profiles}{Optional covariate data frames, one per fitted trial, at which to
  assess recommendation stability. Defaults to the two training samples
  for RBF and no score summaries for linear models.}
  \item{workers}{Number of local processes for bootstrap jobs. The default
  is serial. Seeds and indices are generated before dispatch.}
}
\details{
The encoded covariates, outcome, assignments and probabilities are checked
against a fingerprint of the original values in order. Models saved before
this check was introduced require refitting. Each trial retains its original size. Copies of a participant use the
same validation fold. Every successful draw refits both trials using
the original loss, penalty mixture, kernel and tuning grids. Automatic
bandwidths and optional covariate standardization are re-estimated
on each resample. Coefficients are returned in the original units.
For single-trial IntLS, draws condition on the fixed donor summary. External preprocessing is not repeated.
Use these summaries to explore stability. Selection, poor overlap and
failed draws can distort uncertainty estimates. This procedure differs
from repeated random training and test splits without replacement.
}
\value{
A list with the fitted method, number of successful draws, original
coefficient estimates, empirical standard deviations, a coefficient
array (term by trial by draw), out-of-bag evaluation rows and errors.
A failed fit has missing coefficients. At least two fits must succeed.
A draw with an empty test study has no evaluation rows. Undefined
out-of-bag ratios are NA.

For the published Gaussian procedure, \code{draw_iteration_limits}
counts BFGS calls reaching \code{maxit} in each completed draw,
including tuning. Failed draws have NA counts. \code{iteration_limits}
sums over completed draws. The function gives one warning for a positive
total, including when using multiple workers. A successful draw can
contain finite estimates that reached the limit. Compare the results
at a larger \code{maxit} to assess sensitivity.

The \code{stability} list gives the mean and standard deviation of the
score and the fraction of successful fits selecting the shared treatment
for each profile. This is a resampling frequency, not an estimate of
response probability. RBF centers vary between draws, so coefficient
arrays, estimates and their standard errors are NULL for RBF rules.
}
\examples{
d <- simulate_itr(seed = 1235)
fit <- fit_itr(d, lambda = 0.02, kappa = 0.1)
# Illustrate output with three resamples.
b <- bootstrap_itr(fit, d, B = 3, seed = 123)
b$se
}
