\name{borrowing_itr}
\alias{borrowing_itr}
\title{Measure how borrowing changes recommendations and estimated value}
\description{Compare each stage with its separate rule in a common sample.}
\usage{
borrowing_itr(object, studies)
}
\arguments{
  \item{object}{A fitted object from \code{\link{fit_itr}}.}
  \item{studies}{Independent evaluation data for the fitted trials, in
  training order or matched by name.}
}
\details{
Use participants who were excluded from fitting, tuning and method
selection. This function accepts the original training data without
warning, so reusing them can give optimistic estimates. For ordinary
fits, \code{\link{evaluate_itr}} also accepts training data for point
estimates. \code{\link{gain_itr}} rejects recognizable copies of entire
training cohorts, but partial overlap can go undetected.

The reference for each trial is SepL under the same covariate set,
loss, penalty tuning and kernel. Positive gain indicates higher estimated
value after borrowing. Sampling variability can change the sign.
Selected penalties quantify the fitted objective and are not percentages
of information borrowed. Penalty scales can differ across models.
}
\value{A data frame with the study, method, penalties, evaluation size,
match count and effective sample size among matches
\eqn{(\sum w_i)^2/\sum w_i^2}, where weights are inverse observed-arm
probabilities. Value and separate value use the normalized ratios in
\code{\link{evaluate_itr}}. Gain is their difference. Empty matches give NA.
The remaining columns report fractions of all profiles changing assignment,
switching to the shared arm, switching away, and choosing the shared arm.}
\examples{
fit <- fit_itr(simulate_itr(seed = 19), lambda = .05, kappa = .2)
borrowing_itr(fit, simulate_itr(200, seed = 26))
}
