\name{compare_itr}
\alias{compare_itr}
\title{Compare treatment rules on the same evaluation data}
\description{Compare the final fitted stage of each model within each trial,
using the first model as a reference.}
\usage{
compare_itr(fits, studies, outcome = NULL)
}
\arguments{
  \item{fits}{Named list of at least two models from \code{\link{fit_itr}}.
  Supply the same study names, arms and probability coding.}
  \item{studies}{One independent evaluation sample per fitted trial with the required
  columns for all fitted rules. Named samples are matched by study name.}
  \item{outcome}{Optional common reward column. By default use the same
  training outcome across all fits.}
}
\details{
Use participants who were excluded from fitting, tuning and method
selection. This function accepts the original training data without
warning, so reusing them can give optimistic estimates. For ordinary
fits, \code{\link{evaluate_itr}} also accepts training data for point
estimates. \code{\link{gain_itr}} rejects recognizable copies of entire
training cohorts, but partial overlap can go undetected.

Compare normalized value and benefit on a common outcome scale even when
training losses differ. If these comparisons drive model selection, use
another independent sample or an outer validation loop to estimate final
performance.
}
\value{
One row per fit and study. See \code{\link{evaluate_itr}} for the performance
columns. \code{changed_vs_first} gives the fraction of recommendations that
differ from the reference model in the same trial. \code{value_change}
is the difference in held-out value relative to that model.
}
\examples{
train <- simulate_itr(seed = 713)
test <- simulate_itr(200, seed = 841)
a <- fit_itr(train, lambda = 0.05, kappa = 0.1)
b <- fit_itr(train, lambda = 0.05, kappa = 0.1, loss = "logit")
compare_itr(list(original = a, logistic = b), test)
}
