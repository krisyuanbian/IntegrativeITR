\name{observed_probability}
\alias{observed_probability}
\title{Encode the assignment probability of the observed treatment}
\description{Convert shared-arm probabilities to the observed-arm
probabilities used for inverse probability weighting in a two-arm trial.}
\usage{
observed_probability(treatment, shared_probability, shared_treatment = 1)
}
\arguments{
  \item{treatment}{Observed treatment labels for one study.}
  \item{shared_probability}{Probability of assignment to the shared arm,
  either a constant or one value per participant, strictly between zero and one.}
  \item{shared_treatment}{Label of the shared arm.}
}
\value{Numeric probabilities equal to the supplied value for shared-arm
assignments and its complement for alternative assignments.}
\examples{
observed_probability(c("B", "A", "B"), 0.75, shared_treatment = "B")
}
\seealso{\code{\link{fit_itr}}}
