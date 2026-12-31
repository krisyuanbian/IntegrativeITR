\name{agreement_itr}
\alias{agreement_itr}
\title{Compare two rules on the decision to use the shared treatment}
\description{
Apply the target and donor rules to the same individual-level data
and count how often they agree about using the shared treatment.
The comparison requires only each participant's baseline covariates.
}
\usage{
agreement_itr(object, profiles)
}
\arguments{
  \item{object}{A two-trial fit from \code{\link{fit_itr}} or a
  single target fitted with a linear donor rule.}
  \item{profiles}{A list of data frames of baseline covariates, one per target trial
  in training order. Named lists are aligned by study name. For a single
  target a data frame is sufficient. Use the original covariate units.}
}
\details{
For each trial, the donor's SepL rule stays fixed while the target
advances through its fitted stages. With an external rule the donor
is the supplied score. Each rule applies its own preprocessing.
A strictly positive score chooses the shared arm. A zero score selects
the corresponding alternative in a prediction, even though a zero
donor score contributes no signed reward adjustment during fitting.

Suppose Study 1 compares A with B and Study 2 compares B with C.
If the first rule recommends A and the second recommends C, both
rules agree about avoiding B. This tells us nothing about the relative
benefits of A and C. Agreement depends on the distribution of covariates
and can be high when both rules almost always pick one side. It neither
establishes a benefit from borrowing nor tests population overlap.
Evaluate gains with \code{\link{gain_itr}} on independent participants.
}
\value{A data frame with one row per target study and fitted method.
The four counts \code{both_shared}, \code{target_only},
\code{donor_only} and \code{neither_shared} partition the \code{n}
participants according to which rule chooses the shared arm.
\code{agreement} is the fraction on which both or neither choose it.
\code{target_zero} and \code{donor_zero} count exact zero scores.
No individual scores or rows are returned.}
\examples{
d <- simulate_itr(c(90, 140), p = 3, seed = 1235)
test <- simulate_itr(200, p = 3, seed = 525)
fit <- fit_itr(d, lambda = .05, kappa = .3)
x <- lapply(test, function(z) z[c("X1", "X2", "X3")])
agreement_itr(fit, x)
gain_itr(fit, test)
}
