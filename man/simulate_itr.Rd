\name{simulate_itr}
\alias{simulate_itr}
\title{Simulate two randomized trials with related optimal rules}
\description{Generates two trials using the treatment contrasts from Bian et al. (2026).
The default starts with independent uniform draws on (-1, 1) and
constructs the third covariate using the first.}
\usage{
simulate_itr(n = c(100L, 100L), p = 10L, rho = 0.9, sd = 1, seed = NULL,
             scenario = c("linear", "nonlinear"), tau = 2.3,
             distribution = c("uniform", "normal"))
}
\arguments{
  \item{n}{One common size or two trial sizes, each at least two.}
  \item{p}{Number of baseline covariates, at least three. Excludes the intercept.}
  \item{rho}{Multiplier for the second treatment interaction in trial 2.
  Used only for the linear scenario. The supplied value is 0.9.}
  \item{sd}{Nonnegative standard deviation of independent outcome noise.}
  \item{seed}{Optional local random seed. NULL advances the caller's stream.}
  \item{scenario}{Linear treatment interaction or exponential interactions
  from the nonlinear kernel simulation.}
  \item{tau}{Second trial threshold for the nonlinear contrast. The
  original scenarios use 2.3, 2.4 and 2.5.}
  \item{distribution}{Distribution of the independent inputs. The default
  \code{"uniform"} draws each input uniformly on (-1, 1). The optional
  \code{"normal"} uses standard normal inputs for the original training design.}
}
\details{
Write the independent draws as \eqn{U_1,\ldots,U_p}. For either setting,
\eqn{X_3 = 0.8 U_3 + 0.2 U_1} and \eqn{X_j = U_j} for \eqn{j \ne 3}.
Thus \code{X3} is correlated with \code{X1}. With uniform inputs,
\code{X3} remains between -1 and 1 and has more mass near the center.

The package examples use uniform inputs and the same transformation for
training and testing. Use different seeds for the two samples. The original
linear simulation used normal inputs for training and uniform inputs for testing.

Treatment A is randomized equally to +1 (common) and -1 (alternative).
The outcome is a study-specific main effect plus A times the half-contrast
and independent Gaussian noise. The linear half-contrast is
\eqn{0.2 - X_1 - 2 X_2} in study 1 and
\eqn{0.2 - X_1 - 2\rho X_2} in study 2. The nonlinear half-contrast is
\eqn{\exp(X_1)+\exp(X_2)-c}, with \eqn{c=2.2} and \eqn{c=\tau} respectively.
A positive half-contrast favors +1.
}
\value{List of two data frames with numeric covariates X1 through Xp,
treatment A and outcome Y. Small samples may contain just one arm.}
\examples{
d <- simulate_itr(c(80, 120), p = 5, seed = 23)
lapply(d, dim)
}
