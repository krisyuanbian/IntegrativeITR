\name{plot_itr}
\alias{plot_itr}
\title{Inspect treatment rules, tuning, stability and borrowing gains}
\description{Draw a conditional decision boundary, tuning curve,
coefficient comparison, bootstrap frequency plot or forest plot of paired gains.}
\usage{
plot_itr(object, type = c("boundary", "tuning", "coefficients", "stability", "gain"),
         study = 1L, method = object$method, newdata = NULL,
         vars = NULL, n = 61L,
         reference = c("separate", "previous", "all"),
         conf_level = .95, adjust = c("bonferroni", "none"))
}
\arguments{
  \item{object}{For stability, a \code{\link{bootstrap_itr}} result with profiles.
  For gains, a fit accepted by \code{\link{gain_itr}}, including the refitted
  result of \code{\link{cv_itr}}. For other plots, a fitted treatment rule.}
  \item{type}{The display to draw.}
  \item{study}{Study name or index. Gain plots include all targets.}
  \item{method}{Fitted stage for boundary or tuning plots.}
  \item{newdata}{For a boundary, covariates in the original units.
  For gains, independent evaluation samples including treatments, outcomes
  and any required probability column, as for \code{\link{gain_itr}}.}
  \item{vars}{Two numeric covariate names. Defaults to the first two numeric covariates.}
  \item{n}{Number of grid points per axis, at least two.}
  \item{reference}{For gains, compare each fitted borrowing stage with
  SepL (\code{"separate"}), the preceding stage (\code{"previous"}), or
  all preceding stages (\code{"all"}). Use \code{"separate"} for a
  \code{cv_itr} result.}
  \item{conf_level}{Nominal confidence level for the gain intervals.}
  \item{adjust}{Bonferroni adjustment over all planned comparisons
  or \code{"none"} for pointwise intervals.}
}
\details{
A boundary spans the observed ranges and holds the other numeric covariates
at their medians and factors at their most frequent levels in \code{newdata}.
These combinations may be rare or unobserved. Blue indicates the shared arm.
The tuning curve highlights the selected penalty in orange. A missing
fold value leaves a gap. Use held-out data for performance evaluation.
The coefficient panel compares linear stages on the fitting scale.
The stability panel displays how often successful bootstrap fits select
the shared arm. This frequency does not estimate response probability.

The forest plot titled \emph{Gain from borrowing} shows each method's
estimated value minus its reference value. The dashed line marks zero.
Filled circles and bars show paired estimates and confidence intervals.
Orange marks intervals wholly below zero. When an interval is unavailable,
the plot gives a reason and shows an open circle for any finite estimate.
See \code{\link{gain_itr}} for support checks and interpretation.
}
\value{Invisibly returns a list of grid coordinates, scores and reference
values for a boundary, a data frame for tuning or stability, a matrix
of coefficients, or the full \code{\link{gain_itr}} table for gains.}
\examples{
x <- simulate_itr(80, p = 3, seed = 42)
f <- fit_itr(x, lambda = 0.05, kappa = 0.1)
plot_itr(f, "boundary", newdata = x[[1]])
test <- simulate_itr(300, p = 3, seed = 43)
plot_itr(f, "gain", newdata = test, reference = "all")
}
