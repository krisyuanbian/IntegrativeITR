\name{export_itr}
\alias{export_itr}
\alias{itr_rule}
\alias{predict.itr_rule}
\title{Share a fitted linear rule for simple integrative learning (IntLS)}
\description{Create a linear SepL scoring rule from a fitted model or
from named external coefficients. Use this summary as the donor rule in IntLS.}
\usage{
export_itr(object, study = 1L)
itr_rule(coefficients, shared_treatment = 1, center = NULL, scale = NULL)
\method{predict}{itr_rule}(object, newdata, type = c("score", "rule"), ...)
}
\arguments{
  \item{object}{For export, a linear fit from \code{\link{fit_itr}}.
  For prediction, a linear rule from \code{export_itr} or \code{itr_rule}.}
  \item{study}{Name or index of the donor trial.}
  \item{coefficients}{Named finite numeric vector starting with
  \code{(Intercept)}. Each remaining name identifies one numeric covariate.}
  \item{shared_treatment}{Shared arm label. A positive score must favor this arm.}
  \item{center, scale}{Optional named training means and positive divisors
  for every slope, supplied together for coefficients on standardized covariates.
  Omit both when supplying coefficients in original units.}
  \item{newdata}{A data frame with the original baseline columns in the
  agreed units, before any scaling done by the fitted model.}
  \item{type}{Return the donor's continuous score or signed recommendation.}
  \item{...}{Reserved for compatibility with \code{predict}.}
}
\details{
The export always uses SepL, even when IntLS or IntLF is fitted.
The receiver supplies the same covariate names, measurement units, factor
coding and shared arm. The package checks names and coding. The investigators
must agree on units, outcome direction and score orientation.
Use \code{export_itr} to include factor metadata automatically.
Only a linear donor is supported. A Gaussian fit stores training profiles.
Check sharing permissions before transmitting even summary information.
A supplied donor should have been estimated independently of the target.

Before fitting IntLS, compare scores at both sites on the same invented
profiles. At the sender use \code{predict(fit, profiles, study,
method = "SepL", type = "score")}. At the receiver use
\code{predict(rule, profiles)}. Check the shared arm separately.
Matching scores verify the scoring calculation on those profiles only.
To reproduce a joint fit, use the same trial-specific folds. A standalone
trial uses the first trial's seed offset in the Biometrics protocol.
}
\value{\code{export_itr} and \code{itr_rule} return an \code{itr_rule}
containing coefficients, shared label, preprocessing
map, covariate names and factor levels. It contains no training rows,
tuning splits or formula environment. Review covariate and level labels
before exchange because they can themselves be sensitive.

\code{predict} returns one numeric value per profile. With
\code{type = "rule"}, positive scores return 1 for the shared arm.
All other scores return -1 for the donor's alternative. The rule has no
label for that alternative.}
\examples{
d <- simulate_itr(80, p = 3, seed = 315)
external <- fit_itr(d[[2]], Y ~ X1 + X2, standardize = TRUE)
rule <- export_itr(external)
profiles <- data.frame(X1 = c(-1, 0, 1), X2 = c(0, 1, -1))
sent <- predict(external, profiles, type = "score", method = "SepL")
stopifnot(max(abs(predict(rule, profiles) - sent)) < 1e-10)
target <- fit_itr(d[[1]], Y ~ X1 + X2, donor = rule)
summary(target)
manual <- itr_rule(c("(Intercept)" = 0.1, X1 = 0.2, X2 = -0.4))
}
