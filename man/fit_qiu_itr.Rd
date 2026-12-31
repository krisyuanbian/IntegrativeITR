\name{fit_qiu_itr}
\alias{fit_qiu_itr}
\title{Learn a rule from trials that measure different covariates}
\description{
Fit a linear treatment rule for one trial using information from a
second trial that compares the same two treatments. The approach of
Qiu, Zeng and Wang (2024) allows one trial to measure additional
covariates, such as a biomarker.
}
\usage{
fit_qiu_itr(data, covariates, donor, donor_covariates, lambda,
            auxiliary = NULL, penalty = 0.05,
            loss = c("hinge", "ramp"), ramp_width = 1,
            weighting = c("benefit", "equal"), folds = 5L, seed = 1235L)
}
\arguments{
\item{data}{Target trial data frame with one row per participant,
numeric treatment \code{A} coded as -1 or +1, outcome \code{Y}
(higher is better), and \code{p}, the probability of receiving the
treatment actually assigned.}
\item{covariates}{Names of the numeric baseline covariates available
when applying the target rule.}
\item{donor}{Independent training data from the other trial, with
\code{A}, \code{Y} and \code{p} defined as in \code{data}. Use the
same treatment coding and covariate units in both trials.}
\item{donor_covariates}{Names of the donor trial's numeric covariates.
One trial's covariate set must include the other's.}
\item{lambda}{A nonnegative sharing weight or a vector of candidates
for cross-validation. Zero gives the target rule without borrowing.}
\item{auxiliary}{When the donor trial measures additional covariates,
supply a separate sample from that trial with the donor covariates,
\code{A} and \code{p}. You can omit the outcomes. If supplied, finite
outcomes help identify the same sample during evaluation. They play
no part in fitting the rule.
Keep this sample independent of \code{donor} and \code{data}.
Otherwise leave \code{auxiliary} as \code{NULL}.}
\item{penalty}{One positive ridge penalty for the slopes of the target
and donor rules. The intercept is unpenalized.}
\item{loss}{Use weighted hinge loss (the default) or a residual-weighted
ramp fit based on asymptotically best linear O-learning (ABLO).}
\item{ramp_width}{Positive width of the linear part of the ramp.
See \code{\link{itr_loss}}.}
\item{weighting}{Use the estimated benefit of the donor rule
(\code{"benefit"}, Int-Ben) or assign a weight of one to every donor
recommendation (\code{"equal"}, Int-Equal).}
\item{folds}{Number of target folds for tuning \code{lambda}, or one
integer fold label per target observation, numbered from 1.}
\item{seed}{Seed for generating the target folds. With a single sharing
weight there is no cross-validation.}
}
\details{
In each sample, use the probability of the treatment received. For
example, if 80\% of patients are assigned to +1, use \code{p = 0.8}
for +1 and \code{p = 0.2} for -1. If both treatment arms have constant
probabilities that do not sum to one, the function issues a warning.

The donor trial supplies a fitted rule and an estimate of the benefit
of following that rule instead of reversing its recommendation.
A linear outcome regression with treatment-by-covariate interactions
estimates this signed benefit. A negative estimate favors reversing
the donor recommendation. Benefit weighting requires a full-rank
design in each donor arm. Equal weighting skips this regression.

When the target trial measures all donor covariates, equation (3)
adjusts each target outcome using the donor recommendation and benefit.
When the donor trial measures additional covariates, equation (4)
applies the donor rule to \code{auxiliary} and uses these records
alongside the target data to train a rule with only the target covariates.
In either direction, new patients need only the target covariates.

With \code{loss = "ramp"}, the package subtracts a pooled least squares
prediction from the observed outcomes in each trial before sharing.
This adapts the ABLO procedure of Qiu et al. (2018) using a linear
baseline in place of bagged trees. The optimizer starts with a hinge
fit and iteratively minimizes convex upper bounds on the ramp
objective. As the ramp loss is nonconvex, the solution can depend
on the starting point. The default hinge fit uses the original outcomes.

With several sharing weights, each target training split refits its
own baseline (for ramp loss) and treatment rule. The independent donor
fit is reused. The package selects the smallest weight with the highest
mean validation value across folds, using the original target outcomes.
Candidates without a treatment match in every fold are excluded.
The final fit uses the entire target sample.

Sharing relies on comparable treatment effects across trial populations.
For evaluation, use independent target participants who contributed to
none of the fitting or tuning steps. When you request confidence intervals,
\code{\link{evaluate_itr}} checks for copies of the target, donor and
auxiliary samples. Without auxiliary outcomes, the check compares the
shared covariates, treatment and assignment probability. Distinct
samples can match on these fields, and partial overlap can go undetected.
}
\value{
An \code{itr_related} object inheriting from \code{itr_rule}.
\code{beta} contains the named target coefficients including the
intercept. \code{objective} is the fitted penalized loss.
\code{settings$lambda} is the selected sharing weight and
\code{settings$cv_value} gives the mean validation value for each
candidate, or \code{NULL} when the weight was fixed.
\code{predict(fit, newdata)} returns scores and
\code{predict(fit, newdata, type = "rule")} recommends +1 for positive
scores and -1 otherwise. See \code{\link{fit_gao_itr}} for the
\code{coef} and \code{print} methods and \code{\link{evaluate_itr}}
to estimate value on a new sample.
}
\references{
Qiu, X., Zeng, D., and Wang, Y. (2018). Estimation and evaluation of
linear individualized treatment rules to guarantee performance.
\emph{Biometrics} 74, 517--528. \doi{10.1111/biom.12773}

Qiu, X., Zeng, D., and Wang, Y. (2024). Integrative learning to combine
individualized treatment rules from multiple randomized trials.
In Y. Zhao and D.-G. Chen (eds.), \emph{Statistics in Precision Health},
pp. 203--228. Springer. \doi{10.1007/978-3-031-50690-1_8}
}
\seealso{\code{\link{fit_itr}}, \code{\link{predict.itr_rule}}}
\examples{
set.seed(781)
trial <- function(n) {
  z <- runif(n, -1, 1)
  w <- runif(n, -1, 1)
  A <- sample(c(-1, 1), n, replace = TRUE)
  Y <- 2 + z / 2 + A * (z + w / 2) + runif(n, -0.4, 0.4)
  data.frame(z, w, A, Y, p = 0.5)
}
rich <- trial(120)
simple <- trial(100)[c("z", "A", "Y", "p")]

# The target trial measures both severity (z) and a biomarker (w).
both <- fit_qiu_itr(rich, c("z", "w"), simple, "z", lambda = 0.2)
predict(both, data.frame(z = 0.1, w = -0.8), type = "rule")

# The target trial measures only severity.
extra <- trial(80)[c("z", "w", "A", "p")]
one <- fit_qiu_itr(simple, "z", rich, c("z", "w"), lambda = 0.2,
                   auxiliary = extra)
predict(one, data.frame(z = c(-0.3, 0.7)), type = "rule")

# Let validation in the target study determine how much to share.
tuned <- fit_qiu_itr(rich, c("z", "w"), simple, "z",
                     lambda = c(0, 0.25, 0.5, 1, 2), loss = "ramp",
                     penalty = 0.005)
tuned$settings$cv_value
tuned$settings$lambda
}
