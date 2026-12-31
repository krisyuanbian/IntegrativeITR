\name{fit_gao_itr}
\alias{fit_gao_itr}
\alias{coef.itr_related}
\alias{print.itr_related}
\title{Learn a primary treatment rule using rules for secondary outcomes}
\description{
Fit the linear FITR-IntL method of Gao, Wang and Zeng (2024).
For example, a rule for symptom relief can take account of treatment
recommendations based on side effects.
}
\usage{
fit_gao_itr(data, covariates, secondary, omega, mu, lambda = 0.05,
            intercept = FALSE)

\method{coef}{itr_related}(object, ...)
\method{print}{itr_related}(x, ...)
}
\arguments{
\item{data}{A data frame with one row per participant, numeric treatment
\code{A} coded as -1 or +1, primary outcome \code{Y} (higher is better),
and \code{p}, the probability of receiving the treatment actually assigned.
For example, if the trial assigns +1 with probability 0.6, use 0.6
for +1 and 0.4 for -1.}
\item{covariates}{Names of the numeric baseline covariates for the primary rule.
The sample size must exceed the number of covariates plus one.}
\item{secondary}{A numeric vector of scores for one secondary rule or a
numeric matrix or data frame with one column per rule. Supply scores in the same row
order as \code{data}. A positive score favors +1, a negative score favors
-1 and zero contributes no adjustment.}
\item{omega}{One nonnegative weight per secondary rule. Named weights
must match the column names of \code{secondary}. Unnamed weights follow
column order.}
\item{mu}{One nonnegative number controlling how strongly the secondary
rules influence the fit. Use zero to fit the primary rule alone.}
\item{lambda}{One positive ridge penalty on the primary rule's coefficients.}
\item{intercept}{If \code{TRUE}, include an intercept in the decision
score and apply the same ridge penalty to it as to the slopes. This is
the convention used in the authors' linear simulation code. By default
the decision intercept is fixed at zero.}
\item{object, x}{A fit from \code{fit_gao_itr()} or \code{\link{fit_qiu_itr}}.}
\item{...}{Reserved for the \code{coef} and \code{print} methods.}
}
\details{
Specify secondary rules in advance or estimate them on independent data.
For each participant, the adjustment adds \code{mu * p * omega[k]} to
the primary outcome when rule \code{k} favors the assigned treatment
and subtracts the same amount when it favors the other treatment.
The adjustments add up across rules.

Following equation (3), the fit uses the residuals from a linear
regression of the adjusted outcome on the covariates with an intercept.
It then minimizes weighted logistic loss with a linear decision score.
The \code{intercept} argument affects only the decision score. The
baseline regression always includes an intercept. Do not add a constant
column to \code{data}. Only the primary covariates are needed at
prediction time. Agreement with secondary rules does not establish that
secondary outcomes improve.

This implementation uses fixed penalties. It omits FITR-Ramp, nonlinear
kernels and automatic tuning. Reserve independent data for evaluation.
}
\value{
An \code{itr_related} object inheriting from \code{itr_rule}.
\code{beta} contains the named coefficients, including the intercept.
\code{objective} is the fitted penalized loss. \code{coef()} returns
the coefficients. \code{predict(fit, newdata)} returns scores and
\code{predict(fit, newdata, type = "rule")} recommends +1 for positive
scores and -1 otherwise. Use \code{\link{evaluate_itr}} on new participants
to estimate the rule's value.
}
\references{
Gao, D., Wang, Y., and Zeng, D. (2024).
Fusing individualized treatment rules using secondary outcomes.
\emph{Proceedings of Machine Learning Research}, \bold{238}, 712--720.
\url{https://pmc.ncbi.nlm.nih.gov/articles/PMC11450767/}

The authors' simulation code is available at
\url{https://github.com/DqGao/Fused-Individualized-Treatment-Rule}.
}
\seealso{\code{\link{fit_qiu_itr}}, \code{\link{predict.itr_rule}}}
\examples{
set.seed(417)
n <- 120
x1 <- runif(n, -1, 1)
x2 <- runif(n, -1, 1)
A <- ifelse(runif(n) < 0.6, 1, -1)
Y <- x2 + A * (x1 - 0.5 * x2) + rnorm(n)
trial <- data.frame(x1, x2, A, Y, p = ifelse(A == 1, 0.6, 0.4))
scores <- cbind(first = x1 - x2, second = x1 + 0.2 * x2)
fit <- fit_gao_itr(trial, c("x1", "x2"), secondary = scores,
                   omega = c(first = 1, second = 0.5), mu = 0.5)
coef(fit)
new <- data.frame(x1 = c(-0.3, 0.8), x2 = c(0.2, 0.1))
predict(fit, new, type = "rule")
}
