\name{propensity_model}
\alias{propensity_model}
\alias{propensity_scores}
\title{Estimate and inspect treatment probabilities in observational studies}
\description{
Specify a logistic model for the probability of receiving the shared
treatment. IntegrativeITR fits it separately in each study. Inspect
overlap in the training data or obtain probabilities for new participants.
}
\usage{
propensity_model(formula, method = c("logistic", "lasso", "ridge"),
                 folds = 3L, seed = 1235L)

propensity_scores(object, newdata = NULL, study = NULL)
}
\arguments{
\item{formula}{A one-sided formula of additive baseline column names,
such as \code{~ age + severity + comorbidity}. Use numeric variables
or factors. Include measured confounders. Exclude outcomes, treatments
and post-treatment variables. Precompute any additional terms.}
\item{method}{Ordinary logistic regression, lasso logistic regression
or ridge logistic regression. Lasso and ridge require \pkg{glmnet}.}
\item{folds}{At least three folds for choosing the logistic penalty.
Every training split needs at least this many distinct participants
in each arm. Ignored for ordinary logistic regression.}
\item{seed}{Local seed for stratified penalty selection.}
\item{object}{An \code{itr_fit} obtained with a propensity model.}
\item{newdata}{One data frame with baseline assignment covariates and
the observed treatment. No outcomes are needed. Omit for training diagnostics.}
\item{study}{Study name or index. Required with \code{newdata} for a
two-study fit. Omit for a summary of all studies.}
}
\details{
In a randomized trial, use the known assignment probabilities. For an
observational study, pass the result of \code{propensity_model()} as
\code{probability} in \code{\link{fit_itr}}, \code{\link{fit_single_itr}}
or \code{\link{cv_itr}}. A one-sided formula alone selects ordinary
logistic regression. Specify rule covariates explicitly. The assignment
model can include additional variables. Both studies use the same
assignment covariate names and separate coefficients.

With \eqn{q(x) = P(T = B | X = x)}, the observed treatment probability
is \eqn{q(x)} for B and \eqn{1-q(x)} for the alternative. Specify B with
\code{positive_treatment} in \code{fit_single_itr()} or
\code{shared_treatment} in \code{fit_itr()}. Lasso and ridge select
\code{lambda.min} by binomial deviance using \code{cv.glmnet}.
This penalty is separate from the penalties used to fit the rule.

Estimated probabilities use the enhanced protocol. Each tuning split
fits the assignment model on its training rows and scores both parts of
the split. Nested validation refits the model inside the inner and outer
splits. Bootstrap resampling refits the model and keeps copies of the
same participant together during penalty selection. The final model is
fit on the full training study and reused for independent evaluation.
The \code{crossfit} argument controls the outcome regressions only.

Check the distributions of shared-treatment probabilities by arm,
the largest inverse weights and the effective sample sizes. A range
alone cannot establish overlap. Values outside [0.01, 0.99] trigger a
warning on the full training sample and when scoring new participants.
Probabilities are never clipped. Zero or one causes an error.
Separation, unsupported factor levels or collinearity can prevent a fit.

A causal interpretation requires consistency, no unmeasured confounding
conditional on the adjustment variables, and positive probability of each
arm for relevant profiles. The assignment model must be appropriate for
the evaluation population. \code{\link{evaluate_itr}} uses normalized
inverse probability weighting. Its intervals and those from
\code{\link{gain_itr}} condition on the fitted models and omit uncertainty
in the estimated probabilities. For Q-learning the assignment model enters
value estimation only. Include the confounders in the outcome model too.
}
\value{
\code{propensity_model} returns a specification without training data.
Without \code{newdata}, \code{propensity_scores} returns a data frame
by study and arm giving sample size, the range of shared-arm probabilities,
the maximum inverse weight and effective sample size
\eqn{(\sum w)^2/\sum w^2}. With \code{newdata} it returns one row per
participant with \code{shared_probability}, \code{observed_probability}
and \code{weight} (the reciprocal of the observed probability).
}
\references{
Bian Y, Zeng D, Yang HJ, Williams LM, Wang Y (2026).
Integrative learning of individualized treatment rules from multiple
studies with partially overlapping treatments. \emph{Biometrics} 82,
ujag083, Sections 2.1 and 2.2. \doi{10.1093/biomtc/ujag083}
}
\examples{
set.seed(27)
x <- rnorm(200)
z <- rnorm(200)
A <- ifelse(runif(200) < plogis(0.4 * z), "B", "A")
Y <- z + ifelse(A == "B", x, -x) + rnorm(200)
d <- data.frame(x, z, A, Y)
fit <- fit_single_itr(d[1:150, ], Y ~ x, positive_treatment = "B",
                      probability = ~ x + z, lambda = .05)
propensity_scores(fit)
head(propensity_scores(fit, d[151:200, ]))
evaluate_itr(fit, d[151:200, ])
}
