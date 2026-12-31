\name{fit_single_itr}
\alias{fit_single_itr}
\title{Learn a treatment rule from one study}
\description{Learn a rule for choosing between two treatments using
one randomized trial or observational study. This function calls \code{\link{fit_itr}} with
a single data frame.}
\usage{
fit_single_itr(data, outcome = "Y", treatment = "A",
               positive_treatment = 1, covariates = NULL,
               probability = 0.5,
               method = c("SepL", "OWL", "RWL", "AOL", "Q"), ...)
}
\arguments{
\item{data}{Data frame with one row per independent participant.}
\item{outcome}{Outcome column name or additive formula. Higher outcomes are better.}
\item{treatment}{Treatment column name.}
\item{positive_treatment}{Label of the treatment coded as +1, such as
\code{"B"}. The other treatment is coded as -1. By default,
\code{predict()} returns the original treatment labels.}
\item{covariates}{Baseline covariate column names. Specify these explicitly to
exclude identifiers and post-treatment variables.}
\item{probability}{Randomization probability of the observed arm or the
name of the column containing it. For an observational study, give a
one-sided formula or \code{\link{propensity_model}}.}
\item{method}{Choose separate learning (\code{SepL}), outcome weighted learning
(\code{OWL}), residual weighted learning (\code{RWL}), augmented outcome
weighted learning (\code{AOL}) or single-stage Q-learning (\code{Q}).}
\item{...}{Named options for \code{\link{fit_itr}}, including \code{formula},
\code{standardize}, \code{lambda}, \code{loss}, \code{kernel}, and
\code{folds}. For fixed folds supply one fold vector (optionally wrapped in a list).
No donor is used.}
}
\details{
Let A be +1 for the specified arm and -1 otherwise, and p the probability
of the observed arm. Each weighting method fits the sign of a contrast contribution
with its absolute magnitude as weight. The loss and penalty are separate
choices. The default loss is Huberized hinge.
\describe{
\item{SepL}{Learn from this trial alone using a weighted regression
across the two treatment arms. The regression uses weights (1-p)/p.
This is the direct weighted-regression formulation of augmented outcome
weighted learning described by Zhou and Kosorok (2017). It is also the separate learning rule used for each study
in Bian et al. (2026).}
\item{OWL}{Use A times Y divided by p. Rewards must be nonnegative.
Adding a constant can change the fitted rule. No automatic shift is made.}
\item{RWL}{Replace Y by the residual from a pooled linear regression with
weights 1/p. With equal randomization this fit agrees with the SepL
regression up to numerical precision.}
\item{AOL}{Fit separate ordinary linear regressions in each arm. Use the
predicted positive-arm mean minus the negative-arm mean, plus A times
the observed-arm residual divided by p. Without ridge, each arm must have full column
rank and positive residual degrees of freedom in every training split.}
}
SepL and AOL estimate the same adjustment in different ways. Their
recommendations can differ in finite samples.
The choice of loss is independent of the weighting
method. To use the loss from the original OWL paper, choose
\code{method = "OWL", loss = "hinge"}. For the smoothed ramp loss
in Zhou et al. (2017), choose \code{method = "RWL",
loss = "smooth_ramp"}. This selects the published loss while retaining
the package's fitting and tuning procedures. The \code{"ramp"} option
has a linear transition. See \code{\link{itr_loss}} for the differences.

For \code{method = "Q"}, fit two outcome regressions with separate
intercepts. Each minimizes arm-specific mean squared error plus lambda
times the squared slope norm. The score is the fitted mean for the
specified arm minus that for the other arm. Only the difference is retained.
Use a positive lambda for rank-deficient designs or RBF fits. Q supports
ridge only and uses squared outcome error. The same lambda applies to
both arms and is selected by held-out rule value. Assignment probabilities
enter value estimation only. For observational Q-learning include measured
confounders in the outcome regressions.

For the weighting methods, nuisance models are re-estimated within each training fold. By default they use
in-sample residuals. Set \code{crossfit = 3} to generate out-of-fold
nuisance predictions and \code{nuisance_lambda = 0.1} to regularize
standardized nuisance slopes. See \code{\link{fit_itr}} for details.
The rule may use a Gaussian kernel while nuisance models remain linear.
For nonconstant rewards, the single-stage hinge and squared-loss paths of
DTRlearn2 2.1's \code{owl()} first residualize the outcome, even with
\code{res.lasso = FALSE}. The latter uses ordinary least squares. Raw OWL
here uses no baseline. The unregularized RWL baseline agrees with ordinary
least squares at equal allocation but generally differs at unequal allocation.
Use independent data to evaluate the selected rule.

For an example of fitting all five methods and selecting a rule, see
\code{vignette("single-trial", package = "IntegrativeITR")}.
}
\value{An \code{itr_fit} with one study. Use \code{predict} without a
study index and \code{\link{evaluate_itr}} with independent trial data.}
\references{
Bian Y, Zeng D, Yang HJ, Williams LM, Wang Y (2026).
Integrative learning of individualized treatment rules from multiple
studies with partially overlapping treatments.
\emph{Biometrics} 82, ujag083. \doi{10.1093/biomtc/ujag083}

Zhao Y, Zeng D, Rush AJ, Kosorok MR (2012).
Estimating individualized treatment rules using outcome weighted learning.
\emph{Journal of the American Statistical Association} 107, 1106--1118.
\doi{10.1080/01621459.2012.695674}

Zhou X, Mayer-Hamblett N, Khan U, Kosorok MR (2017).
Residual weighted learning for estimating individualized treatment rules.
\emph{Journal of the American Statistical Association} 112, 169--187.
\doi{10.1080/01621459.2015.1093947}

Zhou X, Kosorok MR (2017). Augmented outcome-weighted learning for
optimal treatment regimes. \href{https://arxiv.org/abs/1711.10654}{arXiv:1711.10654}.

Chakraborty B, Murphy SA (2014). Dynamic treatment regimes.
\emph{Annual Review of Statistics and Its Application} 1, 447--464.
\doi{10.1146/annurev-statistics-022513-115553}
}
\examples{
trial <- simulate_itr(c(80, 80), seed = 21)[[1]]
test <- simulate_itr(c(100, 100), seed = 22)[[1]]
fit <- fit_single_itr(trial, positive_treatment = 1, lambda = c(0.02, 0.1))
head(predict(fit, test))
evaluate_itr(fit, test)
}
