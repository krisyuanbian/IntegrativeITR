\name{IntegrativeITR-package}
\alias{IntegrativeITR-package}
\alias{IntegrativeITR}
\docType{package}
\title{Learn and evaluate treatment rules for two trials sharing a treatment}
\description{
Suppose Study 1 compares treatments A and B and Study 2 compares B and C.
IntegrativeITR uses information from both randomized trials to learn
an individualized treatment rule (ITR) for each. Given a patient's
baseline covariates, one rule recommends A or B and the other
recommends B or C. Evaluate the rules on independent participants to
estimate whether sharing improves on learning each rule separately.
}
\details{
Start with \code{\link{simulate_itr}} for synthetic trials. For your own
data, supply one data frame per trial with a numeric outcome, an assigned
treatment and comparable baseline covariates. Higher outcomes are better.
Label the shared treatment consistently. For unequal randomization, use
\code{\link{observed_probability}} to calculate the probability of the
treatment each participant received. In observational studies,
\code{\link{propensity_model}} specifies an assignment model for each
study. Inspect the resulting weights with \code{\link{propensity_scores}}.

\code{\link{fit_itr}} fits three stages by default for a pair of trials.
\itemize{
  \item Separate learning (\code{SepL}) uses only the target trial.
  \item Simple integrative learning (\code{IntLS}) also uses the other
  trial's fitted SepL rule as a summary. A site can share a linear
  rule using \code{\link{export_itr}}.
  \item Full integrative learning (\code{IntLF}) uses the fitted rule
  and individual-level data from the other trial. To assess agreement,
  it uses the baseline covariates of each participant in that trial.
  To fit both rules, \code{fit_itr()} needs the covariates, treatment
  assignments and outcomes from both trials.
}
The default fitting protocol uses the paper's tuning settings. For the tuning
settings used in the application, specify \code{protocol = "application"}.
For optional extensions, use \code{protocol = "enhanced"}.

For a single study, \code{\link{fit_single_itr}} supports
separate learning (SepL), outcome weighted learning (OWL), residual
weighted learning (RWL), augmented outcome weighted learning (AOL)
and single-stage Q-learning (\code{method = "Q"}).

Use \code{\link{cv_itr}} to select a procedure within each trial using
nested validation. Use \code{\link{predict.itr_fit}} to recommend a
treatment for new participants in a specified trial.

Use \code{\link{agreement_itr}} to check how often both rules agree about
the shared treatment when applied to the same individual-level data.
On participants independent of training and selection,
\code{\link{evaluate_itr}} estimates each rule's value.
\code{\link{gain_itr}} with \code{reference = "all"} estimates three
paired differences per trial. The comparison of IntLF with IntLS
estimates the additional gain from the other trial's individual-level
baseline covariates.
Use \code{\link{plot_itr}} with \code{type = "gain"} to inspect intervals
and cases with limited support.

For a worked example, run
\code{vignette("borrowing", package = "IntegrativeITR")}.
Use \code{vignette(package = "IntegrativeITR")} to browse the installed guides.
If you installed without vignettes, read all six guides at
\url{https://yuanbian.netlify.app/integrativeitr/articles/index.html}.
Choose \code{"assignment"} for randomized and observational studies,
\code{"tuning"} for losses, penalties and starting values, or
\code{"evaluation"} for validation and estimates of treatment benefit.
The \code{"related"} tutorial shows how to use \code{\link{fit_gao_itr}}
for secondary outcomes and \code{\link{fit_qiu_itr}} for different covariate
sets. It also compares their performance in simulations.
In the package's two-trial example, the training and test inputs are
independent uniform draws on (-1, 1). In both samples we set
\code{X3 = 0.8 * U3 + 0.2 * X1}, where \code{U3} is the initial third draw.
See \code{\link{itr_loss}} for the nine classification losses.
For a short guide available even when vignettes were not built, run
\code{file.show(system.file("README.md", package = "IntegrativeITR"))}.
Please cite both the methods paper and the R package. Run
\code{citation("IntegrativeITR")} for both references and
\code{toBibtex(citation("IntegrativeITR"))} for their BibTeX entries.
}
\author{Yuan Bian (maintainer), Donglin Zeng and Yuanjia Wang.}
\references{
Bian, Y., Zeng, D., Yang, H.-J., Williams, L. M., & Wang, Y. (2026).
Integrative learning of individualized treatment rules from multiple
studies with partially overlapping treatments.
\emph{Biometrics, 82}(2), ujag083. \doi{10.1093/biomtc/ujag083}.

Bian, Y., Zeng, D., & Wang, Y. (2026).
\emph{IntegrativeITR: Integrative Learning of Individualized Treatment Rules
Across Trials}. R package.
}
\examples{
# This simulated pair illustrates a gain at both sharing steps.
make_pair <- function(n, seed) {
  d <- simulate_itr(n, rho = 0.9, seed = seed, distribution = "uniform")
  names(d) <- c("study1", "study2")
  d$study1$A <- ifelse(d$study1$A == 1, "B", "A")
  d$study2$A <- ifelse(d$study2$A == 1, "B", "C")
  d
}
train <- make_pair(c(100, 100), seed = 1249)
test <- make_pair(100000, seed = 103001)
fit <- fit_itr(train, shared_treatment = "B", seed = 1249)
predict(fit, test$study1[1:6, ], study = "study1")
g <- gain_itr(fit, test, reference = "all")
estimates <- c("gain", "gain_lower", "gain_upper")
g[estimates] <- round(g[estimates], 3)
g[c("study", "method", "reference", estimates, "status")]
if (interactive()) plot_itr(fit, "gain", newdata = test, reference = "all")
}
