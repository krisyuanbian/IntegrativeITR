\name{cv_itr}
\alias{cv_itr}
\alias{predict.itr_cv}
\alias{print.itr_cv}
\title{Select and evaluate trial-specific rules by nested cross-validation}
\description{Estimate the value of a model selection procedure with paired,
treatment-stratified validation splits in two independent studies.}
\usage{
cv_itr(studies,
       candidates = list(separate = list(method = "SepL"),
                         summary = list(method = "IntLS"),
                         full = list(method = "IntLF")),
       outer = 5L, inner = 3L, folds = 3L, seed = 1235L,
       workers = 1L, refit = TRUE, ..., min_gain = NULL)

\method{predict}{itr_cv}(object, newdata, study,
        type = c("treatment", "score", "rule"), ...)

\method{print}{itr_cv}(x, ...)
}
\arguments{
  \item{studies}{Two data frames as in \code{\link{fit_itr}}.}
  \item{candidates}{Named list of named option lists. An empty list uses
  common settings. Nested validation supplies its own stratified fold vectors.
  Each may override protocol, method, kernel, bandwidth, loss, alpha,
  ramp_width, standardize, lambda, kappa, kappa2, nuisance_lambda, crossfit, crossfit_seed, start or maxit.}
  \item{outer}{Number of outer splits for evaluation.}
  \item{inner}{Number of splits for choosing a candidate.}
  \item{folds}{Number of tuning folds within a candidate fit. Each training
  subset must contain at least this many participants in each arm.}
  \item{seed}{Local seed for generating splits. NULL uses the active stream.}
  \item{workers}{Local processes for outer folds. Serial by default.
  Split seeds are generated before dispatch.}
  \item{refit}{Repeat candidate selection on all rows for a final fit.}
  \item{...}{In \code{cv_itr}, named arguments shared by all fits, including
  the formula, treatment and probability specifications. Omit for prediction
  and printing.}
  \item{min_gain}{Optional minimum improvement in inner validation value
  over one designated SepL candidate. Give a single nonnegative number or
  two nonnegative numbers named by trial. Pass by name.}
  \item{object,x}{A \code{cv_itr} result. Prediction requires a final refit.}
  \item{newdata}{A data frame with covariates for the requested trial.}
  \item{study}{Name or index of the trial to predict.}
  \item{type}{Return treatment labels, decision scores or signed rules as
  in \code{\link{predict.itr_fit}}.}
}
\details{
With \code{\link{propensity_model}} or a one-sided formula, each inner
and outer evaluation uses probabilities estimated from the corresponding
training split. The predictions include \code{observed_probability} in
this case. All candidates share the same assignment specification.
The \code{start} setting applies to integrative candidates.

For every outer split, set aside one block from each trial. Within the
remaining pair, evaluate every candidate on the same inner splits. Each
training pair refits both donor and target rules, including stage-specific
penalty tuning and any automatic standardization. Choose each trial's
highest pooled normalized inverse probability weighted value. Ties use
the first candidate. Candidates without matches are ineligible. Fitting
errors stop the comparison. Refit each winner with its own donor on the
outer training pair, then score the held-out profiles. Outer performance
pools all out-of-fold predictions within each trial.

By default gain compares a winner with its own separate stage. To specify
a common comparator before fitting, set \code{min_gain} and include
exactly one candidate with \code{method = "SepL"}. The best candidate
must beat that candidate's inner validation value by strictly more than
the threshold. Otherwise the trial retains the separate candidate.
Missing validation support for that candidate stops selection.
The same rule applies within every outer training pair and at final refit.
All gains then use the designated comparator, even for a winner with a
different kernel or loss. Thresholds are in the outcome units for each
trial. They impose a selection preference and provide no guarantee of
benefit on new participants.

Fix the candidate list, covariate definitions and any external preprocessing
in advance. The returned performance describes the selection procedure.
Changing that procedure after inspecting outer results requires new
validation. No uncertainty interval is implied. Use fewer folds or
larger samples when training subsets are small.
}
\value{An \code{itr_cv} list with \code{performance} as in
\code{\link{borrowing_itr}}, \code{selections}
by study and outer fold, \code{predictions} in original within-trial order,
and \code{inner_value} matrices. The optional \code{policy} gives the
reference name and thresholds. When requested, \code{final} contains
study-specific \code{choice}, a named list of winning paired \code{fits}
plus the designated comparator and the full-sample selection scores.
Otherwise it is NULL.

For the published Gaussian procedure, \code{fold_iteration_limits}
counts BFGS calls reaching \code{maxit} in each outer split across
all candidate fits, tuning and refits. \code{final$iteration_limits}
counts these calls during full-sample selection and refitting if requested.
The top-level \code{iteration_limits} gives their combined total.
A positive total generates one warning even with multiple workers.
The procedure retains finite estimates at the limit. Repeat with a larger
\code{maxit} to assess sensitivity.

Gaussian fits retain training covariates. Treat
individual scores as sensitive. Prediction returns one value per row.
Printing returns the input invisibly. Use \code{\link{evaluate_itr}} and
\code{\link{gain_itr}} for final rules on independent participants.}
\examples{
d <- simulate_itr(90, p = 3, seed = 431)
z <- cv_itr(d, outer = 2, inner = 2, folds = 2,
            lambda = 0.05, kappa = 0.2, seed = 42, min_gain = 0.02)
z$performance
test <- simulate_itr(200, p = 3, seed = 432)
predict(z, test[[1]][1:3, ], study = "study1")
gain_itr(z, test)
}
