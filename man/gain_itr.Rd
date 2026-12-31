\name{gain_itr}
\alias{gain_itr}
\title{Estimate the gain from borrowing on independent participants}
\description{Compare each fitted borrowing stage with its target trial's
separate rule or the preceding stage. Paired intervals quantify uncertainty
in the change in value. Negative transfer means lower value after borrowing.}
\usage{
gain_itr(object, studies, conf_level = .95,
         adjust = c("bonferroni", "none"),
         reference = c("separate", "previous", "all"))
}
\arguments{
  \item{object}{An \code{itr_fit} retaining SepL, the refitted result of
  \code{\link{cv_itr}}, or a named
  list of one-trial fits retaining SepL.}
  \item{studies}{Independent evaluation samples with the training column
  names and known assignment probabilities. Supply a named list keyed by
  target when comparing a list of fits. If the one-trial fits have
  distinct stored trial names matching the set of target names, keep
  those names attached to their corresponding fits. For an ordinary fit supply
  samples as for \code{\link{evaluate_itr}}.}
  \item{conf_level}{Nominal confidence level strictly between zero and one.}
  \item{adjust}{Use Bonferroni intervals across all planned contrasts
  and targets in this call, or pointwise intervals with
  \code{"none"}.}
  \item{reference}{Use \code{"separate"} to compare each borrowing stage
  with SepL. Use \code{"previous"} for IntLS versus SepL and IntLF versus
  IntLS. Use \code{"all"} for both comparisons with SepL and the additional
  IntLF versus IntLS contrast. Only fitted stages are included.
  Results from \code{cv_itr} require \code{"separate"}.}
}
\details{
When treatment probabilities were estimated, the intervals condition on
the assignment models fitted in the training studies. They omit uncertainty
in propensity estimation. See \code{\link{propensity_model}}.

Use independent randomized participants excluded from training, tuning,
donor fitting and model selection. Current fits reject complete copies
of training samples in the same covariate and arm coding, including
reordered rows. Older fits with only an ordered fingerprint detect
copies in the original order. These checks cannot detect partial overlap.

IntLF versus IntLS estimates the additional value of using individual
donor data after borrowing the donor rule. A positive gain favors IntLF.
An IntLF rule may improve upon SepL even if it does worse than IntLS.
For \code{\link{cv_itr}} with \code{refit = TRUE}, the reference is the
SepL stage of each target's final winning procedure. If \code{min_gain}
was specified, the reference is the designated SepL candidate instead.
Reserve new participants for this evaluation. The transfer status compares
the interval with zero even when selection used a positive threshold.

For each rule let \eqn{W_i} be the indicator of agreement with the
observed assignment divided by its probability. Value is
\eqn{V = \sum W_i Y_i / \sum W_i}. The estimated influence is
\eqn{W_i(Y_i - V)/\bar W}. Gain is the method's value minus
the reference value. Its standard error is the sample standard deviation of
the paired influence differences divided by the square root of the
evaluation size. Normal intervals condition on fixed fitted rules and
exclude uncertainty from fitting. These large-sample intervals can
be unreliable with few changed assignments or very unequal weights.

Bonferroni uses a two-sided error rate of
\eqn{(1 - \mathrm{conf\_level}) / K} per comparison, where K includes
all requested contrasts, even those without reportable intervals. For
two trials with all three stages, K is four for \code{"separate"} or
\code{"previous"} and six for \code{"all"}. For \code{cv_itr}, K counts
targets whose selected method borrows. The adjustment does not account
for further comparisons across separate calls.
}
\value{A data frame with one row per target and contrast. Study,
method, values, gain, match count, effective sample size and recommendation
changes follow \code{\link{borrowing_itr}}. By default additional columns
include SepL match counts and effective size, the counts matching only the
borrowing rule (\code{changed_matches}) or only SepL
(\code{changed_separate_matches}), \code{gain_se}, \code{gain_lower},
\code{gain_upper}, \code{conf_level}, \code{adjust}, \code{comparisons}
and \code{status}.

For \code{"previous"} and \code{"all"}, \code{reference} identifies
the comparator. Its columns are \code{reference_value}, \code{reference_matches},
\code{reference_effective_n} and \code{changed_reference_matches}.
\code{changed}, \code{to_shared} and \code{from_shared} describe changes
from this reference to \code{method}. For \code{cv_itr}, the result
has one row per target with an additional \code{candidate} column.

An interval wholly below zero gives \code{negative_transfer}, wholly
above zero gives \code{positive_transfer}, and otherwise gives
\code{inconclusive}. Intervals and standard errors are missing for
\code{no_borrowing} (a SepL-only target excluded from K),
\code{no_changes} (agreement on all observed profiles),
\code{insufficient_support} (undefined value or fewer than two matches
for either rule among changed profiles), and \code{zero_variance}
(no usable standard error). Observed agreement does not establish
population equivalence.}
\examples{
fit <- fit_itr(simulate_itr(seed = 19), lambda = .05, kappa = .2)
test <- simulate_itr(300, seed = 26)
gain_itr(fit, test)
g <- gain_itr(fit, test, reference = "all")
g[, c("study", "method", "reference", "gain", "gain_lower", "gain_upper")]
}
