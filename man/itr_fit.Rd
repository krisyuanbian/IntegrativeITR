\name{predict.itr_fit}
\alias{predict.itr_fit}
\alias{print.itr_fit}
\alias{coef.itr_fit}
\alias{summary.itr_fit}
\alias{plot.itr_fit}
\title{Inspect fitted rules and predict within a chosen trial}
\description{Inspect stage-specific penalties, extract coefficients, make
predictions, or show which assignments change after borrowing information.}
\usage{
\method{predict}{itr_fit}(object, newdata, study,
    type = c("treatment", "score", "rule"), method = object$method, ...)
\method{coef}{itr_fit}(object, method = object$method, ...)
\method{summary}{itr_fit}(object, ...)
\method{print}{itr_fit}(x, ...)
\method{plot}{itr_fit}(x, newdata = NULL, study = 1L, method = x$method, ...)
}
\arguments{
  \item{object, x}{A fitted \code{\link{fit_itr}} model.}
  \item{newdata}{Data frame with covariates in the original units. For
  linear fits, omit this argument when plotting to show coefficients. RBF plots require newdata.}
  \item{study}{Trial name or 1-based trial index. Prediction may omit this for a single trial.}
  \item{type}{Return arm labels, decision scores or numeric rules.}
  \item{method}{One of the methods fitted in this object.}
  \item{...}{Additional named plot parameters or unused arguments for other methods.}
}
\details{
A strictly positive score selects the shared treatment. A tie selects
the trial-specific alternative. For Q the score is a fitted outcome difference. For weighting methods the score is a classification margin. It
has no interpretation as an individual treatment effect or probability.
The rules do not compare the two nonshared arms with each other.

With new data, a single-trial plot without borrowing shows scores by row and a zero threshold. Otherwise the scatter plot compares SepL with the requested method. With the default symbols, triangles
indicate a change in the recommended arm. Compare coefficients only for
covariates with comparable units. Cross-validation scores in the summary
are internal tuning criteria.
}
\value{
Prediction returns a character vector of arm labels or a numeric vector
of scores or signed rules (+1 or -1). Linear coefficients are a matrix with one
column per trial, expressed in the original encoded covariate units. RBF coefficients are a list by trial, each containing
the intercept followed by the training-center weights. Summary returns a data frame with one row per fitted
stage per trial. Print returns the object invisibly. Plot returns the
coefficient matrix, single-trial scores and treatments, or the plotted score pairs and change indicators invisibly.
}
\examples{
d <- simulate_itr(seed = 23)
fit <- fit_itr(d, lambda = 0.02, kappa = 0.1, kappa2 = 0.2)
new <- simulate_itr(50, seed = 121)[[1]]
head(predict(fit, new, study = "study1"))
head(predict(fit, new, study = 1, type = "score"))
plot(fit, new, study = 1)
}
