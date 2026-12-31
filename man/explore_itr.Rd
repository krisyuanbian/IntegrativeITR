\name{explore_itr}
\alias{explore_itr}
\title{Write an interactive decision boundary to a local HTML file}
\description{Explore fitted decisions across a grid of two covariates in a browser.}
\usage{
explore_itr(fits, newdata, file, vars = NULL, study = 1L, n = 81L)
}
\arguments{
\item{fits}{One fitted rule or a named list with matching covariate schemas,
study name and arm labels. Each fit uses its final stage.}
\item{newdata}{Covariate data defining ranges and reference values.}
\item{file}{Output HTML path. Existing files are overwritten.}
\item{vars}{Names of two numeric covariates. Defaults to the first two.}
\item{study}{Study name or index in the first fit.}
\item{n}{Number of points per axis.}
}
\details{Requires jsonlite. As in \code{\link{plot_itr}}, other covariates are
fixed at their median or most frequent level. The marker snaps to grid
points. The curve interpolates zero crossings. The file contains covariate
ranges, labels and fitted grid scores. Review disclosure risks before sharing.
Scores from different methods need not have comparable units.}
\value{The output path, invisibly.}
\examples{
if (requireNamespace("jsonlite", quietly = TRUE)) {
  d <- simulate_itr(c(80, 80))[[1]]
  fit <- fit_single_itr(d, method = "Q", lambda = .05)
  explore_itr(fit, d, tempfile(fileext = ".html"))
}
}
