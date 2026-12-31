\name{itr_loss}
\alias{itr_loss}
\title{Evaluate a treatment decision margin loss}
\description{Explore how each loss function penalizes a decision score.
For weighted classification, the margin is the training label
(+1 or -1) times the score. This function returns the loss before
weighting. To fit a rule, pass the loss name to \code{\link{fit_itr}}
or \code{\link{fit_single_itr}}.}
\usage{
itr_loss(margin, loss = "huber", ramp_width = 2)
}
\arguments{
  \item{margin}{Finite numeric vector. Higher positive values indicate
  stronger agreement with the weighted label or the donor rule.}
  \item{loss}{One of the nine losses below. The presets \code{"logit.lasso"}
  and \code{"l2.lasso"} use the same curves as \code{"logit"} and
  \code{"l2"} but select a lasso penalty when fitting.}
  \item{ramp_width}{Positive width of the linear transition for
  \code{"ramp"} only. The default is 2.}
}
\details{
Let \eqn{u} denote the margin. The seven convex losses follow the
definitions in Zhou and Kosorok (2017).
\describe{
  \item{\code{"huber"}}{Huberized hinge, the default in \code{\link{fit_itr}}.
  It equals \eqn{-u} below -1, \eqn{(1-u)^2/4} between -1 and 1, and
  zero above 1.}
  \item{\code{"hinge"}}{Hinge, \eqn{\max(0,1-u)}{max(0,1-u)}.}
  \item{\code{"squared_hinge"}}{Squared hinge, \eqn{\max(0,1-u)^2}{max(0,1-u)^2}.
  It stays at zero once the margin reaches 1.}
  \item{\code{"l2"}}{Squared loss, \eqn{(1-u)^2}. It increases again
  when the margin exceeds 1.}
  \item{\code{"logit"}}{Logistic loss, \eqn{\log(1+\exp(-u))}{log(1+exp(-u))}.}
  \item{\code{"exponential"}}{Exponential loss, \eqn{\exp(-u)}{exp(-u)}.
  Very negative margins can give \code{Inf} in \code{itr_loss()}.}
  \item{\code{"dwd"}}{Distance-weighted discrimination loss. It equals
  \eqn{2-u} below 1 and \eqn{1/u} from 1 onward.}
}

Both ramp losses are bounded and nonconvex. A fit can converge to a
local minimum.
\describe{
  \item{\code{"ramp"}}{Linear ramp, \eqn{\min(1,\max(0,1/2-u/s))}{min(1,max(0,1/2-u/s))},
  where \eqn{s} is \code{ramp_width}. The maximum loss is 1.}
  \item{\code{"smooth_ramp"}}{Smoothed ramp from Zhou et al. (2017). The loss is 2 below -1, \eqn{2-(1+u)^2}
  from -1 to 0, \eqn{(1-u)^2} from 0 to 1 and zero above 1.
  The transition width is fixed.}
}

When fitting a linear rule, the six differentiable convex losses allow
ridge (\code{alpha = 0}), lasso (\code{alpha = 1}) or elastic net
(values in between). Ordinary hinge, both ramp losses and Gaussian
kernel fits use ridge. Use positive \code{lambda} values unless fitting
\code{"huber"} or \code{"l2"}. For logistic, exponential and DWD
losses, a finite unpenalized intercept requires positive weight in both
margin directions in each training split.

For Q-learning, omit \code{loss}.
Q-learning minimizes squared prediction error within each treatment arm.

The published protocols use Huberized hinge with ridge. Choosing
another loss automatically selects the enhanced protocol when
\code{protocol} is omitted. Compare fitted rules by their value on
the same independent participants using \code{\link{compare_itr}}.
The losses have different scales.
}
\value{Numeric vector of losses, one per input margin.}
\references{
Zhou X, Kosorok MR (2017). Augmented outcome-weighted learning for
optimal treatment regimes. \href{https://arxiv.org/abs/1711.10654}{arXiv:1711.10654}.

Zhou X, Mayer-Hamblett N, Khan U, Kosorok MR (2017).
Residual weighted learning for estimating individualized treatment rules.
\emph{Journal of the American Statistical Association} 112, 169--187.
\doi{10.1080/01621459.2015.1093947}
}
\examples{
u <- c(-2, -1, 0, 1, 2)
data.frame(margin = u, squared = itr_loss(u, "l2"),
           squared_hinge = itr_loss(u, "squared_hinge"),
           ramp = itr_loss(u, "ramp"), smooth_ramp = itr_loss(u, "smooth_ramp"))

trial <- simulate_itr(c(100, 200), seed = 1236)[[1]]
fit <- fit_single_itr(trial, method = "RWL", loss = "smooth_ramp", lambda = 0.05)
head(predict(fit, trial))
}
