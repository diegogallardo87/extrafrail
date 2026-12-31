\name{extrafrail-methods}
\alias{extrafrail-methods}
\alias{coef.extrafrail}
\alias{vcov.extrafrail}
\alias{logLik.extrafrail}
\alias{nobs.extrafrail}
\alias{confint.extrafrail}
\alias{predict.extrafrail}
\title{
Methods for objects of class extrafrail
}
\description{
Extract the estimates, their covariance matrix, the log-likelihood (and hence \code{AIC} and \code{BIC}), Wald
confidence intervals, the predicted frailties and the predicted conditional or marginal survival functions of a model
fitted with \code{\link{frailty.fit}}.
}
\usage{
\method{coef}{extrafrail}(object, ...)
\method{vcov}{extrafrail}(object, ...)
\method{logLik}{extrafrail}(object, ...)
\method{nobs}{extrafrail}(object, ...)
\method{confint}{extrafrail}(object, parm, level = 0.95,
        method = c("profile", "wald", "log"), ...)
\method{predict}{extrafrail}(object, newdata, times, type = c("frailty", "lp",
        "cumhaz", "conditional", "marginal"), z = 1, baseline = FALSE, ...)
}
\arguments{
  \item{object}{an object of class \code{extrafrail}.}
  \item{parm}{parameters (names or positions) for the confidence intervals; all by default.}
  \item{level}{confidence level.}
  \item{method}{interval for the frailty variance \code{theta}: \code{"profile"} (default), \code{"wald"} (estimate \eqn{\pm} quantile
\eqn{\times} standard error), \code{"log"} (Wald interval on the log scale, or on the logit scale for the TN frailty,
whose variance is smaller than 1); \code{"profile"} is the profile likelihood interval, obtained by refitting the
model with \code{theta} fixed (see Details). The other parameters always use Wald intervals.}
  \item{newdata}{data frame with the covariates of the formula (the cluster variable is not needed). If missing,
the original design matrix is used.}
  \item{times}{vector of times at which the cumulative hazard or the survival function is computed.}
  \item{type}{\code{"frailty"}: predicted frailty of each cluster, \eqn{E(Z_i \mid data)}; \code{"lp"}: linear
predictor \eqn{\mathbf{x}^\top\hat{\bm\beta}}; \code{"cumhaz"}: \eqn{\hat\Lambda_0(t)\exp(\mathbf{x}^\top\hat{\bm\beta})};
\code{"conditional"}: conditional survival \eqn{\exp\{-z\hat\Lambda_0(t)\exp(\mathbf{x}^\top\hat{\bm\beta})\}};
\code{"marginal"}: marginal (population-averaged) survival
\eqn{\mathcal{L}_Z\{\hat\Lambda_0(t)\exp(\mathbf{x}^\top\hat{\bm\beta})\}}, where \eqn{\mathcal{L}_Z} is the Laplace
transform of the fitted frailty distribution.}
  \item{z}{frailty value(s) for \code{type = "conditional"} (for instance, the predicted frailty of a cluster).}
  \item{baseline}{if \code{TRUE}, the function is computed for all the covariates equal to 0 (\code{newdata} is
ignored): \code{type = "cumhaz"} gives the baseline cumulative hazard \eqn{\hat\Lambda_0(t)},
\code{"conditional"} the baseline conditional survival \eqn{\exp\{-z\hat\Lambda_0(t)\}} and \code{"marginal"} the
baseline marginal survival \eqn{\mathcal{L}_Z\{\hat\Lambda_0(t)\}}; \code{"lp"} gives 0. The result is a vector with
one element for each element of \code{times}. It is valid for all the baseline distributions.}
  \item{\dots}{not used.}
}
\details{
\code{logLik} returns the maximized log-likelihood with \code{df} equal to the number of estimated parameters
(for the nonparametric baseline it is the profile log-likelihood and the baseline hazard is not counted) and
\code{nobs} equal to the number of observations, so \code{AIC} and \code{BIC} can be used to compare frailty
distributions fitted with the same baseline. \code{vcov} is the inverse of the observed information (numerical
Hessian), transformed by the delta method for the frailty variance. \code{confint} gives Wald intervals for
all the parameters; for \code{theta} the default is the profile likelihood interval (in simulations its coverage was 90-98\%,
against 80-91\% for the Wald interval in small samples and near the boundary); intervals on the log (logit) scale are
also available. The profile likelihood interval is \eqn{\{\theta: 2[\ell(\hat\theta)-\ell_p(\theta)]\le\chi^2_{1,level}\}}, where \eqn{\ell_p} is
the log-likelihood maximized over the other parameters with \eqn{\theta} fixed (argument \code{fixed.theta} of
\code{\link{frailty.fit}}). The profile interval is recommended when \eqn{\hat\theta} is close to the boundary of
the parameter space (\eqn{\theta} close to 0, or close to 1 for the TN frailty), where the Wald interval is not
valid; its lower limit is 0 when the profile log-likelihood does not cross the threshold before 0, and its upper limit
is 1 for the TN frailty when it does not cross it before \eqn{\theta = 1}. Each limit is the root of the signed
root statistic \eqn{\sqrt{2[\ell(\hat\theta)-\ell_p(\theta)]}-z_{level}}, nearly linear in \eqn{\log\theta}
(\eqn{\mathrm{logit}\,\theta} for TN); the search starts at the log-Wald limit, extrapolates linearly and then uses
the Illinois method, so that a profile interval usually requires 6 to 10 fits.
}
\section{Baseline cumulative hazard}{
\eqn{\hat\Lambda_0(t)} is \eqn{\lambda t^{\rho}} for the Weibull baseline, \eqn{\lambda t} for the exponential,
\eqn{\lambda(e^{\rho t}-1)/\rho} for the Gompertz, \eqn{\log(1+\lambda t^{\rho})} for the log-logistic, \eqn{\sum_{j=1}^L \lambda_j \nabla_j(t)} for the piecewise
exponential, with \eqn{\nabla_j(t)=0} if \eqn{t<a_{j-1}}, \eqn{\nabla_j(t)=t-a_{j-1}} if \eqn{a_{j-1}\le t<a_j} and
\eqn{\nabla_j(t)=a_j-a_{j-1}} if \eqn{t\ge a_j} (\eqn{a_0=0, a_1, \ldots} is the partition), and the Breslow
estimator (a right-continuous step function, equal to 0 before the first observed time) for the nonparametric
baseline. It replaces the function \code{baseCH} of previous versions: \code{baseCH(t, fit)} is now
\code{predict(fit, times = t, type = "cumhaz", baseline = TRUE)}.
}
\value{
\code{coef}: named vector of estimates; \code{vcov}: covariance matrix; \code{logLik}: object of class
\code{logLik}; \code{confint}: matrix with the lower and upper limits; \code{predict}: a named vector
(\code{"frailty"}, \code{"lp"}) or a matrix with one row for each row of \code{newdata} and one column for each
element of \code{times}.
}
\author{
Diego Gallardo.
}
\seealso{
\code{\link{frailty.fit}}, \code{\link{frailty.fit.all}}
}
\examples{
library(survival)
set.seed(10)
dat <- simfrail(m = 80, ni = 3, dist.frail = "gamma", theta = 0.6, beta = c(0.5, -0.5),
                rho = 1.5, lambda = 0.5, cens.rate = 0.1)
fits <- lapply(c("gamma", "IG", "WL"), function(f)
  frailty.fit(Surv(time, status) ~ x1 + x2 + cluster(cluster), data = dat,
              dist.frail = f, dist = "weibull"))
sapply(fits, AIC)
f1 <- fits[[1]]
coef(f1); vcov(f1); confint(f1)
confint(f1, "theta", method = "wald")
head(predict(f1, type = "frailty"))
nd <- data.frame(x1 = c(0, 1), x2 = c(0, 1))
predict(f1, nd, times = c(0.5, 1, 2), type = "marginal")
predict(f1, nd, times = c(0.5, 1, 2), type = "conditional", z = 1)
## baseline functions (covariates equal to 0)
predict(f1, times = c(0.5, 1, 2), type = "cumhaz", baseline = TRUE)
predict(f1, times = c(0.5, 1, 2), type = "marginal", baseline = TRUE)
}
\keyword{methods}
