\name{frailty.fit.all}
\alias{frailty.fit.all}
\alias{print.extrafrail.all}
\alias{summary.extrafrail.all}
\alias{coef.extrafrail.all}
\title{Fit all the frailty models of the package to the same data}
\description{
Fits the shared frailty model with each frailty distribution available in the package (or a subset of them),
for the same data, the same regression structure and the same baseline distribution, and returns a table to
compare the fits.
}
\usage{
frailty.fit.all(formula, data, dist = "np", frailties = NULL, prec = 1e-04,
        max.iter = 1000, part = NULL, sort.by = c("AIC", "BIC", "logLik", "none"),
        verbose = FALSE)
\method{print}{extrafrail.all}(x, digits = 4, ...)
\method{summary}{extrafrail.all}(object, ...)
\method{coef}{extrafrail.all}(object, ...)
}
\arguments{
  \item{formula, data, dist, prec, max.iter, part}{as in \code{\link{frailty.fit}}; they are the same for all
the fits.}
  \item{frailties}{character vector with the frailty distributions to fit. \code{NULL} (default) fits the 12
distributions: \code{"GA"}, \code{"IG"}, \code{"WL"}, \code{"BS"}, \code{"TN"}, \code{"MIG"}, \code{"MBS"},
\code{"GE"}, \code{"JSW"}, \code{"WSH"}, \code{"WSU"} and \code{"WAK"}.}
  \item{sort.by}{order of the rows of the table: by AIC (default), BIC, log-likelihood (largest first) or in the
order of \code{frailties}.}
  \item{verbose}{if \code{TRUE}, a message is printed before each fit.}
  \item{x, object}{an object of class \code{extrafrail.all}.}
  \item{digits}{significant digits for the printed table.}
  \item{\dots}{further arguments (not used).}
}
\details{
A fit that fails does not stop the function: its row has \code{NA} values and the error message in \code{note}.
Warnings of each fit (for instance, an estimate on the boundary of the parameter space) are collected in
\code{note} and in the element \code{warnings} of the fitted object. The number of parameters \code{df} is that
of \code{\link{logLik.extrafrail}} (for the nonparametric baseline the baseline hazard is not counted, which is
the same for all the frailties, so AIC and BIC can still be compared). JSW has one parameter more than the other
frailties.
}
\value{
An object of class \code{extrafrail.all}, a list with elements
\item{fits}{named list with the fitted models (objects of class \code{extrafrail}; \code{NULL} for a failed fit).}
\item{table}{data frame with one row per frailty: \code{frailty}, \code{logLik}, \code{df}, \code{AIC},
\code{BIC}, \code{theta} and its standard error \code{se.theta}, Kendall's \code{tau}, \code{converged},
\code{time} (seconds) and \code{note}.}
\item{best}{frailty with the lowest AIC.}
\item{dist, formula, sort.by, call}{the arguments used.}
\code{summary} returns \code{table}; \code{coef} returns a list with the coefficients of each fit.
}
\seealso{\code{\link{frailty.fit}}, \code{\link{simfrail}}}
\examples{
\donttest{
require(survival)
dat <- simfrail(m = 150, ni = 2, dist.frail = "IG", theta = 0.5, dist = "weibull",
                rho = 1.5, lambda = 0.1, beta = c(0.5, -0.5), cens.rate = 0.05)
all.w <- frailty.fit.all(Surv(time, status) ~ x1 + x2 + cluster(cluster), data = dat,
                         dist = "weibull", frailties = c("GA", "IG", "WL", "TN"))
all.w
all.w$fits[[all.w$best]]
}
}
