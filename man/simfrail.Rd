\name{simfrail}
\alias{simfrail}
\title{
Simulation of clustered survival data from shared frailty models
}
\description{
Generates clustered right-censored survival data from the shared frailty models fitted by
\code{\link{frailty.fit}}: the hazard of subject \eqn{j} in cluster \eqn{i} is
\eqn{z_i \lambda_0(t)\exp(\mathbf{x}_{ij}^\top\bm\beta)}, where the frailties \eqn{z_i} are generated from one of the
twelve unit-mean frailty distributions with variance \eqn{\theta}.
}
\usage{
simfrail(m, ni = 2, dist.frail = "gamma", theta = 0.5, dist = "weibull",
         rho = 1, lambda = 1, part = NULL, beta = NULL, x = NULL, p = 0.5,
         cens.rate = 0, tau = Inf)
}
\arguments{
  \item{m}{number of clusters.}
  \item{ni}{cluster sizes: a single value (balanced design) or a vector of length \code{m}.}
  \item{dist.frail}{frailty distribution: \code{"gamma"} (or \code{"GA"}), \code{"IG"}, \code{"WL"}, \code{"BS"},
\code{"TN"}, \code{"MIG"}, \code{"MBS"}, \code{"GE"}, \code{"JSW"}, \code{"WSU"}, \code{"WSH"} or \code{"WAK"}
(see \code{\link{frailty.fit}}).}
  \item{theta}{frailty variance (\eqn{\theta = 0} gives independent data). It must be smaller than 1 for the TN
frailty and smaller than 5 for the BS frailty.}
  \item{dist}{baseline distribution: \code{"weibull"} (\eqn{\Lambda_0(t)=\lambda t^\rho}), \code{"exponential"}
(\eqn{\rho=1}), \code{"gompertz"} (\eqn{\Lambda_0(t)=\lambda(e^{\rho t}-1)/\rho}, \eqn{\rho>0}), \code{"loglogistic"}
(\eqn{\Lambda_0(t)=\log(1+\lambda t^\rho)}) or \code{"pe"}
(piecewise exponential).}
  \item{rho, lambda}{parameters of the Weibull, Gompertz or log-logistic baseline. For \code{dist = "pe"}, \code{lambda} is the vector of the
rates in each interval defined by \code{part}.}
  \item{part}{partition of the time axis for the piecewise exponential baseline (0 is added if needed).}
  \item{beta}{vector of regression coefficients (\code{NULL} for no covariates).}
  \item{x}{matrix of covariates with \code{sum(ni)} rows and \code{length(beta)} columns. If \code{NULL} and
\code{beta} is given, independent standard normal covariates are generated.}
  \item{p}{second parameter of the JSW frailty (only used when \code{dist.frail = "JSW"}).}
  \item{cens.rate}{rate of the exponential random censoring times (0: no random censoring).}
  \item{tau}{administrative censoring time (end of the study).}
}
\details{
The survival times are obtained by inversion, \eqn{T_{ij}=\Lambda_0^{-1}\{E_{ij}/(z_i\exp(\mathbf{x}_{ij}^\top
\bm\beta))\}}, with \eqn{E_{ij}} standard exponential. The censoring times are \eqn{\min(C_{ij}, \tau)}, with
\eqn{C_{ij}} exponential with rate \code{cens.rate}. The frailties are generated with the stochastic
representations of each distribution: gamma, inverse Gaussian (Michael, Schucany and Haas, 1976) and
Birnbaum-Saunders variables, finite mixtures of gamma variables (WL, WSU, WSH, WAK), mixtures of inverse Gaussian or
Birnbaum-Saunders variables (MIG, MBS, JSW) and inversion of the distribution function (TN, GE).
}
\value{
A data frame with columns \code{time}, \code{status} (1: failure, 0: censored), \code{cluster} and the covariates
(\code{x1}, \code{x2}, ... unless \code{x} has column names). The generated frailties are returned in the attribute
\code{"frailty"}.
}
\references{
Michael JR, Schucany WR, Haas RW (1976). Generating random variates using transformations with multiple roots.
\emph{The American Statistician}, 30, 88--90.
}
\author{
Diego Gallardo.
}
\seealso{
\code{\link{frailty.fit}}, \code{\link{frailty.fit.all}}
}
\examples{
library(survival)
set.seed(2026)
dat <- simfrail(m = 100, ni = 3, dist.frail = "IG", theta = 0.5, dist = "weibull",
                rho = 1.5, lambda = 0.5, beta = c(0.5, -0.5), cens.rate = 0.1)
head(dat)
mean(dat$status)
fit <- frailty.fit(Surv(time, status) ~ x1 + x2 + cluster(cluster),
                   data = dat, dist.frail = "IG", dist = "weibull")
summary(fit)
## log-logistic baseline (unimodal hazard for rho > 1)
dat2 <- simfrail(m = 100, ni = 2, dist.frail = "WSH", theta = 1, dist = "loglogistic",
                 rho = 2, lambda = 0.5, beta = c(0.5, -0.5), cens.rate = 0.1)
head(dat2)
}
\keyword{datagen}
