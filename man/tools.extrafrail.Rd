\name{tools.extrafrail}
\alias{summary.extrafrail}
\alias{print.extrafrail}
%- Also NEED an '\alias' for EACH other topic documented here.
\title{
Print and summary methods for objects of the "extrafrail" class.
}
\description{
Prints and summarizes the results for an object of the "extrafrail" class.
}
\usage{
\method{summary}{extrafrail}(object, ...)
\method{print}{extrafrail}(x, digits = max(3L, getOption("digits") - 3L), ...)
}
%- maybe also 'usage' for other objects documented here.
\arguments{
  \item{object}{
an object of the "extrafrail" class.
}
  \item{x}{
an object of the "extrafrail" class.
}
  \item{digits}{
number of digits to print.
}
  \item{\dots}{
for extra arguments.}
}
\details{
Supported frailty models are:
- gamma frailty model
- inverse Gaussian frailty model
- weighted Lindley frailty model 
- Birnbaum-Saunders frailty model
- Truncated normal frailty model
- Mixture of inverse Gaussian frailty model
- Mixture of Birnbaum-Saunders frailty model
- Generalized exponential frailty model
- Jorgensen-Seshadri-Whitmore frailty model
- Weighted Shanker frailty model
- Weighted Akash frailty model
- Weighted Sujatha frailty model
}
\value{
A complete summary for the coefficients extracted from an "extrafrail" object. P-values correspond to
two-sided Wald tests and are reported only for the regression coefficients. The maximized log-likelihood is
also printed (profile log-likelihood for the non-parametric baseline).  
}
\references{
Gallardo, D.I., Bourguignon, M., Santibanez, J.L. (2025) The shared weighted Lindley frailty model for
clustered failure time data. Biometrical Journal, 67(2), e70044.
}
\author{
Diego Gallardo and Marcelo Bourguignon.}
\examples{
\donttest{
require(survival)
rats <- survival::rats
fit <- frailty.fit(survival::Surv(time, status) ~ rx + survival::cluster(litter), 
dist.frail="WL", data = rats)
summary(fit)
}
}
