\name{frailty.fit}
\alias{frailty.fit}
%- Also NEED an '\alias' for EACH other topic documented here.
\title{
Fit shared frailty models via the EM algorithm
}
\description{
frailty.fit computes the maximum likelihood estimates based on the EM algorithm for the
shared gamma, inverse Gaussian, weighted Lindley, Birnbaum-Saunders, truncated normal,
mixture of inverse Gaussian, mixture of Birnbaum-Saunders, generalized exponential,
Jorgensen-Seshadri-Whitmore, weighted Akash, weighted Shanker and weighted Sujatha frailty models. 
}
\usage{
frailty.fit(formula, data, dist.frail="gamma", dist = "np", prec = 1e-04, 
        max.iter = 1000, part=NULL, fixed.theta = NULL)
}
%- maybe also 'usage' for other objects documented here.
\arguments{
  \item{formula}{
A formula that contains on the left hand side an object of the type Surv and on the right hand side a 
+cluster(id) statement, possibly with the covariates definition. The cluster identifier can be numeric,
character or factor; internally it is recoded as 1, ..., m.
}
  \item{data}{
A data.frame in which the formula argument can be evaluated
}
  \item{dist.frail}{
the distribution assumed for the frailty. Supported values: gamma (GA also is valid), IG (inverse Gaussian), WL
(weighted Lindley), BS (Birnbaum-Saunders), TN (truncated normal), MIG (mixture of IG), MBS (mixture of BS),
GE (generalized exponential), JSW (Jorgensen-Seshadri-Whitmore), WAK (weighted Akash), WSH (weighted Shanker) and
WSU (weighted Sujatha).
}
  \item{dist}{
the distribution assumed for the basal model. Supported values: weibull (\eqn{\Lambda_0(t)=\lambda t^\rho}),
gompertz (hazard \eqn{\lambda_0(t)=\lambda e^{\rho t}}, so \eqn{\Lambda_0(t)=\lambda(e^{\rho t}-1)/\rho}, with
\eqn{\lambda>0} and \eqn{\rho>0}), loglogistic (\eqn{\Lambda_0(t)=\log(1+\lambda t^\rho)}, whose hazard
\eqn{\lambda_0(t)=\lambda\rho t^{\rho-1}/(1+\lambda t^\rho)} is decreasing for \eqn{\rho\le 1} and unimodal for
\eqn{\rho>1}), pe (piecewise exponential), exponential and np (non-parametric).
}
  \item{prec}{
The convergence tolerance for parameters (the frailty variance is always included in the criterion).  
}
  \item{max.iter}{
The maximum number of iterations. A warning is given if the algorithm does not converge.
}
  \item{part}{
partition time (only for piecewise exponential distribution), i.e., the vector \eqn{(0, a_1, \ldots, a_{L-1})}
of cut points. The first element must be 0; if it is not, 0 is added.
}
  \item{fixed.theta}{
Optional value of the frailty variance. If given, \eqn{\theta} is kept fixed at this value and the other
parameters are estimated (for JSW, \eqn{p} is also estimated); standard errors are not computed. It is used to
compute the profile log-likelihood of \eqn{\theta} (see \code{\link{confint.extrafrail}}).
}
}
\details{
The multiplicative frailty models are defined in the following way.
Consider the time to the event of an individual to be denoted by a random variable \eqn{T}, where the latent effect 
\eqn{Z} acts multiplicative in the baseline hazard function, whose hazard function, conditional on a latent variable \eqn{Z}, 
satisfies 
\deqn{
\lambda(t|Z)=Z \,\lambda_0(t), t >0,} 
where \eqn{\lambda_0(t)} is a baseline hazard function and \eqn{Z} is the frailty of the individual, and \eqn{\Lambda_0(t) = \int_{0}^{t}\lambda_0(w)\textrm{d}w}
is the cumulative baseline hazard function.

Let \eqn{Z_i > 0}, \eqn{i=1,\ldots,n}, be the latent random variable representing the frailty term associated with the \eqn{i}-th cluster,
which has \eqn{n_i} observations (note that the \eqn{n_i}'s can be different, i.e., the cluster can be unbalanced).
The case \eqn{n_i=1}, \eqn{\forall i=1,\ldots,n}, is known in the literature as the univariate case.
In a multiplicative hazards framework, given \eqn{Z_i = z_i} and a vector of \eqn{p} covariates (without intercept term), say 
\eqn{\mathbf{x}_i=(x_{i1},\ldots,x_{ip})}, the conditional hazard function for the observations in the \eqn{i}-th cluster is given by
\deqn{
\lambda(t_{ij}\mid z_i, \mathbf{x}_{ij})=z_i \lambda_0(t_{ij}) \exp(\mathbf{x}_{ij}^\top {\bm \beta}), \quad i=1,\ldots,n, \; j=1,\ldots,n_i,
}
where \eqn{{\bm \beta}^\top=(\beta_1,\ldots,\beta_p)} are the regression parameters, respectively, and the distribution of \eqn{Z} 
corresponds to a nonnegative random variable. In this package, it is considered \eqn{Z} such as \eqn{\mathbb{E}(Z)=1} and Var\eqn{(Z)=\theta}.
The options available for the distribution of \eqn{Z} and the corresponding probability density function are:

- gamma: 
\deqn{f(z;\theta)=\frac{1}{\theta^{1/\theta}\Gamma(1/\theta)}z^{1/\theta-1}e^{-z/\theta}.}

- IG: 
\deqn{f(z;\theta)=\sqrt{\frac{1}{2\pi\theta z^3}}\exp\left[-\frac{(z-1)^2}{2\theta z}\right].}

- WL (Mota et al; 2021 for the univariate case; Tyagi et al., 2021 for the bivariate case, Gallardo et al. 2025 for the general case):
\deqn{f(z;\theta)=\frac{\theta}{2\Gamma(b_\theta)}a_\theta^{-b_\theta-1}z^{b_\theta-1}(1+z)\exp\left(-\frac{z}{a_\theta}\right),}
where \eqn{a_\theta=\theta(\theta+4)/[2(\theta+2)]} and \eqn{b_\theta=4/[\theta(\theta+4)]}.

- BS (Leao et al; 2017 for the univariate case; Gallardo et al., 2024 for the general case):
\deqn{f(z;\theta)=\frac{\exp(\phi_\theta/2)\sqrt{\phi_\theta+1}}{4z^{3/2}\sqrt{\pi}}\left(z+\frac{\phi_\theta}{\phi_\theta+1}\right)\exp\left[-\frac{\phi_\theta}{4}\left(\frac{z(\phi_\theta+1)}{\phi_\theta}+\frac{\phi_\theta}{z(\phi_\theta+1)}\right)\right],}
where \eqn{\phi_\theta=(1+\sqrt{3\theta+1}-\theta)/\theta}.

The marginal survival function for the times in a same cluster can be expressed in terms of the Laplace transform as
\deqn{S(t_{i1},\ldots,t_{in_i}\mid {\bm X}_i)=\mathcal{L}_Z\left(\sum_{j=1}^{n_i}\exp(\mathbf{x}_{ij}^\top {\bm \beta}) \Lambda_0(t_{ij})\right).}

For the different models considered here, the Laplace transform is given by

- gamma: 
\deqn{\mathcal{L}_Z(s)=(1+\theta s)^{-1/\theta}.}

- IG: 
\deqn{\mathcal{L}_Z(s)=\exp\left[\frac{1}{\theta}\left(1-\sqrt{1+2\theta s}\right)\right].}

- WL:
\deqn{\mathcal{L}_Z(s)=(1+a_\theta s)^{-b_\theta-1}(1+\theta s/2).}

- BS: 
\deqn{\mathcal{L}_Z(s)=\frac{1}{2}\left[1+\left(1+\frac{4s}{\phi_\theta+1}\right)^{-1/2}\right]\exp\left[\frac{\phi_\theta}{2}\left(1-\left(1+\frac{4s}{\phi_\theta+1}\right)^{1/2}\right)\right].}

The estimation is performed with an ECME algorithm (Liu and Rubin, 1994), a variant of the EM algorithm. Each
iteration has an E-step and an M-step for the baseline parameters and \eqn{\bm\beta} (maximization of the expected
complete-data log-likelihood; for the weibull, gompertz, loglogistic, exponential and piecewise exponential baselines using the optim
function), followed by two conditional maximization steps on the observed log-likelihood: one for a common scale
factor of the baseline cumulative hazard and one for the frailty parameter(s), keeping the other parameters fixed.
Each step does not decrease the observed log-likelihood, so the algorithm is monotone, as the EM algorithm, but it
converges in far fewer iterations, in particular when the frailty variance is close to zero (where the EM
algorithm is extremely slow). Starting values for the baseline are obtained from the model without frailty
(Weibull regression or piecewise exponential rates; for the Gompertz and log-logistic baselines, the shared gamma frailty
model with that baseline, whose marginal likelihood has a closed form, fitted from several starting values of \eqn{\rho}). The algorithm stops when the change of the parameters is smaller than \code{prec} or, after 200
iterations, when the log-likelihood changes less than \eqn{10^{-9}} (relative) in 10 consecutive iterations. For
the JSW frailty, whose likelihood can have a local maximum with \eqn{p} on the boundary, the algorithm is restarted
from two other starting values when \eqn{\hat p < 0.05} or \eqn{\hat p > 0.95}, and the fit with the largest
log-likelihood is kept (the restarts are run without standard errors, and only the restart that improves the
likelihood is refitted with them). Fits with \code{fixed.theta} also stop when the log-likelihood has not improved
by more than \eqn{10^{-7}} (relative) in 3 consecutive iterations.
The predicted frailties (\code{z}) correspond to the last E-step. For the non-parametric case, 
the M1-step is based on the coxph function from the survival package (with the logarithm of the current
frailty predictions as offset) and the cumulative baseline hazard is estimated by the Breslow estimator.
In this case, the reported log-likelihood is the profile log-likelihood obtained by replacing \eqn{\Lambda_0}
by its Breslow (nonparametric maximum likelihood) estimate, i.e., it includes the terms
\eqn{\sum_k d_k\log\Delta\hat\Lambda_0(t_{(k)})}. It can be used to compare different frailty
distributions with the same nonparametric baseline (for instance, through the AIC), but it is not comparable with
the log-likelihood of models with a parametric baseline. Standard errors are obtained from the Hessian of the profile
log-likelihood of \eqn{(\bm\beta, \theta)}, in which \eqn{\Lambda_0} is re-estimated (nonparametric maximum
likelihood) for each value of the parameters. For the test of \eqn{H_0: \theta = 0}, which lies
on the boundary of the parameter space, the likelihood ratio statistic has asymptotic null distribution
\eqn{0.5\chi^2_0 + 0.5\chi^2_1}. In this case the conditional maximization steps of the ECME algorithm (scale of the
Breslow estimator and frailty parameters) maximize this profile log-likelihood.

The remaining frailty distributions are parameterized so that E(Z)=1 and Var(Z)=\eqn{\theta}; see the
references for their densities and Laplace transforms. Standard errors are obtained from the inverse of the
numerical Hessian of the observed log-likelihood (profile log-likelihood for the nonparametric case), and the
delta method is used for the frailty variance when the model is fitted in terms of another frailty parameter.
P-values reported by summary are two-sided Wald tests.
}
\value{
an object of class "extrafrail" is returned. The object returned for this functions is a list containing the following
components:
\item{coefficients}{A named vector of coefficients}
\item{se}{A named vector of the standard errors for the estimated coefficients.}
\item{t}{The vector of times.}
\item{delta}{The failure indicators.}
\item{id}{A variable indicating the cluster which belongs each observation (recoded as 1, ..., m).}
\item{z}{The predicted frailty for each cluster, \eqn{E(Z_i\mid data)}.}
\item{x}{The regressor matrix based on formula (without intercept term).}
\item{dist}{The distribution assumed for the basal model.}
\item{dist.frail}{The distribution assumed for the frailty variable.}
\item{tau}{The Kendall's tau coefficient.}
\item{logLik}{The maximized log-likelihood function (profile log-likelihood for the non-parametric case; see Details).}
\item{iter}{The number of iterations of the (ECME) algorithm.}
\item{converged}{Logical indicating whether the convergence criterion was attained.}
\item{vcov}{The estimated covariance matrix of \code{coefficients} (inverse of the observed information, with the
delta method for the frailty variance); see \code{\link{vcov.extrafrail}}.}
\item{cluster.levels}{The original cluster labels (in the order used in \code{z}).}
\item{formula, call}{The model formula and the call.}
\item{data, prec, max.iter, fixed.theta}{The data and the settings of the fit (used by the profile likelihood
intervals).}
\item{Lambda0}{The observed times and the associated cumulative hazard function (only when the non-parametric
option is specified for the basal distribution)}
\item{part}{the partition time (only for piecewise exponential model).}
}
\references{
Liu C, Rubin DB (1994). The ECME algorithm: a simple extension of EM and ECM with faster monotone convergence. \emph{Biometrika}, 81, 633--648.

Gallardo, D.I., Bourguignon, M., Santibanez, J.L. (2025) The shared weighted Lindley frailty model for
clustered failure time data. Biometrical Journal, 67(2), e70044.

Kiprotich, G., Gallardo, D.I., Ramos, P.L., Augustin, T. (2025). A shared frailty regression model for
clustered survival data. Statistical Methods in Medical Research, 34(7), 1385-1412.

Kiprotich, G., Gallardo, D.I., Ramos, P.L., Augustin, T. (2026). On a new class of frailty regression models
for clustered survival data. Journal of Statistical Computation and Simulation, 96(6), 1273-1302.

Gallardo, D.I., Bourguignon, M., Romeo, J. (2024) Birnbaum-Saunders frailty regression 
models for clustered survival data. Statistics and Computing, 34, 141.

Leao, J., Leiva, V., Saulo, H., Tomazella, V. (2017). Birnbaum-Saunders frailty regression models:
Diagnostics and application to medical data. Biometrical journal, 59, 291-317.

Mota, A., Milani, E., Calsavara, V., Tomazella, V., Leao, J., Ramos, P., Ferreira, P., F., L. (2021).
Weighted lindley frailty model: estimation and application to lung cancer data. Lifetime Data
Analysis, 27, 561-587.

Tyagi, S., Pandey, A., Agiwal, V., Chesneau, C. (2021). Weighted Lindley multiplicative regression
frailty models under random censored data. Computational and Applied Mathematics, 40, 265.
}
\author{
Diego Gallardo, Marcelo Bourguignon, John Santibanez, Gilbert Kiprotich, Pedro Ramos, Thomas Augustin,
Zohreh Mohammadi, Paulo Ferreira and Gerson Primo.
}
\examples{
\donttest{
require(survival)
rats <- survival::rats
#Fit for WL frailty model
fit.WL <- frailty.fit(survival::Surv(time, status)~ rx+ survival::cluster(litter), 
dist.frail="WL", data = rats)
summary(fit.WL)
#Fit for gamma frailty model with Weibull baseline
fit.GA <- frailty.fit(survival::Surv(time, status) ~ rx + survival::cluster(litter), 
dist.frail="gamma", dist="weibull", data = rats)
summary(fit.GA)
#Piecewise exponential baseline (the first element of part must be 0;
#if it is not, 0 is added)
fit.pe <- frailty.fit(survival::Surv(time, status) ~ rx + survival::cluster(litter), 
dist.frail="gamma", dist="pe", part=c(0, 80, 95), data = rats)
summary(fit.pe)
#Gompertz and log-logistic baselines (simulated data)
dat <- simfrail(m = 200, ni = 2, dist.frail = "gamma", theta = 0.5, dist = "gompertz",
                rho = 0.8, lambda = 0.5, beta = c(0.5, -0.5), cens.rate = 0.2)
fit.gom <- frailty.fit(Surv(time, status) ~ x1 + x2 + cluster(cluster), data = dat,
                       dist.frail = "gamma", dist = "gompertz")
summary(fit.gom)
fit.ll <- frailty.fit(Surv(time, status) ~ x1 + x2 + cluster(cluster), data = dat,
                      dist.frail = "gamma", dist = "loglogistic")
AIC(fit.gom, fit.ll)
}
}
\seealso{
\code{\link{frailty.fit.all}} to fit all the frailty distributions, \code{\link{simfrail}} to simulate data,
\code{\link{summary.extrafrail}} and \code{\link{extrafrail-methods}} (\code{coef}, \code{vcov}, \code{logLik},
\code{confint}, \code{predict}).
}
% Add one or more standard keywords, see file 'KEYWORDS' in the
% R documentation directory (show via RShowDoc("KEYWORDS")):
% \keyword{ ~kwd1 }
% \keyword{ ~kwd2 }
% Use only one keyword per line.
% For non-standard keywords, use \concept instead of \keyword:
% \concept{ ~cpt1 }
% \concept{ ~cpt2 }
% Use only one concept per line.
