### 1.16

* documentation: DESCRIPTION and INDEX updated (new baselines and functions; `baseCH` removed from the index),
examples for the Gompertz and log-logistic baselines and cross references between the help pages.
* a singular Hessian (an estimate on the boundary of the parameter space, e.g. a misspecified frailty that drives
rho to 0) now gives NA standard errors instead of stopping the fit with an error.
* new baseline distribution `dist = "loglogistic"` (Lambda0(t) = log(1 + lambda t^rho); hazard decreasing for
rho <= 1 and unimodal for rho > 1) for the 12 frailties, also in `simfrail()` and `predict()`, with starting
values from the shared gamma frailty log-logistic model.
* `baseCH()` is no longer exported (it is now internal): the baseline cumulative hazard is obtained with
`predict(fit, times = t, type = "cumhaz", baseline = TRUE)`. The new argument `baseline = TRUE` of `predict`
computes, with all the covariates equal to 0, the baseline cumulative hazard and the baseline conditional and
marginal survival functions, for every baseline distribution (Weibull, exponential, Gompertz, log-logistic, piecewise
exponential and nonparametric).
* new baseline distribution `dist = "gompertz"` (hazard lambda exp(rho t), rho > 0) for the 12 frailties, also in
`simfrail()` and `predict()`. Starting values: Gompertz model without frailty and then shared gamma frailty
Gompertz model (closed-form marginal likelihood, several starting values of rho); without the second step, with
a large frailty variance the EM algorithm could end at a local maximum with rho close to 0. WL: the M-step with covariates had the Weibull hazard written
explicitly; it now uses the generic baseline functions (same results for the Weibull baseline).
* new function `frailty.fit.all()`: fits all the frailty distributions (or a subset) to the same data, regression
structure and baseline, with a comparison table (log-likelihood, AIC, BIC, theta, Kendall's tau, convergence,
time and warnings) and `print`, `summary` and `coef` methods.
* profile likelihood interval of theta: new root search (signed root statistic, started at the log-Wald limit,
linear extrapolation and Illinois method) and a likelihood-based stopping rule for the fits with theta fixed
(4-5 times faster; up to 45 times for TN close to the boundary, where the fits with theta fixed could reach
max.iter). The limits agree with the previous ones to about 1e-3.
* JSW: the restarts are run without standard errors, and only the restart that improves the likelihood is
refitted with them (same estimates; up to 2 times faster with the nonparametric baseline).
* new function `simfrail()`: simulation of clustered survival data (any of the 12 frailties; Weibull,
exponential or piecewise exponential baseline; covariates; random exponential and administrative censoring).
* `confint(fit, "theta", method = "profile")`: profile likelihood interval for the frailty variance
(refits with theta fixed, new argument `fixed.theta` of `frailty.fit`); `method = "log"`: Wald interval on the
log scale (logit scale for TN). Recommended when theta is close to the boundary of the parameter space.
* TN: when the estimate of theta is on the boundary (theta close to 1, the largest variance of a unit-mean TN
frailty) its standard error is not reported and a warning recommends the profile interval; a warning is also
given when theta is close to 0.
* JSW: the likelihood can have a local maximum with p on the boundary (p close to 0 or 1); when the estimate
of p is there, the algorithm is restarted from two other starting values and the fit with the largest
log-likelihood is kept (in simulations with theta = 2.5 and a nonparametric baseline, the previous estimates of
theta were biased upwards by 100% and the coverage of beta was 85%).
* stopping rule: after 200 iterations the algorithm also stops when the log-likelihood changes less than 1e-9
(relative) in 10 consecutive iterations (parameters on or near the boundary, e.g. theta close to 0 for WSU, WSH
and WAK, could reach max.iter without any change in the likelihood).
* Kendall's tau: computed in a protected way; when the model-specific computation fails (it made 0.1% of the
fits fail in simulations, mostly MBS, WSH, WSU, WAK and GE with theta close to 0) a generic numerical
computation from the Laplace transform is used. TN: stable evaluation for very large arguments.
* new methods: `coef`, `vcov`, `logLik` (hence `AIC` and `BIC`), `nobs`, `confint` and `predict`
(predicted frailties E[Z_i | data], linear predictor, cumulative hazard, conditional and marginal survival
functions). `frailty.fit` now returns the covariance matrix (`vcov`), the cluster labels, the formula and the call.
* TN: closed-form (stable recursion) evaluation of the log-likelihood and of the E-step, without numerical
integration (15-160 times faster, same results).
* GE: closed-form evaluation (moments of the logarithm of a beta variable) of the log-likelihood and of the
E-step (2-8 times faster; the previous numerical integration was inaccurate for alpha < 1 in clusters
without failures).
* non-parametric baseline: faster Breslow estimator (5-7 times faster fits).
* non-parametric baseline: standard errors from the Hessian of the profile log-likelihood of (beta, theta)
(Lambda0 re-estimated for each value of the parameters). Previous versions kept Lambda0 fixed, which
underestimated the standard errors (coverage of 80-90% in simulations); they now agree with coxph.
* JSW: joint conditional maximization of (p, gamma) in the ECME step; MBS: the conditional maximization
of Q for m (replaced by the ECME step) is no longer computed.
* non-parametric baseline (all frailties): the cumulative baseline hazard is now computed with the
Breslow estimator using the frailty offset. Previous versions used `basehaz()` with its default
centering, which rescaled the baseline and biased the estimates. `Lambda0` and `baseCH()` are also
affected. The profile log-likelihood is now returned (`logLik`) for this case.
* WSU and WAK: corrected the M-step (and the E-step weights for WAK); previous versions did not
reach the maximum likelihood estimates.
* MBS: the posterior probabilities of the latent BS component indicator are now computed from the
data (previously a fixed value was used), so the EM algorithm reaches the maximum likelihood estimates.
* GE: the piecewise exponential and exponential baselines now work; the frailty parameter is no longer
restricted to alpha <= 10 (which implied theta >= 0.18); predicted frailties are returned as `z`.
* TN: stable evaluation of the log-likelihood, E-step and Kendall's tau (the previous recursion for the
Laplace derivatives lost accuracy for clusters with many failures or large cumulative hazards);
removed leftover lines that overwrote `se` and `logLik` (pe/exponential baseline without covariates).
* WSU, WSH and WAK: wider search range for the frailty parameter; E-step computed on the log scale.
* MIG, MBS and JSW: the frailty variance is included in the convergence criterion; JSW M-step uses BFGS.
* numerical stability: exponentially scaled Bessel functions and log-scale sums in the likelihoods and
E-steps (IG, BS, MIG, MBS, JSW); faster computation of cluster sums.
* cluster identifiers can be factor, character or non-consecutive (they are recoded internally).
* `part` is validated; 0 is added when it is not the first element.
* piecewise exponential baseline: hazard and cumulative hazard computed directly (faster, no warnings).
* `summary.extrafrail`: p-values are now two-sided; the log-likelihood is printed.
* `print.extrafrail`: corrected the univariate/bivariate/multivariate label; WSH and WAK labels.
* `baseCH`: corrected the Weibull case (rho and lambda were swapped), the JSW model and the
non-parametric step function.
* `frailty.fit` returns `iter` and `converged` and warns when max.iter is reached.
* estimation algorithm (all frailties and baselines): ECME (Liu and Rubin, 1994). After the E-step and the
M-step of the baseline and regression parameters, the scale of the baseline cumulative hazard and the frailty
parameter(s) are updated by maximizing the observed log-likelihood (profile log-likelihood for the
non-parametric baseline). The algorithm remains monotone and converges in 5-30 iterations instead of hundreds
or thousands (near theta = 0 the EM algorithm stopped far from the maximum, even below the log-likelihood of
the model without frailty).
* starting values for the baseline from the model without frailty (Weibull regression or piecewise exponential
rates).
* non-parametric baseline: the E-step of TN, MIG, MBS, JSW, WSU, WSH and WAK used the regression coefficients
of the previous iteration together with the new Breslow estimator; BS used the previous value of phi.
* standard errors: numerical Hessian computed in two stages (steps relative to the size of each parameter,
then steps of 1% of the approximate standard errors) and inverted on the scaled parameters. This avoids NaN
when a parameter is very small (e.g. the Weibull lambda) and inaccurate standard errors when a parameter is
close to zero (e.g. the TN nu).
* comments in the code describing the non-parametric baseline case for all frailties (profile
log-likelihood, comparability of the AIC, standard errors and boundary LRT).
* documentation updated; examples use `survival::rats` (dependency on frailtyHL removed).

### 1.15

* option AK (Akash), WSH (weighted Shanker) and WSU (weighted Sujatha) were added in frailty.fit function

### 1.14

* corrected issue in frailty.fit function for option GE
* option JSW (Jorgensen-Seshadri-Whitmore) was added in frailty.fit function

### 1.13

* option GE (generalized exponential) was added in frailty.fit function

### 1.12

* corrected the frailty variance for the MIG and MBS models

### 1.11

* corrected the observed log-likelihood function for the MIG model
* option MBS (mixture of Birnbaum-Saunders) was added in frailty.fit function

### 1.10

* corrected the variance of frailty for the MIG model and its estimated standard error

### 1.9

* option MIG (mixture of inverse gaussian) was added in frailty.fit function

### 1.8

* removed dependency of frailtypack package

### 1.7

* option TN (truncated normal) was added in frailty.fit function

### 1.6

* fixed bugs in summary.extrafrail function to compute p-values

### 1.5

* option exp (exponential) was added in frailty.fit function as baseline model
* fixed bugs in summary.extrafrail function for pe distribution as baseline model

### 1.4

* option pe (piecewise exponential) was added in frailty.fit function as baseline model

### 1.3

* option BS (Birnbaum-Saunders) was added in frailty.fit function

### 1.2

* fixed bugs in summary.extrafrail function

### 1.1

* function frailtyWL was deprecated
* function frailty.fit was included. Besides the shared weighted Lindley frailty model, this
function allows to perform estimation for the shared gamma and shared inverse gaussian frailty
models.

