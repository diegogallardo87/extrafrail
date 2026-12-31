frailty.fit<- function (formula, data, dist.frail = "gamma", dist = "np", prec = 1e-04, 
    max.iter = 1000, part = NULL, fixed.theta = NULL) 
{
    if (!inherits(formula, "formula")) {
        if (inherits(formula, "data.frame")) 
            warning("You gave a data.frame instead of a formula.")
        stop("formula is not an object of type formula")
    }
    if (!inherits(data, "data.frame")) {
        if (inherits(data, "formula")) 
            warning("You gave a formula instead of a data.frame.")
        stop("data is not an object of type data.frame")
    }
    if (missing(formula)) 
        stop("Missing formula")
    if (missing(data)) 
        stop("Missing data")
    cluster <- function(x) x
    mf <- model.frame(formula, data)
    pos_cluster <- grep("cluster", names(mf))
    if (length(pos_cluster) != 1) 
        stop("misspecified or non-specified cluster")
    cluster <- mf[[pos_cluster]]
    Y <- mf[[1]]
    if (!inherits(Y, "Surv")) 
        stop("left hand side not a survival object")
    X1 <- model.matrix(formula, data)
    pos_cluster_X1 <- grep("cluster", colnames(X1))
    x <- X1[, -c(1, pos_cluster_X1), drop = FALSE]
    t <- Y[, 1]
    delta <- Y[, 2]
    if (is.null(dist)) 
        stop("dist must be specified")
    if (is.null(prec)) 
        stop("prec must be specified")
    if (is.null(max.iter)) 
        stop("max.iter must be specified")
    t <- c(t)
    delta <- c(delta)
    cluster <- c(cluster)
    ## clusters are recoded as 1, ..., m (allows factor, character and
    ## non-consecutive identifiers)
    cluster.levels <- levels(factor(cluster))
    cluster <- as.integer(factor(cluster))
    ind = cluster
    max.iter <- round(max.iter)
    if (!any(dist.frail == c("gamma", "GA", "IG", "WL", "BS", 
        "TN", "MIG","MBS","GE","JSW","WSH","WSU","WAK"))) 
        stop("frailty distribution is not recognized")
    if (dist.frail == "gamma") 
        dist.frail = "GA"
    if (!any(dist == c("np", "weibull", "pe", "exponential", "gompertz", "loglogistic"))) 
        stop("distribution for time-to-event is not recognized")
    if (length(t) != length(delta)) 
        stop("t and delta don't have the same length")
    if (length(t) != length(cluster)) 
        stop("t and cluster don't have the same length")
    if (prec > 1) 
        stop("prec is too high")
    if (max.iter <= 0) 
        stop("max.iter at least 1")
    if (dist == "pe") {
        if (is.null(part)) 
            stop("part must be specified for the piecewise exponential distribution")
        part <- sort(unique(as.numeric(part)))
        if (any(part < 0)) 
            stop("part must contain non-negative values")
        if (part[1] != 0) 
            part <- c(0, part)
    }
    ## frailty variance fixed (profile likelihood; see confint.extrafrail)
    .ef.state$fix <- NULL
    if (!is.null(fixed.theta)) {
        if (length(fixed.theta) != 1 || !is.finite(fixed.theta) || fixed.theta <= 0)
            stop("fixed.theta must be a positive number")
        .ef.state$fix <- .fix.spec(dist.frail, fixed.theta)
        on.exit(.ef.state$fix <- NULL, add = TRUE)
    }
    H.base <- function(t, lambda, rho = 1, dist, part = NULL) {
        if (dist == "weibull") {
            Lambda0 <- lambda * t^rho
        }
        ## Gompertz: hazard lambda * exp(rho * t), rho > 0
        if (dist == "gompertz") {
            Lambda0 <- lambda * expm1(rho * t)/rho
        }
        ## log-logistic: Lambda0(t) = log(1 + lambda t^rho)
        if (dist == "loglogistic") {
            Lambda0 <- log1p(lambda * t^rho)
        }
        if (dist == "pe") {
            idx <- findInterval(t, part)
            cumH <- c(0, cumsum(lambda[-length(lambda)] * diff(part)))
            Lambda0 <- cumH[idx] + lambda[idx] * (t - part[idx])
        }
        Lambda0
    }
    h.base <- function(t, lambda, rho = 1, dist, log = TRUE, 
        part = NULL) {
        if (dist == "weibull") {
            log.lambda0 <- log(lambda) + log(rho) + (rho - 1) * 
                log(t)
        }
        if (dist == "gompertz") {
            log.lambda0 <- log(lambda) + rho * t
        }
        if (dist == "loglogistic") {
            log.lambda0 <- log(lambda) + log(rho) + (rho - 1) * log(t) - log1p(lambda * t^rho)
        }
        if (dist == "pe") {
            log.lambda0 <- log(lambda[findInterval(t, part)])
        }
        log.lambda0
    }
    frailtyGA <- function(formula, data, dist = "np", prec = 1e-04, 
        max.iter = 1000, part = NULL) {
        prof.GA <- function(theta, z, logz) {
            ll = -(1/theta) * log(theta) - lgamma(1/theta) + 
                (1/theta - 1) * logz - z/theta
            -sum(ll)
        }
        fail.cluster <- function(delta, indice) as.vector(rowsum(as.vector(delta), 
            indice, reorder = TRUE))
        tau.GA <- function(theta) {
            theta/(theta + 2)
        }
        if (dist == "weibull" || dist == "gompertz" || dist == "loglogistic") {
            observed.llike.0.ga.dist <- function(eta, t, delta, 
                ind, dist, part = NULL) {
                rho = eta[1]
                lambda = eta[2]
                theta = eta[3]
                Lambda0 = H.base(t, lambda, rho, dist)
                log.lambda0 = h.base(t, lambda, rho, dist)
                r = fail.cluster(delta, ind)
                a = r + 1/theta
                b = fail.cluster(Lambda0, ind) + 1/theta
                P1 = -lgamma(1/theta) - (1/theta) * log(theta) + 
                  lgamma(a) - a * log(b)
                P2 = delta * log.lambda0
                -(sum(P1) + sum(P2))
            }
            observed.llike.ga.dist <- function(eta, t, delta, 
                x, ind, dist, part = NULL) {
                beta = eta[1:ncol(x)]
                rho = eta[ncol(x) + 1]
                lambda = eta[ncol(x) + 2]
                theta = eta[ncol(x) + 3]
                Lambda0 = H.base(t, lambda, rho, dist)
                log.lambda0 = h.base(t, lambda, rho, dist)
                r = fail.cluster(delta, ind)
                a = r + 1/theta
                b = fail.cluster(Lambda0 * exp(x %*% beta), ind) + 
                  1/theta
                P1 = -lgamma(1/theta) - (1/theta) * log(theta) + 
                  lgamma(a) - a * log(b)
                P2 = delta * x %*% beta + delta * log.lambda0
                -(sum(P1) + sum(P2))
            }
            observed.llike.ga.dist.Q1.0 <- function(eta, theta, 
                z, t, delta, x, ind, dist, part = NULL) {
                rho = exp(eta[1])
                lambda = exp(eta[2])
                Lambda0 = H.base(t, lambda, rho, dist)
                log.lambda0 = h.base(t, lambda, rho, dist)
                P1 = delta * log.lambda0 - z[ind] * Lambda0
                -sum(P1)
            }
            observed.llike.ga.dist.Q1 <- function(eta, theta, 
                z, t, delta, x, ind, dist, part = NULL) {
                beta = eta[1:ncol(x)]
                rho = exp(eta[ncol(x) + 1])
                lambda = exp(eta[ncol(x) + 2])
                Lambda0 = H.base(t, lambda, rho, dist)
                log.lambda0 = h.base(t, lambda, rho, dist)
                P1 = delta * x %*% beta + delta * log.lambda0 - 
                  z[ind] * Lambda0 * exp(x %*% beta)
                -sum(P1)
            }
            m = length(t)
            theta.last = 0.5
            z.last = rep(1, m)
            logz.last = rep(0, m)
            r = fail.cluster(delta, cluster)
            dif = 10
            i = 1
            rho.last = 1
            lambda.last = 1
            if (ncol(x) == 0) {
                ## starting values: Weibull fit without frailty
                sr.aux = survreg(Surv(t, delta) ~ 1, dist = "weibull")
                rho.last = unname(1/sr.aux$scale)
                lambda.last = unname(exp(-coef(sr.aux)[1]/sr.aux$scale))
                if (dist == "gompertz") { gs <- .gomp.start(t, delta, NULL, cluster); rho.last <- gs$rho; lambda.last <- gs$lambda }
                if (dist == "loglogistic") { gs <- .llog.start(t, delta, NULL, cluster); rho.last <- gs$rho; lambda.last <- gs$lambda }
                while (i <= max.iter & dif > prec) {
                  Lambda0.last = H.base(t, lambda.last, rho.last, 
                    dist)
                  a.aux = r + 1/theta.last
                  b.aux = fail.cluster(Lambda0.last, cluster) + 
                    1/theta.last
                  z.new = a.aux/b.aux
                  logz.new = digamma(a.aux) - log(b.aux)
                  aux.1 = optim(c(log(rho.last), log(lambda.last)), 
                    observed.llike.ga.dist.Q1.0, method = "BFGS", 
                    theta = theta.last, z = z.new, t = t, delta = delta, 
                    x = x, ind = ind, dist = dist)
                  rho.new = exp(aux.1$par[1])
                  lambda.new = exp(aux.1$par[2])
                  theta.new = optim(theta.last, prof.GA, z = z.new, 
                    logz = logz.new, method = "Brent", lower = 1e-04, 
                    upper = 20)$par
                  ## ECME: CM-steps on the observed log-likelihood (scale of the
                  ## baseline hazard, then frailty parameter); monotone in the likelihood
                  .ecme.env(observed.llike.0.ga.dist, c("rho.new", "lambda.new", "theta.new"), scale = "lambda.new",
                    frail = c("theta.new"), lower = c(0, 0, 1e-04), upper = c(Inf, Inf, 20),
                    env = environment(), post = NULL, t = t, delta = delta, 
                  ind = cluster, dist = dist)
                  dif = max(abs(c(rho.last, lambda.last, theta.last) - 
                    c(rho.new, lambda.new, theta.new)))
                  theta.last = theta.new
                  rho.last = rho.new
                  lambda.last = lambda.new
                  z.last = z.new
                  i = i + 1
                }
                aux.se = .hessian.sc(observed.llike.0.ga.dist, x0 = c(rho.last, 
                  lambda.last, theta.last), t = t, delta = delta, 
                  ind = cluster, dist = dist)
                se = sqrt(diag(.solve.sc(aux.se)))
                llike.obs = -observed.llike.0.ga.dist(c(rho.last, 
                  lambda.last, theta.last), t = t, delta = delta, 
                  ind = cluster, dist = dist)
                para = c(rho.new, lambda.new, theta.new)
                names(para) = names(se) = c("rho", "lambda", 
                  "theta")
            }
            if (ncol(x) > 0) {
                cox.aux = survreg(Surv(t, delta) ~ x, dist = "weibull")
                beta.last = -coef(cox.aux)[-1]/cox.aux$scale
                lambda.last = exp(-coef(cox.aux)[1]/cox.aux$scale)
                rho.last = 1/cox.aux$scale
                if (dist == "gompertz") { gs <- .gomp.start(t, delta, x, cluster); beta.last <- gs$beta; rho.last <- gs$rho; lambda.last <- gs$lambda }
                if (dist == "loglogistic") { gs <- .llog.start(t, delta, x, cluster); beta.last <- gs$beta; rho.last <- gs$rho; lambda.last <- gs$lambda }
                while (i <= max.iter & dif > prec) {
                  Lambda0.last = H.base(t, lambda.last, rho.last, 
                    dist)
                  a.aux = r + 1/theta.last
                  b.aux = fail.cluster(Lambda0.last * exp(x %*% 
                    beta.last), cluster) + 1/theta.last
                  z.new = a.aux/b.aux
                  logz.new = digamma(a.aux) - log(b.aux)
                  aux.1 = optim(c(beta.last, log(rho.last), log(lambda.last)), 
                    observed.llike.ga.dist.Q1, method = "BFGS", 
                    theta = theta.last, z = z.new, t = t, delta = delta, 
                    x = x, ind = ind, dist = dist)
                  beta.new = aux.1$par[1:ncol(x)]
                  rho.new = exp(aux.1$par[ncol(x) + 1])
                  lambda.new = exp(aux.1$par[ncol(x) + 2])
                  theta.new = optim(theta.last, prof.GA, z = z.new, 
                    logz = logz.new, method = "Brent", lower = 1e-04, 
                    upper = 20)$par
                  ## ECME: CM-steps on the observed log-likelihood (scale of the
                  ## baseline hazard, then frailty parameter); monotone in the likelihood
                  .ecme.env(observed.llike.ga.dist, c("beta.new", "rho.new", "lambda.new", "theta.new"), scale = "lambda.new",
                    frail = c("theta.new"), lower = c(-Inf, 0, 0, 1e-04), upper = c(Inf, Inf, Inf, 20),
                    env = environment(), post = NULL, t = t, 
                  x = x, delta = delta, ind = cluster, dist = dist)
                  dif = max(abs(c(beta.last, rho.last, lambda.last, 
                    theta.last) - c(beta.new, rho.new, lambda.new, 
                    theta.new)))
                  beta.last = beta.new
                  theta.last = theta.new
                  rho.last = rho.new
                  lambda.last = lambda.new
                  z.last = z.new
                  i = i + 1
                }
                aux.se = .hessian.sc(observed.llike.ga.dist, x0 = c(beta.last, 
                  rho.last, lambda.last, theta.last), t = t, 
                  x = x, delta = delta, ind = cluster, dist = dist)
                se = sqrt(diag(.solve.sc(aux.se)))
                llike.obs = -observed.llike.ga.dist(c(beta.last, 
                  rho.last, lambda.last, theta.last), t = t, 
                  x = x, delta = delta, ind = cluster, dist = dist)
                para = c(beta.last, rho.last, lambda.last, theta.last)
                names(para) = names(se) = c(colnames(x), "rho", 
                  "lambda", "theta")
            }
            object.out <- list(coefficients = para, se = se, 
                z = z.new)
            class(object.out) <- "extrafrail"
            object.out$t <- t
            object.out$delta <- delta
            object.out$id <- cluster
            object.out$x <- x
            object.out$dist <- dist
            object.out$dist.frail <- "GA"
            object.out$tau <- .safe.num(tau.GA(theta.last))
            object.out$logLik <- llike.obs
        }
        if (dist == "pe" | dist == "exponential") {
            dist.aux = "pe"
            if (dist == "exponential") {
                dist = "pe"
                part = 0
                dist.aux = "exponential"
            }
            observed.llike.0.ga.dist <- function(eta, t, delta, 
                ind, dist, part = NULL) {
                lambda = eta[1:length(part)]
                theta = eta[length(part) + 1]
                Lambda0 = H.base(t, lambda = lambda, dist = dist, 
                  part = part)
                log.lambda0 = h.base(t, lambda = lambda, dist = dist, 
                  part = part)
                r = fail.cluster(delta, ind)
                a = r + 1/theta
                b = fail.cluster(Lambda0, ind) + 1/theta
                P1 = -lgamma(1/theta) - (1/theta) * log(theta) + 
                  lgamma(a) - a * log(b)
                P2 = delta * log.lambda0
                -(sum(P1) + sum(P2))
            }
            observed.llike.ga.dist <- function(eta, t, delta, 
                x, ind, dist, part = NULL) {
                beta = eta[1:ncol(x)]
                lambda = eta[ncol(x) + 1:length(part)]
                theta = eta[ncol(x) + length(part) + 1]
                Lambda0 = H.base(t, lambda = lambda, dist = dist, 
                  part = part)
                log.lambda0 = h.base(t, lambda = lambda, dist = dist, 
                  part = part)
                r = fail.cluster(delta, ind)
                a = r + 1/theta
                b = fail.cluster(Lambda0 * exp(x %*% beta), ind) + 
                  1/theta
                P1 = -lgamma(1/theta) - (1/theta) * log(theta) + 
                  lgamma(a) - a * log(b)
                P2 = delta * x %*% beta + delta * log.lambda0
                -(sum(P1) + sum(P2))
            }
            observed.llike.ga.dist.Q1.0 <- function(eta, theta, 
                z, t, delta, x, ind, dist, part = NULL) {
                lambda = exp(eta[1:length(part)])
                Lambda0 = H.base(t, lambda = lambda, dist = dist, 
                  part = part)
                log.lambda0 = h.base(t, lambda = lambda, dist = dist, 
                  part = part)
                P1 = delta * log.lambda0 - z[ind] * Lambda0
                -sum(P1)
            }
            observed.llike.ga.dist.Q1 <- function(eta, theta, 
                z, t, delta, x, ind, dist, part = NULL) {
                beta = eta[1:ncol(x)]
                lambda = exp(eta[ncol(x) + 1:length(part)])
                Lambda0 = H.base(t, lambda = lambda, dist = dist, 
                  part = part)
                log.lambda0 = h.base(t, lambda = lambda, dist = dist, 
                  part = part)
                P1 = delta * x %*% beta + delta * log.lambda0 - 
                  z[ind] * Lambda0 * exp(x %*% beta)
                -sum(P1)
            }
            m = length(t)
            theta.last = 0.5
            z.last = rep(1, m)
            logz.last = rep(0, m)
            r = fail.cluster(delta, cluster)
            dif = 10
            i = 1
	    lambda.last = rep(1/mean(t[which(delta==1)]), 
                      length(part))
            if (ncol(x) == 0) {
                ## starting values: piecewise exponential fit without frailty
                lambda.last = .pe.start(t, delta, part, 0)
                while (i <= max.iter & dif > prec) {
                  Lambda0.last = H.base(t, lambda = lambda.last, 
                    dist = dist, part = part)
                  a.aux = r + 1/theta.last
                  b.aux = fail.cluster(Lambda0.last, cluster) + 
                    1/theta.last
                  z.new = a.aux/b.aux
                  logz.new = digamma(a.aux) - log(b.aux)
                  aux.1 = optim(log(lambda.last), observed.llike.ga.dist.Q1.0, 
                    method = "BFGS", theta = theta.last, z = z.new, 
                    t = t, delta = delta, x = x, ind = ind, dist = dist, 
                    part = part)
                  lambda.new = exp(aux.1$par)
                  theta.new = optim(theta.last, prof.GA, z = z.new, 
                    logz = logz.new, method = "Brent", lower = 1e-04, 
                    upper = 20)$par
                  ## ECME: CM-steps on the observed log-likelihood (scale of the
                  ## baseline hazard, then frailty parameter); monotone in the likelihood
                  .ecme.env(observed.llike.0.ga.dist, c("lambda.new", "theta.new"), scale = "lambda.new",
                    frail = c("theta.new"), lower = c(0, 1e-04), upper = c(Inf, 20),
                    env = environment(), post = NULL, t = t, delta = delta, ind = cluster, 
                  dist = dist, part = part)
                  dif = max(abs(c(lambda.last, theta.last) - 
                    c(lambda.new, theta.new)))
                  theta.last = theta.new
                  lambda.last = lambda.new
                  z.last = z.new
                  i = i + 1
                }
                aux.se = .hessian.sc(observed.llike.0.ga.dist, x0 = c(lambda.last, 
                  theta.last), t = t, delta = delta, ind = cluster, 
                  dist = dist, part = part)
                se = sqrt(diag(.solve.sc(aux.se)))
                llike.obs = -observed.llike.0.ga.dist(c(lambda.last, 
                  theta.last), t = t, delta = delta, ind = cluster, 
                  dist = dist, part = part)
                para = c(lambda.new, theta.new)
                names(para) = names(se) = c(paste("lambda", 1:length(part), 
                  sep = ""), "theta")
                if (dist.aux == "exponential") 
                  names(para) = names(se) = c("lambda", "theta")
            }
            if (ncol(x) > 0) {
                cox.aux = survreg(Surv(t, delta) ~ x, dist = "weibull")
                beta.last = -coef(cox.aux)[-1]/cox.aux$scale
                lambda.last = rep(1/mean(t[which(delta==1)]), 
                  length(part))
                ## starting values: piecewise exponential fit without frailty
                lambda.last = .pe.start(t, delta, part, c(x %*% beta.last))
                while (i <= max.iter & dif > prec) {
                  Lambda0.last = H.base(t, lambda = lambda.last, 
                    dist = dist, part = part)
                  a.aux = r + 1/theta.last
                  b.aux = fail.cluster(Lambda0.last * exp(x %*% 
                    beta.last), cluster) + 1/theta.last
                  z.new = a.aux/b.aux
                  logz.new = digamma(a.aux) - log(b.aux)
                  aux.1 = optim(c(beta.last, log(lambda.last)), 
                    observed.llike.ga.dist.Q1, method = "BFGS", 
                    theta = theta.last, z = z.new, t = t, delta = delta, 
                    x = x, ind = ind, dist = dist, part = part)
                  beta.new = aux.1$par[1:ncol(x)]
                  lambda.new = exp(aux.1$par[ncol(x) + 1:length(part)])
                  theta.new = optim(theta.last, prof.GA, z = z.new, 
                    logz = logz.new, method = "Brent", lower = 1e-04, 
                    upper = 20)$par
                  ## ECME: CM-steps on the observed log-likelihood (scale of the
                  ## baseline hazard, then frailty parameter); monotone in the likelihood
                  .ecme.env(observed.llike.ga.dist, c("beta.new", "lambda.new", "theta.new"), scale = "lambda.new",
                    frail = c("theta.new"), lower = c(-Inf, 0, 1e-04), upper = c(Inf, Inf, 20),
                    env = environment(), post = NULL, t = t, x = x, delta = delta, 
                  ind = cluster, dist = dist, part = part)
                  dif = max(abs(c(beta.last, lambda.last, theta.last) - 
                    c(beta.new, lambda.new, theta.new)))
                  beta.last = beta.new
                  theta.last = theta.new
                  lambda.last = lambda.new
                  z.last = z.new
                  i = i + 1
                }
                aux.se = .hessian.sc(observed.llike.ga.dist, x0 = c(beta.last, 
                  lambda.last, theta.last), t = t, x = x, delta = delta, 
                  ind = cluster, dist = dist, part = part)
                se = sqrt(diag(.solve.sc(aux.se)))
                llike.obs = -observed.llike.ga.dist(c(beta.last, 
                  lambda.last, theta.last), t = t, x = x, delta = delta, 
                  ind = cluster, dist = dist, part = part)
                para = c(beta.last, lambda.last, theta.last)
                names(para) = names(se) = c(colnames(x), paste("lambda", 
                  1:length(part), sep = ""), "theta")
                if (dist.aux == "exponential") 
                  names(para) = names(se) = c(colnames(x), "lambda", 
                    "theta")
            }
            object.out <- list(coefficients = para, se = se, 
                z = z.new)
            class(object.out) <- "extrafrail"
            object.out$t <- t
            object.out$delta <- delta
            object.out$id <- cluster
            object.out$x <- x
            object.out$dist <- dist.aux
            object.out$dist.frail <- "GA"
            object.out$tau <- .safe.num(tau.GA(theta.last))
            object.out$logLik <- llike.obs
            if (dist.aux == "pe") 
                object.out$part <- part
        }
        ## Nonparametric baseline. Lambda0 is estimated by the Breslow estimator
        ## (jumps at the observed failure times) with the log of the current
        ## frailty predictions as offset (M1-step via coxph). The reported
        ## log-likelihood is the profile (NPMLE) log-likelihood
        ## l(beta, theta) = sum_i log[(-1)^r_i L^(r_i)(s_i)] + sum delta*x'beta
        ##                 + sum_k d_k log(dLambda0(t_k)),
        ## obtained by replacing Lambda0 by its Breslow estimate. It can be used
        ## to compare frailty distributions fitted with the same nonparametric
        ## baseline (AIC), but it is not comparable with the log-likelihood of
        ## models with a parametric baseline. Standard errors are obtained from
        ## the Hessian of the profile log-likelihood (see .np.profile.hess). For
        ## H0: theta = 0 (boundary of the parameter space) the LRT statistic has
        ## asymptotic null distribution 0.5*chi2(0) + 0.5*chi2(1). The algorithm is
        ## an ECME: after the coxph step, the scale of the Breslow estimator and
        ## the frailty parameter(s) are updated by maximizing this profile
        ## log-likelihood (see .ecme.np.env).
        if (dist == "np") {
            observed.llike.0.ga <- function(eta, t, delta, ind, 
                cox.aux, pc = FALSE) {
                theta = eta
                Lambda0 = cumhazard.basal(t, cox.aux)
                r = fail.cluster(delta, ind)
                a = r + 1/theta
                b = fail.cluster(Lambda0, ind) + 1/theta
                P1 = -lgamma(1/theta) - (1/theta) * log(theta) + 
                  lgamma(a) - a * log(b)
                if (pc) return(P1)
                -sum(P1)
            }
            observed.llike.ga <- function(eta, t, delta, x, ind, 
                cox.aux, pc = FALSE) {
                theta = eta[length(eta)]
                beta = eta[-length(eta)]
                Lambda0 = cumhazard.basal(t, cox.aux)
                r = fail.cluster(delta, ind)
                a = r + 1/theta
                b = fail.cluster(Lambda0 * exp(x %*% beta), ind) + 
                  1/theta
                P1 = -lgamma(1/theta) - (1/theta) * log(theta) + 
                  lgamma(a) - a * log(b)
                P2 = delta * x %*% beta
                if (pc) return(P1)
                -(sum(P1) + sum(P2))
            }
            cumhazard.basal <- function(t, coxph.object) .breslow(t, 
                delta, coxph.object$lp.full)
            m = length(t)
            theta.last = 0.5
            z.last = rep(1, m)
            logz.last = rep(0, m)
            r = fail.cluster(delta, cluster)
            dif = 10
            i = 1
            if (ncol(x) == 0) {
                while (i <= max.iter & dif > prec) {
                  cox.aux = coxph(Surv(t, delta) ~ offset(log(z.last[cluster])))
                  cox.aux$lp.full = log(z.last[cluster])
                  ## ECME: CM-steps on the observed (profile) log-likelihood: scale of
                  ## the Breslow estimator, then frailty parameter(s)
                  .ecme.np.env(observed.llike.0.ga, beta = FALSE, frail = c("theta.last"),
                    lower = c(1e-04), upper = c(20), env = environment(),
                    post = NULL, t = t, delta = delta, ind = cluster)
                  Lambda0.new = cumhazard.basal(t, cox.aux)
                  a.aux = r + 1/theta.last
                  b.aux = fail.cluster(Lambda0.new, cluster) + 
                    1/theta.last
                  z.new = a.aux/b.aux
                  logz.new = digamma(a.aux) - log(b.aux)
                  theta.new = optim(theta.last, prof.GA, z = z.new, 
                    logz = logz.new, method = "Brent", lower = 1e-04, 
                    upper = 20)$par
                  ## the frailty parameter(s) of this iteration are the ECME ones
                  theta.new = theta.last
                  dif = max(abs(theta.last - theta.new))
                  dif = max(dif, .ecme.dif)
                  theta.last = theta.new
                  z.last = z.new
                  logz.last = logz.new
                  i = i + 1
                }
                aux.se = .np.profile.hess(observed.llike.0.ga, x0 = c(theta.last), nb = 0, env = environment(), 
                  t = t, delta = delta, ind = cluster)
                llike.obs = -observed.llike.0.ga(c(theta.last), 
                  t = t, delta = delta, ind = cluster, cox.aux = cox.aux) + 
                  .breslow.jump.ll(t, delta, cox.aux$lp.full)
                se = sqrt(diag(.solve.sc(aux.se)))
                para = c(theta.new)
                names(para) = names(se) = c("theta")
            }
            if (ncol(x) > 0) {
                cox.aux = coxph(Surv(t, delta) ~ x)
                beta.last = coef(cox.aux)
                while (i <= max.iter & dif > prec) {
                  cox.aux = coxph(Surv(t, delta) ~ x + offset(log(z.last[cluster])))
                  cox.aux$lp.full = c(x %*% coef(cox.aux)) + log(z.last[cluster])
                  beta.new = coef(cox.aux)
                  ## ECME: CM-steps on the observed (profile) log-likelihood: scale of
                  ## the Breslow estimator, then frailty parameter(s)
                  .ecme.np.env(observed.llike.ga, beta = TRUE, frail = c("theta.last"),
                    lower = c(1e-04), upper = c(20), env = environment(),
                    post = NULL, t = t, delta = delta, x = x, ind = cluster)
                  Lambda0.new = cumhazard.basal(t, cox.aux)
                  a.aux = r + 1/theta.last
                  b.aux = fail.cluster(Lambda0.new * exp(x %*% 
                    beta.new), cluster) + 1/theta.last
                  z.new = a.aux/b.aux
                  logz.new = digamma(a.aux) - log(b.aux)
                  theta.new = optim(theta.last, prof.GA, z = z.new, 
                    logz = logz.new, method = "Brent", lower = 1e-04, 
                    upper = 20)$par
                  ## the frailty parameter(s) of this iteration are the ECME ones
                  theta.new = theta.last
                  dif = max(abs(c(beta.last, theta.last) - c(beta.new, 
                    theta.new)))
                  dif = max(dif, .ecme.dif)
                  beta.last = beta.new
                  theta.last = theta.new
                  z.last = z.new
                  i = i + 1
                }
                aux.se = .np.profile.hess(observed.llike.ga, x0 = c(beta.last, 
                  theta.last), nb = ncol(x), env = environment(), t = t, delta = delta, x = x, ind = cluster)
                llike.obs = -observed.llike.ga(c(beta.last, 
                  theta.last), t = t, delta = delta, x = x, ind = cluster, 
                  cox.aux = cox.aux) + 
                  .breslow.jump.ll(t, delta, cox.aux$lp.full)
                se = sqrt(diag(.solve.sc(aux.se)))
                para = c(beta.new, theta.new)
                names(para) = names(se) = c(colnames(x), "theta")
            }
            bb = list(time = sort(unique(t)))
            bb$hazard = .breslow(t, delta, cox.aux$lp.full, at = bb$time)
            Lambda0 = cbind(bb$time, bb$hazard)
            colnames(Lambda0) = c("time", "hazard")
            object.out <- list(coefficients = para, se = se, 
                z = z.new)
            class(object.out) <- "extrafrail"
            object.out$t <- t
            object.out$delta <- delta
            object.out$id <- cluster
            object.out$Lambda0 <- Lambda0
            object.out$logLik <- llike.obs
            object.out$x <- x
            object.out$dist <- dist
            object.out$dist.frail <- "GA"
            object.out$tau <- .safe.num(tau.GA(theta.last))
        }
        object.out$vcov <- .vcov.ef(aux.se, function(q) q, 1, names(object.out$coefficients), object.out$se)
        object.out$iter <- i - 1
        object.out$converged <- (dif <= prec)
        object.out
    }
    frailtyWL <- function(formula, data, dist = "np", prec = 1e-04, 
        max.iter = 1000, part = NULL) {
        prof.WL <- function(theta, z, kappa) {
            phi = 4/(theta * (theta + 4))
            alpha = sqrt(phi * (phi + 1))
            ll = (phi + 1) * log(alpha) - log(alpha + phi) - 
                lgamma(phi) + (phi - 1) * kappa - alpha * z
            -sum(ll)
        }
        fail.cluster <- function(delta, indice) as.vector(rowsum(as.vector(delta), 
            indice, reorder = TRUE))
        tau.WL <- function(theta) {
            a = theta * (theta + 4)/(2 * (theta + 2))
            b = 4/(theta * (theta + 4))
            aux.int <- function(x, theta) {
                a = theta * (theta + 4)/(2 * (theta + 2))
                b = 4/(theta * (theta + 4))
                x * (1 + a * x)^(-2 * b - 4) * (1 + theta * x/2) * 
                  (1 + theta * (x + 1)/(theta + 2))
            }
            4 * a * (1 + b) * integrate(aux.int, lower = 0, upper = Inf, 
                theta = theta)$value - 1
        }
        if (dist == "weibull" || dist == "gompertz" || dist == "loglogistic") {
            observed.llike.0.dist <- function(eta, t, delta, 
                ind, dist, part = NULL) {
                rho = eta[1]
                lambda = eta[2]
                theta = eta[3]
                Lambda0 = H.base(t, lambda, rho, dist)
                log.lambda0 = h.base(t, lambda, rho, dist)
                r = fail.cluster(delta, ind)
                a = theta * (theta + 4)/(2 * (theta + 2))
                b = 4/(theta * (theta + 4))
                a.i = 1/(fail.cluster(Lambda0, ind) + 1/a)
                b.i = r + b
                P1 = log(theta) - log(2) - (b + 1) * log(a) - 
                  lgamma(b) + lgamma(b.i) + b.i * log(a.i) + 
                  log1p(a.i * b.i)
                P2 = delta * log.lambda0
                -(sum(P1) + sum(P2))
            }
            observed.llike.dist <- function(eta, t, delta, x, 
                ind, dist, part = NULL) {
                beta = eta[1:ncol(x)]
                rho = eta[ncol(x) + 1]
                lambda = eta[ncol(x) + 2]
                theta = eta[ncol(x) + 3]
                Lambda0 = H.base(t, lambda, rho, dist)
                log.lambda0 = h.base(t, lambda, rho, dist)
                r = fail.cluster(delta, ind)
                a = theta * (theta + 4)/(2 * (theta + 2))
                b = 4/(theta * (theta + 4))
                a.i = 1/(fail.cluster(Lambda0 * exp(x %*% beta), 
                  ind) + 1/a)
                b.i = r + b
                P1 = log(theta) - log(2) - (b + 1) * log(a) - 
                  lgamma(b) + lgamma(b.i) + b.i * log(a.i) + 
                  log1p(a.i * b.i)
                P2 = delta * x %*% beta + delta * log.lambda0
                -(sum(P1) + sum(P2))
            }
            observed.llike.wl.dist.Q1.0 <- function(eta, theta, 
                z, t, delta, x, ind, dist, part = NULL) {
                rho = exp(eta[1])
                lambda = exp(eta[2])
                phi = (1 + sqrt(3 * theta + 1) - theta)/theta
                Lambda0 = H.base(t, lambda, rho, dist)
                log.lambda0 = h.base(t, lambda, rho, dist)
                P1 = delta * log.lambda0 - z[ind] * Lambda0
                -sum(P1)
            }
            observed.llike.wl.dist.Q1 <- function(eta, theta, 
                z, t, delta, x, ind, dist, part = NULL) {
                beta = eta[1:ncol(x)]
                rho = exp(eta[ncol(x) + 1])
                lambda = exp(eta[ncol(x) + 2])
                phi = (1 + sqrt(3 * theta + 1) - theta)/theta
                Lambda0 = H.base(t, lambda, rho, dist)
                log.lambda0 = h.base(t, lambda, rho, dist)
                P1 = delta * x %*% beta + delta * log.lambda0 - 
                  z[ind] * Lambda0 * exp(x %*% beta)
                -sum(P1)
            }
            m = length(t)
            theta.last = 0.5
            z.last = rep(1, m)
            kappa.last = rep(0, m)
            r = fail.cluster(delta, cluster)
            dif = 10
            i = 1
            rho.last = 1
            lambda.last = 1
            if (ncol(x) == 0) {
                ## starting values: Weibull fit without frailty
                sr.aux = survreg(Surv(t, delta) ~ 1, dist = "weibull")
                rho.last = unname(1/sr.aux$scale)
                lambda.last = unname(exp(-coef(sr.aux)[1]/sr.aux$scale))
                if (dist == "gompertz") { gs <- .gomp.start(t, delta, NULL, cluster); rho.last <- gs$rho; lambda.last <- gs$lambda }
                if (dist == "loglogistic") { gs <- .llog.start(t, delta, NULL, cluster); rho.last <- gs$rho; lambda.last <- gs$lambda }
                while (i <= max.iter & dif > prec) {
                  Lambda0.last = H.base(t, lambda.last, rho.last, 
                    dist)
                  phi.aux = 4/(theta.last * (theta.last + 4)) + 
                    r
                  alpha.aux = 2 * (theta.last + 2)/(theta.last * 
                    (theta.last + 4)) + fail.cluster(Lambda0.last, 
                    cluster)
                  z.new = phi.aux * (alpha.aux + phi.aux + 1)/(alpha.aux * 
                    (alpha.aux + phi.aux))
                  kappa.new = -alpha.aux/(phi.aux * (alpha.aux + 
                    phi.aux)) + digamma(phi.aux + 1) - log(alpha.aux)
                  aux.1 = optim(c(log(rho.last), log(lambda.last)), 
                    observed.llike.wl.dist.Q1.0, method = "BFGS", 
                    theta = theta.last, z = z.new, t = t, delta = delta, 
                    x = x, ind = ind, dist = dist)
                  rho.new = exp(aux.1$par[1])
                  lambda.new = exp(aux.1$par[2])
                  theta.new = optim(theta.last, prof.WL, z = z.new, 
                    kappa = kappa.new, method = "Brent", lower = 1e-07, 
                    upper = 20)$par
                  ## ECME: CM-steps on the observed log-likelihood (scale of the
                  ## baseline hazard, then frailty parameter); monotone in the likelihood
                  .ecme.env(observed.llike.0.dist, c("rho.new", "lambda.new", "theta.new"), scale = "lambda.new",
                    frail = c("theta.new"), lower = c(0, 0, 1e-07), upper = c(Inf, Inf, 20),
                    env = environment(), post = NULL, t = t, delta = delta, 
                  ind = cluster, dist = dist)
                  dif = max(abs(c(rho.last, lambda.last, theta.last) - 
                    c(rho.new, lambda.new, theta.new)))
                  theta.last = theta.new
                  rho.last = rho.new
                  lambda.last = lambda.new
                  kappa.last = kappa.new
                  z.last = z.new
                  i = i + 1
                }
                aux.se = .hessian.sc(observed.llike.0.dist, x0 = c(rho.last, 
                  lambda.last, theta.last), t = t, delta = delta, 
                  ind = cluster, dist = dist)
                se = sqrt(diag(.solve.sc(aux.se)))
                llike.obs = -observed.llike.0.dist(c(rho.last, 
                  lambda.last, theta.last), t = t, delta = delta, 
                  ind = cluster, dist = dist)
                para = c(rho.new, lambda.new, theta.new)
                names(para) = names(se) = c("rho", "lambda", 
                  "theta")
            }
            if (ncol(x) > 0) {
                cox.aux = survreg(Surv(t, delta) ~ x, dist = "weibull")
                beta.last = -coef(cox.aux)[-1]/cox.aux$scale
                lambda.last = exp(-coef(cox.aux)[1]/cox.aux$scale)
                rho.last = 1/cox.aux$scale
                if (dist == "gompertz") { gs <- .gomp.start(t, delta, x, cluster); beta.last <- gs$beta; rho.last <- gs$rho; lambda.last <- gs$lambda }
                if (dist == "loglogistic") { gs <- .llog.start(t, delta, x, cluster); beta.last <- gs$beta; rho.last <- gs$rho; lambda.last <- gs$lambda }
                while (i <= max.iter & dif > prec) {
                  Lambda0.last = H.base(t, lambda.last, rho.last, 
                    dist)
                  phi.aux = 4/(theta.last * (theta.last + 4)) + 
                    r
                  alpha.aux = 2 * (theta.last + 2)/(theta.last * 
                    (theta.last + 4)) + fail.cluster(Lambda0.last * 
                    exp(x %*% beta.last), cluster)
                  z.new = phi.aux * (alpha.aux + phi.aux + 1)/(alpha.aux * 
                    (alpha.aux + phi.aux))
                  kappa.new = -alpha.aux/(phi.aux * (alpha.aux + 
                    phi.aux)) + digamma(phi.aux + 1) - log(alpha.aux)
                  aux.1 = optim(c(beta.last, log(rho.last), log(lambda.last)), 
                    observed.llike.wl.dist.Q1, method = "BFGS", 
                    theta = theta.last, z = z.new, t = t, delta = delta, 
                    x = x, ind = ind, dist = dist)
                  beta.new = aux.1$par[1:ncol(x)]
                  rho.new = exp(aux.1$par[ncol(x) + 1])
                  lambda.new = exp(aux.1$par[ncol(x) + 2])
                  theta.new = optim(theta.last, prof.WL, z = z.new, 
                    kappa = kappa.new, method = "Brent", lower = 1e-07, 
                    upper = 20)$par
                  ## ECME: CM-steps on the observed log-likelihood (scale of the
                  ## baseline hazard, then frailty parameter); monotone in the likelihood
                  .ecme.env(observed.llike.dist, c("beta.new", "rho.new", "lambda.new", "theta.new"), scale = "lambda.new",
                    frail = c("theta.new"), lower = c(-Inf, 0, 0, 1e-07), upper = c(Inf, Inf, Inf, 20),
                    env = environment(), post = NULL, t = t, 
                  x = x, delta = delta, ind = cluster, dist = dist)
                  dif = max(abs(c(beta.last, rho.last, lambda.last, 
                    theta.last) - c(beta.new, rho.new, lambda.new, 
                    theta.new)))
                  beta.last = beta.new
                  theta.last = theta.new
                  rho.last = rho.new
                  lambda.last = lambda.new
                  kappa.last = kappa.new
                  z.last = z.new
                  i = i + 1
                }
                aux.se = .hessian.sc(observed.llike.dist, x0 = c(beta.last, 
                  rho.last, lambda.last, theta.last), t = t, 
                  x = x, delta = delta, ind = cluster, dist = dist)
                se = sqrt(diag(.solve.sc(aux.se)))
                llike.obs = -observed.llike.dist(c(beta.last, 
                  rho.last, lambda.last, theta.last), t = t, 
                  x = x, delta = delta, ind = cluster, dist = dist)
                para = c(beta.last, rho.last, lambda.last, theta.last)
                names(para) = names(se) = c(colnames(x), "rho", 
                  "lambda", "theta")
            }
            object.out <- list(coefficients = para, se = se, 
                z = z.new)
            class(object.out) <- "extrafrail"
            object.out$t <- t
            object.out$delta <- delta
            object.out$id <- cluster
            object.out$x <- x
            object.out$dist <- dist
            object.out$dist.frail <- "WL"
            object.out$tau <- .safe.num(tau.WL(theta.last))
            object.out$logLik <- llike.obs
        }
        if (dist == "pe" | dist == "exponential") {
            dist.aux = "pe"
            if (dist == "exponential") {
                dist = "pe"
                part = 0
                dist.aux = "exponential"
            }
            observed.llike.0.dist <- function(eta, t, delta, 
                ind, dist, part = NULL) {
                lambda = eta[1:length(part)]
                theta = eta[length(part) + 1]
                Lambda0 = H.base(t, lambda = lambda, dist = dist, 
                  part = part)
                log.lambda0 = h.base(t, lambda = lambda, dist = dist, 
                  part = part)
                r = fail.cluster(delta, ind)
                a = theta * (theta + 4)/(2 * (theta + 2))
                b = 4/(theta * (theta + 4))
                a.i = 1/(fail.cluster(Lambda0, ind) + 1/a)
                b.i = r + b
                P1 = log(theta) - log(2) - (b + 1) * log(a) - 
                  lgamma(b) + lgamma(b.i) + b.i * log(a.i) + 
                  log1p(a.i * b.i)
                P2 = delta * log.lambda0
                -(sum(P1) + sum(P2))
            }
            observed.llike.dist <- function(eta, t, delta, x, 
                ind, dist, part = NULL) {
                beta = eta[1:ncol(x)]
                lambda = eta[ncol(x) + 1:length(part)]
                theta = eta[ncol(x) + length(part) + 1]
                Lambda0 = H.base(t, lambda = lambda, dist = dist, 
                  part = part)
                log.lambda0 = h.base(t, lambda = lambda, dist = dist, 
                  part = part)
                r = fail.cluster(delta, ind)
                a = theta * (theta + 4)/(2 * (theta + 2))
                b = 4/(theta * (theta + 4))
                a.i = 1/(fail.cluster(Lambda0 * exp(x %*% beta), 
                  ind) + 1/a)
                b.i = r + b
                P1 = log(theta) - log(2) - (b + 1) * log(a) - 
                  lgamma(b) + lgamma(b.i) + b.i * log(a.i) + 
                  log1p(a.i * b.i)
                P2 = delta * x %*% beta + delta * log.lambda0
                -(sum(P1) + sum(P2))
            }
            observed.llike.wl.dist.Q1.0 <- function(eta, theta, 
                z, t, delta, x, ind, dist, part = NULL) {
                lambda = exp(eta[1:length(part)])
                phi = (1 + sqrt(3 * theta + 1) - theta)/theta
                Lambda0 = H.base(t, lambda = lambda, dist = dist, 
                  part = part)
                log.lambda0 = h.base(t, lambda = lambda, dist = dist, 
                  part = part)
                P1 = delta * log.lambda0 - z[ind] * Lambda0
                -sum(P1)
            }
            observed.llike.wl.dist.Q1 <- function(eta, theta, 
                z, t, delta, x, ind, dist, part = NULL) {
                beta = eta[1:ncol(x)]
                lambda = exp(eta[ncol(x) + 1:length(part)])
                phi = (1 + sqrt(3 * theta + 1) - theta)/theta
                Lambda0 = H.base(t, lambda = lambda, dist = dist, 
                  part = part)
                log.lambda0 = h.base(t, lambda = lambda, dist = dist, 
                  part = part)
                P1 = delta * x %*% beta + delta * log.lambda0 - 
                  z[ind] * Lambda0 * exp(x %*% beta)
                -sum(P1)
            }
            m = length(t)
            theta.last = 0.5
            z.last = rep(1, m)
            kappa.last = rep(0, m)
            r = fail.cluster(delta, cluster)
            dif = 10
            i = 1
	    lambda.last = rep(1/mean(t[which(delta==1)]), 
                      length(part))
            if (ncol(x) == 0) {
                ## starting values: piecewise exponential fit without frailty
                lambda.last = .pe.start(t, delta, part, 0)
                while (i <= max.iter & dif > prec) {
                  Lambda0.last = H.base(t, lambda = lambda.last, 
                    dist = dist, part = part)
                  phi.aux = 4/(theta.last * (theta.last + 4)) + 
                    r
                  alpha.aux = 2 * (theta.last + 2)/(theta.last * 
                    (theta.last + 4)) + fail.cluster(Lambda0.last, 
                    cluster)
                  z.new = phi.aux * (alpha.aux + phi.aux + 1)/(alpha.aux * 
                    (alpha.aux + phi.aux))
                  kappa.new = -alpha.aux/(phi.aux * (alpha.aux + 
                    phi.aux)) + digamma(phi.aux + 1) - log(alpha.aux)
                  aux.1 = optim(log(lambda.last), observed.llike.wl.dist.Q1.0, 
                    method = "BFGS", theta = theta.last, z = z.new, 
                    t = t, delta = delta, x = x, ind = ind, dist = dist, 
                    part = part)
                  lambda.new = exp(aux.1$par[1:length(part)])
                  theta.new = optim(theta.last, prof.WL, z = z.new, 
                    kappa = kappa.new, method = "Brent", lower = 1e-07, 
                    upper = 20)$par
                  ## ECME: CM-steps on the observed log-likelihood (scale of the
                  ## baseline hazard, then frailty parameter); monotone in the likelihood
                  .ecme.env(observed.llike.0.dist, c("lambda.new", "theta.new"), scale = "lambda.new",
                    frail = c("theta.new"), lower = c(0, 1e-07), upper = c(Inf, 20),
                    env = environment(), post = NULL, t = t, delta = delta, ind = cluster, 
                  dist = dist, part = part)
                  dif = max(abs(c(lambda.last, theta.last) - 
                    c(lambda.new, theta.new)))
                  theta.last = theta.new
                  lambda.last = lambda.new
                  kappa.last = kappa.new
                  z.last = z.new
                  i = i + 1
                }
                aux.se = .hessian.sc(observed.llike.0.dist, x0 = c(lambda.last, 
                  theta.last), t = t, delta = delta, ind = cluster, 
                  dist = dist, part = part)
                se = sqrt(diag(.solve.sc(aux.se)))
                llike.obs = -observed.llike.0.dist(c(lambda.last, 
                  theta.last), t = t, delta = delta, ind = cluster, 
                  dist = dist, part = part)
                para = c(lambda.new, theta.new)
                names(para) = names(se) = c(paste("lambda", 1:length(part), 
                  sep = ""), "theta")
                if (dist.aux == "exponential") 
                  names(para) = names(se) = c("lambda", "theta")
            }
            if (ncol(x) > 0) {
                cox.aux = survreg(Surv(t, delta) ~ x, dist = "weibull")
                beta.last = -coef(cox.aux)[-1]/cox.aux$scale
                lambda.last = rep(exp(-coef(cox.aux)[1]/cox.aux$scale), 
                  length(part))
                ## starting values: piecewise exponential fit without frailty
                lambda.last = .pe.start(t, delta, part, c(x %*% beta.last))
                while (i <= max.iter & dif > prec) {
                  Lambda0.last = H.base(t, lambda = lambda.last, 
                    dist = dist, part = part)
                  phi.aux = 4/(theta.last * (theta.last + 4)) + 
                    r
                  alpha.aux = 2 * (theta.last + 2)/(theta.last * 
                    (theta.last + 4)) + fail.cluster(Lambda0.last * 
                    exp(x %*% beta.last), cluster)
                  z.new = phi.aux * (alpha.aux + phi.aux + 1)/(alpha.aux * 
                    (alpha.aux + phi.aux))
                  kappa.new = -alpha.aux/(phi.aux * (alpha.aux + 
                    phi.aux)) + digamma(phi.aux + 1) - log(alpha.aux)
                  aux.1 = optim(c(beta.last, log(lambda.last)), 
                    observed.llike.wl.dist.Q1, method = "BFGS", 
                    theta = theta.last, z = z.new, t = t, delta = delta, 
                    x = x, ind = ind, dist = dist, part = part)
                  beta.new = aux.1$par[1:ncol(x)]
                  lambda.new = exp(aux.1$par[ncol(x) + 1:length(part)])
                  theta.new = optim(theta.last, prof.WL, z = z.new, 
                    kappa = kappa.new, method = "Brent", lower = 1e-07, 
                    upper = 20)$par
                  ## ECME: CM-steps on the observed log-likelihood (scale of the
                  ## baseline hazard, then frailty parameter); monotone in the likelihood
                  .ecme.env(observed.llike.dist, c("beta.new", "lambda.new", "theta.new"), scale = "lambda.new",
                    frail = c("theta.new"), lower = c(-Inf, 0, 1e-07), upper = c(Inf, Inf, 20),
                    env = environment(), post = NULL, t = t, x = x, delta = delta, 
                  ind = cluster, dist = dist, part = part)
                  dif = max(abs(c(beta.last, lambda.last, theta.last) - 
                    c(beta.new, lambda.new, theta.new)))
                  beta.last = beta.new
                  theta.last = theta.new
                  lambda.last = lambda.new
                  kappa.last = kappa.new
                  z.last = z.new
                  i = i + 1
                }
                aux.se = .hessian.sc(observed.llike.dist, x0 = c(beta.last, 
                  lambda.last, theta.last), t = t, x = x, delta = delta, 
                  ind = cluster, dist = dist, part = part)
                se = sqrt(diag(.solve.sc(aux.se)))
                llike.obs = -observed.llike.dist(c(beta.last, 
                  lambda.last, theta.last), t = t, x = x, delta = delta, 
                  ind = cluster, dist = dist, part = part)
                para = c(beta.last, lambda.last, theta.last)
                names(para) = names(se) = c(colnames(x), paste("lambda", 
                  1:length(part), sep = ""), "theta")
                if (dist.aux == "exponential") 
                  names(para) = names(se) = c(colnames(x), "lambda", 
                    "theta")
            }
            object.out <- list(coefficients = para, se = se, 
                z = z.new)
            class(object.out) <- "extrafrail"
            object.out$t <- t
            object.out$delta <- delta
            object.out$id <- cluster
            object.out$x <- x
            object.out$dist <- dist.aux
            object.out$dist.frail <- "WL"
            object.out$tau <- .safe.num(tau.WL(theta.last))
            object.out$logLik <- llike.obs
            if (dist.aux == "pe") 
                object.out$part <- part
        }
        ## Nonparametric baseline. Lambda0 is estimated by the Breslow estimator
        ## (jumps at the observed failure times) with the log of the current
        ## frailty predictions as offset (M1-step via coxph). The reported
        ## log-likelihood is the profile (NPMLE) log-likelihood
        ## l(beta, theta) = sum_i log[(-1)^r_i L^(r_i)(s_i)] + sum delta*x'beta
        ##                 + sum_k d_k log(dLambda0(t_k)),
        ## obtained by replacing Lambda0 by its Breslow estimate. It can be used
        ## to compare frailty distributions fitted with the same nonparametric
        ## baseline (AIC), but it is not comparable with the log-likelihood of
        ## models with a parametric baseline. Standard errors are obtained from
        ## the Hessian of the profile log-likelihood (see .np.profile.hess). For
        ## H0: theta = 0 (boundary of the parameter space) the LRT statistic has
        ## asymptotic null distribution 0.5*chi2(0) + 0.5*chi2(1). The algorithm is
        ## an ECME: after the coxph step, the scale of the Breslow estimator and
        ## the frailty parameter(s) are updated by maximizing this profile
        ## log-likelihood (see .ecme.np.env).
        if (dist == "np") {
            observed.llike.0 <- function(eta, t, delta, ind, 
                cox.aux, pc = FALSE) {
                theta = eta
                Lambda0 = cumhazard.basal(t, cox.aux)
                r = fail.cluster(delta, ind)
                a = theta * (theta + 4)/(2 * (theta + 2))
                b = 4/(theta * (theta + 4))
                a.i = 1/(fail.cluster(Lambda0, ind) + 1/a)
                b.i = r + b
                P1 = log(theta) - log(2) - (b + 1) * log(a) - 
                  lgamma(b) + lgamma(b.i) + b.i * log(a.i) + 
                  log1p(a.i * b.i)
                if (pc) return(P1)
                -sum(P1)
            }
            observed.llike <- function(eta, t, delta, x, ind, 
                cox.aux, pc = FALSE) {
                theta = eta[length(eta)]
                beta = eta[-length(eta)]
                Lambda0 = cumhazard.basal(t, cox.aux)
                r = fail.cluster(delta, ind)
                a = theta * (theta + 4)/(2 * (theta + 2))
                b = 4/(theta * (theta + 4))
                a.i = 1/(fail.cluster(Lambda0 * exp(x %*% beta), 
                  ind) + 1/a)
                b.i = r + b
                P1 = log(theta) - log(2) - (b + 1) * log(a) - 
                  lgamma(b) + lgamma(b.i) + b.i * log(a.i) + 
                  log1p(a.i * b.i)
                P2 = delta * x %*% beta
                if (pc) return(P1)
                -(sum(P1) + sum(P2))
            }
            cumhazard.basal <- function(t, coxph.object) .breslow(t, 
                delta, coxph.object$lp.full)
            m = length(t)
            theta.last = 0.5
            z.last = rep(1, m)
            kappa.last = rep(0, m)
            r = fail.cluster(delta, cluster)
            dif = 10
            i = 1
            if (ncol(x) == 0) {
                while (i <= max.iter & dif > prec) {
                  cox.aux = coxph(Surv(t, delta) ~ offset(log(z.last[cluster])))
                  cox.aux$lp.full = log(z.last[cluster])
                  ## ECME: CM-steps on the observed (profile) log-likelihood: scale of
                  ## the Breslow estimator, then frailty parameter(s)
                  .ecme.np.env(observed.llike.0, beta = FALSE, frail = c("theta.last"),
                    lower = c(1e-07), upper = c(20), env = environment(),
                    post = NULL, t = t, delta = delta, ind = cluster)
                  Lambda0.new = cumhazard.basal(t, cox.aux)
                  phi.aux = 4/(theta.last * (theta.last + 4)) + 
                    r
                  alpha.aux = 2 * (theta.last + 2)/(theta.last * 
                    (theta.last + 4)) + fail.cluster(Lambda0.new, 
                    cluster)
                  z.new = phi.aux * (alpha.aux + phi.aux + 1)/(alpha.aux * 
                    (alpha.aux + phi.aux))
                  kappa.new = -alpha.aux/(phi.aux * (alpha.aux + 
                    phi.aux)) + digamma(phi.aux + 1) - log(alpha.aux)
                  theta.new = optim(theta.last, prof.WL, z = z.new, 
                    kappa = kappa.new, method = "Brent", lower = 1e-07, 
                    upper = 20)$par
                  ## the frailty parameter(s) of this iteration are the ECME ones
                  theta.new = theta.last
                  dif = max(abs(theta.last - theta.new))
                  dif = max(dif, .ecme.dif)
                  theta.last = theta.new
                  kappa.last = kappa.new
                  z.last = z.new
                  i = i + 1
                }
                aux.se = .np.profile.hess(observed.llike.0, x0 = c(theta.last), nb = 0, env = environment(), 
                  t = t, delta = delta, ind = cluster)
                llike.obs = -observed.llike.0(c(theta.last), 
                  t = t, delta = delta, ind = cluster, cox.aux = cox.aux) + 
                  .breslow.jump.ll(t, delta, cox.aux$lp.full)
                se = sqrt(diag(.solve.sc(aux.se)))
                para = c(theta.new)
                names(para) = names(se) = c("theta")
            }
            if (ncol(x) > 0) {
                cox.aux = coxph(Surv(t, delta) ~ x)
                beta.last = coef(cox.aux)
                while (i <= max.iter & dif > prec) {
                  cox.aux = coxph(Surv(t, delta) ~ x + offset(log(z.last[cluster])))
                  cox.aux$lp.full = c(x %*% coef(cox.aux)) + log(z.last[cluster])
                  beta.new = coef(cox.aux)
                  ## ECME: CM-steps on the observed (profile) log-likelihood: scale of
                  ## the Breslow estimator, then frailty parameter(s)
                  .ecme.np.env(observed.llike, beta = TRUE, frail = c("theta.last"),
                    lower = c(1e-07), upper = c(20), env = environment(),
                    post = NULL, t = t, delta = delta, x = x, ind = cluster)
                  Lambda0.new = cumhazard.basal(t, cox.aux)
                  phi.aux = 4/(theta.last * (theta.last + 4)) + 
                    r
                  alpha.aux = 2 * (theta.last + 2)/(theta.last * 
                    (theta.last + 4)) + fail.cluster(Lambda0.new * 
                    exp(x %*% beta.new), cluster)
                  z.new = phi.aux * (alpha.aux + phi.aux + 1)/(alpha.aux * 
                    (alpha.aux + phi.aux))
                  kappa.new = -alpha.aux/(phi.aux * (alpha.aux + 
                    phi.aux)) + digamma(phi.aux + 1) - log(alpha.aux)
                  theta.new = optim(theta.last, prof.WL, z = z.new, 
                    kappa = kappa.new, method = "Brent", lower = 1e-07, 
                    upper = 20)$par
                  ## the frailty parameter(s) of this iteration are the ECME ones
                  theta.new = theta.last
                  dif = max(abs(c(beta.last, theta.last) - c(beta.new, 
                    theta.new)))
                  dif = max(dif, .ecme.dif)
                  beta.last = beta.new
                  theta.last = theta.new
                  kappa.last = kappa.new
                  z.last = z.new
                  i = i + 1
                }
                aux.se = .np.profile.hess(observed.llike, x0 = c(beta.last, 
                  theta.last), nb = ncol(x), env = environment(), t = t, delta = delta, x = x, ind = cluster)
                llike.obs = -observed.llike(c(beta.last, 
                  theta.last), t = t, delta = delta, x = x, ind = cluster, 
                  cox.aux = cox.aux) + 
                  .breslow.jump.ll(t, delta, cox.aux$lp.full)
                se = sqrt(diag(.solve.sc(aux.se)))
                para = c(beta.new, theta.new)
                names(para) = names(se) = c(colnames(x), "theta")
            }
            bb = list(time = sort(unique(t)))
            bb$hazard = .breslow(t, delta, cox.aux$lp.full, at = bb$time)
            Lambda0 = cbind(bb$time, bb$hazard)
            colnames(Lambda0) = c("time", "hazard")
            object.out <- list(coefficients = para, se = se, 
                z = z.new)
            class(object.out) <- "extrafrail"
            object.out$t <- t
            object.out$delta <- delta
            object.out$id <- cluster
            object.out$Lambda0 <- Lambda0
            object.out$logLik <- llike.obs
            object.out$x <- x
            object.out$dist <- dist
            object.out$dist.frail <- "WL"
            object.out$tau <- .safe.num(tau.WL(theta.last))
        }
        object.out$vcov <- .vcov.ef(aux.se, function(q) q, 1, names(object.out$coefficients), object.out$se)
        object.out$iter <- i - 1
        object.out$converged <- (dif <= prec)
        object.out
    }
    frailtyIG <- function(formula, data, dist = "np", prec = 1e-04, 
        max.iter = 1000, part = NULL) {
        prof.IG <- function(theta, z, z1) {
            ll = -(1/2) * log(theta) + 1/theta - (1/2) * (z/theta + 
                z1/theta)
            -sum(ll)
        }
        fail.cluster <- function(delta, indice) as.vector(rowsum(as.vector(delta), 
            indice, reorder = TRUE))
        tau.IG <- function(theta) {
            0.5 - 1/theta + (2/theta^2) * exp(2/theta) * expint_E1(2/theta)
        }
        if (dist == "weibull" || dist == "gompertz" || dist == "loglogistic") {
            observed.llike.0.ig.dist <- function(eta, t, delta, 
                ind, dist, part = NULL) {
                rho = eta[1]
                lambda = eta[2]
                theta = eta[3]
                Lambda0 = H.base(t, lambda, rho, dist)
                log.lambda0 = h.base(t, lambda, rho, dist)
                r = fail.cluster(delta, ind)
                p = r - 1/2
                a = 2 * fail.cluster(Lambda0, ind) + 1/theta
                b = 1/theta
                P1 = 0.5 * log(2) + 1/theta - 0.5 * log(pi * 
                  theta) + .lbK(sqrt(a * b), p) - 
                  (p/2) * (log(a) - log(b))
                P2 = delta * log.lambda0
                -(sum(P1) + sum(P2))
            }
            observed.llike.ig.dist <- function(eta, t, delta, 
                x, ind, dist, part = NULL) {
                beta = eta[1:ncol(x)]
                rho = eta[ncol(x) + 1]
                lambda = eta[ncol(x) + 2]
                theta = eta[ncol(x) + 3]
                phi = (1 + sqrt(3 * theta + 1) - theta)/theta
                Lambda0 = H.base(t, lambda, rho, dist)
                log.lambda0 = h.base(t, lambda, rho, dist)
                r = fail.cluster(delta, ind)
                p = r - 1/2
                a = 2 * fail.cluster(Lambda0 * exp(x %*% beta), 
                  ind) + 1/theta
                b = 1/theta
                P1 = 0.5 * log(2) + 1/theta - 0.5 * log(pi * 
                  theta) + .lbK(sqrt(a * b), p) - 
                  (p/2) * (log(a) - log(b))
                P2 = delta * x %*% beta + delta * log.lambda0
                -(sum(P1) + sum(P2))
            }
            observed.llike.ig.dist.Q1.0 <- function(eta, theta, 
                z, t, delta, x, ind, dist, part = NULL) {
                rho = exp(eta[1])
                lambda = exp(eta[2])
                Lambda0 = H.base(t, lambda, rho, dist)
                log.lambda0 = h.base(t, lambda, rho, dist)
                P1 = delta * log.lambda0 - z[ind] * Lambda0
                -sum(P1)
            }
            observed.llike.ig.dist.Q1 <- function(eta, theta, 
                z, t, delta, x, ind, dist, part = NULL) {
                beta = eta[1:ncol(x)]
                rho = exp(eta[ncol(x) + 1])
                lambda = exp(eta[ncol(x) + 2])
                Lambda0 = H.base(t, lambda, rho, dist)
                log.lambda0 = h.base(t, lambda, rho, dist)
                P1 = delta * x %*% beta + delta * log.lambda0 - 
                  z[ind] * Lambda0 * exp(x %*% beta)
                -sum(P1)
            }
            m = length(t)
            theta.last = 0.5
            z.last = rep(1, m)
            z1.last = rep(1, m)
            r = fail.cluster(delta, cluster)
            dif = 10
            i = 1
            rho.last = 1
            lambda.last = 1
            if (ncol(x) == 0) {
                ## starting values: Weibull fit without frailty
                sr.aux = survreg(Surv(t, delta) ~ 1, dist = "weibull")
                rho.last = unname(1/sr.aux$scale)
                lambda.last = unname(exp(-coef(sr.aux)[1]/sr.aux$scale))
                if (dist == "gompertz") { gs <- .gomp.start(t, delta, NULL, cluster); rho.last <- gs$rho; lambda.last <- gs$lambda }
                if (dist == "loglogistic") { gs <- .llog.start(t, delta, NULL, cluster); rho.last <- gs$rho; lambda.last <- gs$lambda }
                while (i <= max.iter & dif > prec) {
                  Lambda0.last = H.base(t, lambda.last, rho.last, 
                    dist)
                  p.aux = r - 1/2
                  a.aux = 2 * fail.cluster(Lambda0.last, ind) + 
                    1/theta.last
                  b.aux = 1/theta.last
                  z.new = sqrt(b.aux/a.aux) * besselK(sqrt(a.aux * 
                    b.aux), nu = p.aux + 1, expon.scaled = TRUE)/besselK(sqrt(a.aux * 
                    b.aux), nu = p.aux, expon.scaled = TRUE)
                  z1.new = sqrt(a.aux/b.aux) * besselK(sqrt(a.aux * 
                    b.aux), nu = p.aux + 1, expon.scaled = TRUE)/besselK(sqrt(a.aux * 
                    b.aux), nu = p.aux, expon.scaled = TRUE) - 2 * p.aux/b.aux
                  aux.1 = optim(c(log(rho.last), log(lambda.last)), 
                    observed.llike.ig.dist.Q1.0, method = "BFGS", 
                    theta = theta.last, z = z.new, t = t, delta = delta, 
                    x = x, ind = ind, dist = dist)
                  rho.new = exp(aux.1$par[1])
                  lambda.new = exp(aux.1$par[2])
                  theta.new = optim(theta.last, prof.IG, z = z.new, 
                    z1 = z1.new, method = "Brent", lower = 1e-04, 
                    upper = 20)$par
                  ## ECME: CM-steps on the observed log-likelihood (scale of the
                  ## baseline hazard, then frailty parameter); monotone in the likelihood
                  .ecme.env(observed.llike.0.ig.dist, c("rho.new", "lambda.new", "theta.new"), scale = "lambda.new",
                    frail = c("theta.new"), lower = c(0, 0, 1e-04), upper = c(Inf, Inf, 20),
                    env = environment(), post = NULL, t = t, delta = delta, 
                  ind = cluster, dist = dist)
                  dif = max(abs(c(rho.last, lambda.last, theta.last) - 
                    c(rho.new, lambda.new, theta.new)))
                  theta.last = theta.new
                  rho.last = rho.new
                  lambda.last = lambda.new
                  z.last = z.new
                  i = i + 1
                }
                aux.se = .hessian.sc(observed.llike.0.ig.dist, x0 = c(rho.last, 
                  lambda.last, theta.last), t = t, delta = delta, 
                  ind = cluster, dist = dist)
                se = sqrt(diag(.solve.sc(aux.se)))
                llike.obs = -observed.llike.0.ig.dist(c(rho.last, 
                  lambda.last, theta.last), t = t, delta = delta, 
                  ind = cluster, dist = dist)
                para = c(rho.new, lambda.new, theta.new)
                names(para) = names(se) = c("rho", "lambda", 
                  "theta")
            }
            if (ncol(x) > 0) {
                cox.aux = survreg(Surv(t, delta) ~ x, dist = "weibull")
                beta.last = -coef(cox.aux)[-1]/cox.aux$scale
                lambda.last = exp(-coef(cox.aux)[1]/cox.aux$scale)
                rho.last = 1/cox.aux$scale
                if (dist == "gompertz") { gs <- .gomp.start(t, delta, x, cluster); beta.last <- gs$beta; rho.last <- gs$rho; lambda.last <- gs$lambda }
                if (dist == "loglogistic") { gs <- .llog.start(t, delta, x, cluster); beta.last <- gs$beta; rho.last <- gs$rho; lambda.last <- gs$lambda }
                while (i <= max.iter & dif > prec) {
                  Lambda0.last = H.base(t, lambda.last, rho.last, 
                    dist)
                  p.aux = r - 1/2
                  a.aux = 2 * fail.cluster(Lambda0.last * exp(x %*% 
                    beta.last), ind) + 1/theta.last
                  b.aux = 1/theta.last
                  z.new = sqrt(b.aux/a.aux) * besselK(sqrt(a.aux * 
                    b.aux), nu = p.aux + 1, expon.scaled = TRUE)/besselK(sqrt(a.aux * 
                    b.aux), nu = p.aux, expon.scaled = TRUE)
                  z1.new = sqrt(a.aux/b.aux) * besselK(sqrt(a.aux * 
                    b.aux), nu = p.aux + 1, expon.scaled = TRUE)/besselK(sqrt(a.aux * 
                    b.aux), nu = p.aux, expon.scaled = TRUE) - 2 * p.aux/b.aux
                  aux.1 = optim(c(beta.last, log(rho.last), log(lambda.last)), 
                    observed.llike.ig.dist.Q1, method = "BFGS", 
                    theta = theta.last, z = z.new, t = t, delta = delta, 
                    x = x, ind = ind, dist = dist)
                  beta.new = aux.1$par[1:ncol(x)]
                  rho.new = exp(aux.1$par[ncol(x) + 1])
                  lambda.new = exp(aux.1$par[ncol(x) + 2])
                  theta.new = optim(theta.last, prof.IG, z = z.new, 
                    z1 = z1.new, method = "Brent", lower = 1e-04, 
                    upper = 20)$par
                  ## ECME: CM-steps on the observed log-likelihood (scale of the
                  ## baseline hazard, then frailty parameter); monotone in the likelihood
                  .ecme.env(observed.llike.ig.dist, c("beta.new", "rho.new", "lambda.new", "theta.new"), scale = "lambda.new",
                    frail = c("theta.new"), lower = c(-Inf, 0, 0, 1e-04), upper = c(Inf, Inf, Inf, 20),
                    env = environment(), post = NULL, t = t, 
                  x = x, delta = delta, ind = cluster, dist = dist)
                  dif = max(abs(c(beta.last, rho.last, lambda.last, 
                    theta.last) - c(beta.new, rho.new, lambda.new, 
                    theta.new)))
                  beta.last = beta.new
                  theta.last = theta.new
                  rho.last = rho.new
                  lambda.last = lambda.new
                  z.last = z.new
                  i = i + 1
                }
                aux.se = .hessian.sc(observed.llike.ig.dist, x0 = c(beta.last, 
                  rho.last, lambda.last, theta.last), t = t, 
                  x = x, delta = delta, ind = cluster, dist = dist)
                se = sqrt(diag(.solve.sc(aux.se)))
                llike.obs = -observed.llike.ig.dist(c(beta.last, 
                  rho.last, lambda.last, theta.last), t = t, 
                  x = x, delta = delta, ind = cluster, dist = dist)
                para = c(beta.last, rho.last, lambda.last, theta.last)
                names(para) = names(se) = c(colnames(x), "rho", 
                  "lambda", "theta")
            }
            object.out <- list(coefficients = para, se = se, 
                z = z.new)
            class(object.out) <- "extrafrail"
            object.out$t <- t
            object.out$delta <- delta
            object.out$id <- cluster
            object.out$x <- x
            object.out$dist <- dist
            object.out$dist.frail <- "IG"
            object.out$tau <- .safe.num(tau.IG(theta.last))
            object.out$logLik <- llike.obs
        }
        if (dist == "pe" | dist == "exponential") {
            dist.aux = "pe"
            if (dist == "exponential") {
                dist = "pe"
                part = 0
                dist.aux = "exponential"
            }
            observed.llike.0.ig.dist <- function(eta, t, delta, 
                ind, dist, part = NULL) {
                lambda = eta[1:length(part)]
                theta = eta[length(part) + 1]
                Lambda0 = H.base(t, lambda = lambda, dist = dist, 
                  part = part)
                log.lambda0 = h.base(t, lambda = lambda, dist = dist, 
                  part = part)
                r = fail.cluster(delta, ind)
                p = r - 1/2
                a = 2 * fail.cluster(Lambda0, ind) + 1/theta
                b = 1/theta
                P1 = 0.5 * log(2) + 1/theta - 0.5 * log(pi * 
                  theta) + .lbK(sqrt(a * b), p) - 
                  (p/2) * (log(a) - log(b))
                P2 = delta * log.lambda0
                -(sum(P1) + sum(P2))
            }
            observed.llike.ig.dist <- function(eta, t, delta, 
                x, ind, dist, part = NULL) {
                beta = eta[1:ncol(x)]
                lambda = eta[ncol(x) + 1:length(part)]
                theta = eta[ncol(x) + length(part) + 1]
                Lambda0 = H.base(t, lambda = lambda, dist = dist, 
                  part = part)
                log.lambda0 = h.base(t, lambda = lambda, dist = dist, 
                  part = part)
                r = fail.cluster(delta, ind)
                p = r - 1/2
                a = 2 * fail.cluster(Lambda0 * exp(x %*% beta), 
                  ind) + 1/theta
                b = 1/theta
                P1 = 0.5 * log(2) + 1/theta - 0.5 * log(pi * 
                  theta) + .lbK(sqrt(a * b), p) - 
                  (p/2) * (log(a) - log(b))
                P2 = delta * x %*% beta + delta * log.lambda0
                -(sum(P1) + sum(P2))
            }
            observed.llike.ig.dist.Q1.0 <- function(eta, theta, 
                z, t, delta, x, ind, dist, part = NULL) {
                lambda = exp(eta[1:length(part)])
                Lambda0 = H.base(t, lambda = lambda, dist = dist, 
                  part = part)
                log.lambda0 = h.base(t, lambda = lambda, dist = dist, 
                  part = part)
                P1 = delta * log.lambda0 - z[ind] * Lambda0
                -sum(P1)
            }
            observed.llike.ig.dist.Q1 <- function(eta, theta, 
                z, t, delta, x, ind, dist, part = NULL) {
                beta = eta[1:ncol(x)]
                lambda = exp(eta[ncol(x) + 1:length(part)])
                Lambda0 = H.base(t, lambda = lambda, dist = dist, 
                  part = part)
                log.lambda0 = h.base(t, lambda = lambda, dist = dist, 
                  part = part)
                P1 = delta * x %*% beta + delta * log.lambda0 - 
                  z[ind] * Lambda0 * exp(x %*% beta)
                -sum(P1)
            }
            m = length(t)
            theta.last = 0.5
            z.last = rep(1, m)
            z1.last = rep(1, m)
            r = fail.cluster(delta, cluster)
            dif = 10
            i = 1
	    lambda.last = rep(1/mean(t[which(delta==1)]), 
                      length(part))
            if (ncol(x) == 0) {
                ## starting values: piecewise exponential fit without frailty
                lambda.last = .pe.start(t, delta, part, 0)
                while (i <= max.iter & dif > prec) {
                  Lambda0.last = H.base(t, lambda = lambda.last, 
                    dist = dist, part = part)
                  p.aux = r - 1/2
                  a.aux = 2 * fail.cluster(Lambda0.last, ind) + 
                    1/theta.last
                  b.aux = 1/theta.last
                  z.new = sqrt(b.aux/a.aux) * besselK(sqrt(a.aux * 
                    b.aux), nu = p.aux + 1, expon.scaled = TRUE)/besselK(sqrt(a.aux * 
                    b.aux), nu = p.aux, expon.scaled = TRUE)
                  z1.new = sqrt(a.aux/b.aux) * besselK(sqrt(a.aux * 
                    b.aux), nu = p.aux + 1, expon.scaled = TRUE)/besselK(sqrt(a.aux * 
                    b.aux), nu = p.aux, expon.scaled = TRUE) - 2 * p.aux/b.aux
                  aux.1 = optim(log(lambda.last), observed.llike.ig.dist.Q1.0, 
                    method = "BFGS", theta = theta.last, z = z.new, 
                    t = t, delta = delta, x = x, ind = ind, dist = dist, 
                    part = part)
                  lambda.new = exp(aux.1$par[1:length(part)])
                  theta.new = optim(theta.last, prof.IG, z = z.new, 
                    z1 = z1.new, method = "Brent", lower = 1e-04, 
                    upper = 20)$par
                  ## ECME: CM-steps on the observed log-likelihood (scale of the
                  ## baseline hazard, then frailty parameter); monotone in the likelihood
                  .ecme.env(observed.llike.0.ig.dist, c("lambda.new", "theta.new"), scale = "lambda.new",
                    frail = c("theta.new"), lower = c(0, 1e-04), upper = c(Inf, 20),
                    env = environment(), post = NULL, t = t, delta = delta, ind = cluster, 
                  dist = dist, part = part)
                  dif = max(abs(c(lambda.last, theta.last) - 
                    c(lambda.new, theta.new)))
                  theta.last = theta.new
                  lambda.last = lambda.new
                  z.last = z.new
                  i = i + 1
                }
                aux.se = .hessian.sc(observed.llike.0.ig.dist, x0 = c(lambda.last, 
                  theta.last), t = t, delta = delta, ind = cluster, 
                  dist = dist, part = part)
                se = sqrt(diag(.solve.sc(aux.se)))
                llike.obs = -observed.llike.0.ig.dist(c(lambda.last, 
                  theta.last), t = t, delta = delta, ind = cluster, 
                  dist = dist, part = part)
                para = c(lambda.new, theta.new)
                names(para) = names(se) = c(paste("lambda", 1:length(part), 
                  sep = ""), "theta")
                if (dist.aux == "exponential") 
                  names(para) = names(se) = c("lambda", "theta")
            }
            if (ncol(x) > 0) {
                cox.aux = survreg(Surv(t, delta) ~ x, dist = "weibull")
                beta.last = -coef(cox.aux)[-1]/cox.aux$scale
                lambda.last = rep(1/mean(t[which(delta==1)]), 
                  length(part))
                ## starting values: piecewise exponential fit without frailty
                lambda.last = .pe.start(t, delta, part, c(x %*% beta.last))
                while (i <= max.iter & dif > prec) {
                  Lambda0.last = H.base(t, lambda = lambda.last, 
                    dist = dist, part = part)
                  p.aux = r - 1/2
                  a.aux = 2 * fail.cluster(Lambda0.last * exp(x %*% 
                    beta.last), ind) + 1/theta.last
                  b.aux = 1/theta.last
                  z.new = sqrt(b.aux/a.aux) * besselK(sqrt(a.aux * 
                    b.aux), nu = p.aux + 1, expon.scaled = TRUE)/besselK(sqrt(a.aux * 
                    b.aux), nu = p.aux, expon.scaled = TRUE)
                  z1.new = sqrt(a.aux/b.aux) * besselK(sqrt(a.aux * 
                    b.aux), nu = p.aux + 1, expon.scaled = TRUE)/besselK(sqrt(a.aux * 
                    b.aux), nu = p.aux, expon.scaled = TRUE) - 2 * p.aux/b.aux
                  aux.1 = optim(c(beta.last, log(lambda.last)), 
                    observed.llike.ig.dist.Q1, method = "BFGS", 
                    theta = theta.last, z = z.new, t = t, delta = delta, 
                    x = x, ind = ind, dist = dist, part = part)
                  beta.new = aux.1$par[1:ncol(x)]
                  lambda.new = exp(aux.1$par[ncol(x) + 1:length(part)])
                  theta.new = optim(theta.last, prof.IG, z = z.new, 
                    z1 = z1.new, method = "Brent", lower = 1e-04, 
                    upper = 20)$par
                  ## ECME: CM-steps on the observed log-likelihood (scale of the
                  ## baseline hazard, then frailty parameter); monotone in the likelihood
                  .ecme.env(observed.llike.ig.dist, c("beta.new", "lambda.new", "theta.new"), scale = "lambda.new",
                    frail = c("theta.new"), lower = c(-Inf, 0, 1e-04), upper = c(Inf, Inf, 20),
                    env = environment(), post = NULL, t = t, x = x, delta = delta, 
                  ind = cluster, dist = dist, part = part)
                  dif = max(abs(c(beta.last, lambda.last, theta.last) - 
                    c(beta.new, lambda.new, theta.new)))
                  beta.last = beta.new
                  theta.last = theta.new
                  lambda.last = lambda.new
                  z.last = z.new
                  i = i + 1
                }
                aux.se = .hessian.sc(observed.llike.ig.dist, x0 = c(beta.last, 
                  lambda.last, theta.last), t = t, x = x, delta = delta, 
                  ind = cluster, dist = dist, part = part)
                se = sqrt(diag(.solve.sc(aux.se)))
                llike.obs = -observed.llike.ig.dist(c(beta.last, 
                  lambda.last, theta.last), t = t, x = x, delta = delta, 
                  ind = cluster, dist = dist, part = part)
                para = c(beta.last, lambda.last, theta.last)
                names(para) = names(se) = c(colnames(x), paste("lambda", 
                  1:length(part), sep = ""), "theta")
                if (dist.aux == "exponential") 
                  names(para) = names(se) = c(colnames(x), "lambda", 
                    "theta")
            }
            object.out <- list(coefficients = para, se = se, 
                z = z.new)
            class(object.out) <- "extrafrail"
            object.out$t <- t
            object.out$delta <- delta
            object.out$id <- cluster
            object.out$x <- x
            object.out$dist <- dist.aux
            object.out$dist.frail <- "IG"
            object.out$tau <- .safe.num(tau.IG(theta.last))
            object.out$logLik <- llike.obs
            if (dist.aux == "pe") 
                object.out$part <- part
        }
        ## Nonparametric baseline. Lambda0 is estimated by the Breslow estimator
        ## (jumps at the observed failure times) with the log of the current
        ## frailty predictions as offset (M1-step via coxph). The reported
        ## log-likelihood is the profile (NPMLE) log-likelihood
        ## l(beta, theta) = sum_i log[(-1)^r_i L^(r_i)(s_i)] + sum delta*x'beta
        ##                 + sum_k d_k log(dLambda0(t_k)),
        ## obtained by replacing Lambda0 by its Breslow estimate. It can be used
        ## to compare frailty distributions fitted with the same nonparametric
        ## baseline (AIC), but it is not comparable with the log-likelihood of
        ## models with a parametric baseline. Standard errors are obtained from
        ## the Hessian of the profile log-likelihood (see .np.profile.hess). For
        ## H0: theta = 0 (boundary of the parameter space) the LRT statistic has
        ## asymptotic null distribution 0.5*chi2(0) + 0.5*chi2(1). The algorithm is
        ## an ECME: after the coxph step, the scale of the Breslow estimator and
        ## the frailty parameter(s) are updated by maximizing this profile
        ## log-likelihood (see .ecme.np.env).
        if (dist == "np") {
            observed.llike.0.ig <- function(eta, t, delta, ind, 
                cox.aux, pc = FALSE) {
                theta = eta
                Lambda0 = cumhazard.basal(t, cox.aux)
                r = fail.cluster(delta, ind)
                p = r - 1/2
                a = 2 * fail.cluster(Lambda0, ind) + 1/theta
                b = 1/theta
                P1 = 0.5 * log(2) + 1/theta - 0.5 * log(pi * 
                  theta) + .lbK(sqrt(a * b), p) - 
                  (p/2) * (log(a) - log(b))
                if (pc) return(P1)
                -sum(P1)
            }
            observed.llike.ig <- function(eta, t, delta, x, ind, 
                cox.aux, pc = FALSE) {
                theta = eta[length(eta)]
                beta = eta[-length(eta)]
                Lambda0 = cumhazard.basal(t, cox.aux)
                r = fail.cluster(delta, ind)
                p = r - 1/2
                a = 2 * fail.cluster(Lambda0 * exp(x %*% beta), 
                  ind) + 1/theta
                b = 1/theta
                P1 = 0.5 * log(2) + 1/theta - 0.5 * log(pi * 
                  theta) + .lbK(sqrt(a * b), p) - 
                  (p/2) * (log(a) - log(b))
                P2 = delta * x %*% beta
                if (pc) return(P1)
                -(sum(P1) + sum(P2))
            }
            cumhazard.basal <- function(t, coxph.object) .breslow(t, 
                delta, coxph.object$lp.full)
            m = length(t)
            theta.last = 0.5
            z.last = rep(1, m)
            logz.last = rep(0, m)
            r = fail.cluster(delta, cluster)
            dif = 10
            i = 1
            if (ncol(x) == 0) {
                while (i <= max.iter & dif > prec) {
                  cox.aux = coxph(Surv(t, delta) ~ offset(log(z.last[cluster])))
                  cox.aux$lp.full = log(z.last[cluster])
                  ## ECME: CM-steps on the observed (profile) log-likelihood: scale of
                  ## the Breslow estimator, then frailty parameter(s)
                  .ecme.np.env(observed.llike.0.ig, beta = FALSE, frail = c("theta.last"),
                    lower = c(1e-04), upper = c(20), env = environment(),
                    post = NULL, t = t, delta = delta, ind = cluster)
                  Lambda0.new = cumhazard.basal(t, cox.aux)
                  p.aux = r - 1/2
                  a.aux = 2 * fail.cluster(Lambda0.new, ind) + 
                    1/theta.last
                  b.aux = 1/theta.last
                  z.new = sqrt(b.aux/a.aux) * besselK(sqrt(a.aux * 
                    b.aux), nu = p.aux + 1, expon.scaled = TRUE)/besselK(sqrt(a.aux * 
                    b.aux), nu = p.aux, expon.scaled = TRUE)
                  z1.new = sqrt(a.aux/b.aux) * besselK(sqrt(a.aux * 
                    b.aux), nu = p.aux + 1, expon.scaled = TRUE)/besselK(sqrt(a.aux * 
                    b.aux), nu = p.aux, expon.scaled = TRUE) - 2 * p.aux/b.aux
                  theta.new = optim(theta.last, prof.IG, z = z.new, 
                    z1 = z1.new, method = "Brent", lower = 1e-04, 
                    upper = 20)$par
                  ## the frailty parameter(s) of this iteration are the ECME ones
                  theta.new = theta.last
                  dif = max(abs(theta.last - theta.new))
                  dif = max(dif, .ecme.dif)
                  theta.last = theta.new
                  z.last = z.new
                  i = i + 1
                }
                aux.se = .np.profile.hess(observed.llike.0.ig, x0 = c(theta.last), nb = 0, env = environment(), 
                  t = t, delta = delta, ind = cluster)
                llike.obs = -observed.llike.0.ig(c(theta.last), 
                  t = t, delta = delta, ind = cluster, cox.aux = cox.aux) + 
                  .breslow.jump.ll(t, delta, cox.aux$lp.full)
                se = sqrt(diag(.solve.sc(aux.se)))
                para = c(theta.new)
                names(para) = names(se) = c("theta")
            }
            if (ncol(x) > 0) {
                cox.aux = coxph(Surv(t, delta) ~ x)
                beta.last = coef(cox.aux)
                while (i <= max.iter & dif > prec) {
                  cox.aux = coxph(Surv(t, delta) ~ x + offset(log(z.last[cluster])))
                  cox.aux$lp.full = c(x %*% coef(cox.aux)) + log(z.last[cluster])
                  beta.new = coef(cox.aux)
                  ## ECME: CM-steps on the observed (profile) log-likelihood: scale of
                  ## the Breslow estimator, then frailty parameter(s)
                  .ecme.np.env(observed.llike.ig, beta = TRUE, frail = c("theta.last"),
                    lower = c(1e-04), upper = c(20), env = environment(),
                    post = NULL, t = t, delta = delta, x = x, ind = cluster)
                  Lambda0.new = cumhazard.basal(t, cox.aux)
                  p.aux = r - 1/2
                  a.aux = 2 * fail.cluster(Lambda0.new * exp(x %*% 
                    beta.new), ind) + 1/theta.last
                  b.aux = 1/theta.last
                  z.new = sqrt(b.aux/a.aux) * besselK(sqrt(a.aux * 
                    b.aux), nu = p.aux + 1, expon.scaled = TRUE)/besselK(sqrt(a.aux * 
                    b.aux), nu = p.aux, expon.scaled = TRUE)
                  z1.new = sqrt(a.aux/b.aux) * besselK(sqrt(a.aux * 
                    b.aux), nu = p.aux + 1, expon.scaled = TRUE)/besselK(sqrt(a.aux * 
                    b.aux), nu = p.aux, expon.scaled = TRUE) - 2 * p.aux/b.aux
                  theta.new = optim(theta.last, prof.IG, z = z.new, 
                    z1 = z1.new, method = "Brent", lower = 1e-04, 
                    upper = 20)$par
                  ## the frailty parameter(s) of this iteration are the ECME ones
                  theta.new = theta.last
                  dif = max(abs(c(beta.last, theta.last) - c(beta.new, 
                    theta.new)))
                  dif = max(dif, .ecme.dif)
                  beta.last = beta.new
                  theta.last = theta.new
                  z.last = z.new
                  i = i + 1
                }
                aux.se = .np.profile.hess(observed.llike.ig, x0 = c(beta.last, 
                  theta.last), nb = ncol(x), env = environment(), t = t, delta = delta, x = x, ind = cluster)
                llike.obs = -observed.llike.ig(c(beta.last, 
                  theta.last), t = t, delta = delta, x = x, ind = cluster, 
                  cox.aux = cox.aux) + 
                  .breslow.jump.ll(t, delta, cox.aux$lp.full)
                se = sqrt(diag(.solve.sc(aux.se)))
                para = c(beta.new, theta.new)
                names(para) = names(se) = c(colnames(x), "theta")
            }
            bb = list(time = sort(unique(t)))
            bb$hazard = .breslow(t, delta, cox.aux$lp.full, at = bb$time)
            Lambda0 = cbind(bb$time, bb$hazard)
            colnames(Lambda0) = c("time", "hazard")
            object.out <- list(coefficients = para, se = se, 
                z = z.new)
            class(object.out) <- "extrafrail"
            object.out$t <- t
            object.out$delta <- delta
            object.out$id <- cluster
            object.out$Lambda0 <- Lambda0
            object.out$logLik <- llike.obs
            object.out$x <- x
            object.out$dist <- dist
            object.out$dist.frail <- "IG"
            object.out$tau <- .safe.num(tau.IG(theta.last))
        }
        object.out$vcov <- .vcov.ef(aux.se, function(q) q, 1, names(object.out$coefficients), object.out$se)
        object.out$iter <- i - 1
        object.out$converged <- (dif <= prec)
        object.out
    }
    frailtyBS <- function(formula, data, dist = "np", prec = 1e-04, 
        max.iter = 1000, part = NULL) {
        prof.BS <- function(theta, z, z1, y) {
            phi = (1 + sqrt(3 * theta + 1) - theta)/theta
            ll = (1/2) * (phi + log1p(phi)) + (1 - y) * (log(phi) - 
                log1p(phi)) - (1/4) * (z * (1 + phi) + z1 * phi^2/(1 + 
                phi))
            -sum(ll)
        }
        fail.cluster <- function(delta, indice) as.vector(rowsum(as.vector(delta), 
            indice, reorder = TRUE))
        tau.BS <- function(theta) {
            aux.int <- function(x, theta) {
                phi <- (1 + sqrt(3 * theta + 1) - theta)/theta
                ll <- -log(2) + log1p((1 + 4 * x/(phi + 1))^(-1/2)) + 
                  (phi/2) * (1 - (1 + 4 * x/(phi + 1))^(1/2))
                L.z <- exp(ll)
                p1 <- exp((phi/2) * (1 - (1 + 4 * x/(phi + 1))^(1/2)))
                p2 <- (phi * (phi^2 + phi * (4 * x + 3) + 2) * 
                  sqrt(1 + 4 * x/(phi + 1)) + phi^3 + phi^2 * 
                  (4 * x - 5) - 2 * phi * (12 * x + 5) - 4) * 
                  sqrt(1 + 4 * x/(phi + 1)) + 4 * (2 * (phi^2 + 
                  phi * (4 * x + 3) + 2) * sqrt(1 + 4 * x/(phi + 
                  1)) + phi * (phi + 4 * x + 1))
                L2.z <- p1 * p2/(2 * (phi + 4 * x + 1)^3)
                x * L.z * L2.z
            }
            4 * integrate(aux.int, lower = 0, upper = Inf, theta = theta)$value - 
                1
        }
        if (dist == "weibull" || dist == "gompertz" || dist == "loglogistic") {
            observed.llike.0.bs.dist <- function(eta, t, delta, 
                ind, part = NULL) {
                rho = eta[1]
                lambda = eta[2]
                theta = eta[3]
                phi = (1 + sqrt(3 * theta + 1) - theta)/theta
                Lambda0 = H.base(t, lambda, rho, dist)
                log.lambda0 = h.base(t, lambda, rho, dist)
                r = fail.cluster(delta, ind)
                p = r - 1/2
                a = 2 * fail.cluster(Lambda0, ind) + (phi + 1)/2
                b = phi^2/(2 * (phi + 1))
                P1 = phi/2 + (1/2) * log1p(phi) - log(2) - 0.5 * 
                  log(pi) - (p/2) * (log(a) - log(b)) + log(sqrt(b/a) * 
                  besselK(sqrt(a * b), nu = p + 1, expon.scaled = TRUE) + (phi/(1 + 
                  phi)) * besselK(sqrt(a * b), nu = p, expon.scaled = TRUE)) - 
                  sqrt(a * b)
                P2 = delta * log.lambda0
                -(sum(P1) + sum(P2))
            }
            observed.llike.bs.dist <- function(eta, t, delta, 
                x, ind, part = NULL) {
                beta = eta[1:ncol(x)]
                rho = eta[ncol(x) + 1]
                lambda = eta[ncol(x) + 2]
                theta = eta[ncol(x) + 3]
                phi = (1 + sqrt(3 * theta + 1) - theta)/theta
                Lambda0 = H.base(t, lambda, rho, dist)
                log.lambda0 = h.base(t, lambda, rho, dist)
                r = fail.cluster(delta, ind)
                p = r - 1/2
                a = 2 * fail.cluster(Lambda0 * exp(x %*% beta), 
                  ind) + (phi + 1)/2
                b = phi^2/(2 * (phi + 1))
                P1 = phi/2 + (1/2) * log1p(phi) - log(2) - 0.5 * 
                  log(pi) - (p/2) * (log(a) - log(b)) + log(sqrt(b/a) * 
                  besselK(sqrt(a * b), nu = p + 1, expon.scaled = TRUE) + (phi/(1 + 
                  phi)) * besselK(sqrt(a * b), nu = p, expon.scaled = TRUE)) - 
                  sqrt(a * b)
                P2 = delta * x %*% beta + delta * log.lambda0
                -(sum(P1) + sum(P2))
            }
            observed.llike.bs.dist.Q1.0 <- function(eta, theta, 
                z, t, delta, x, ind, dist, part = NULL) {
                rho = exp(eta[1])
                lambda = exp(eta[2])
                Lambda0 = H.base(t, lambda, rho, dist)
                log.lambda0 = h.base(t, lambda, rho, dist)
                P1 = delta * log.lambda0 - z[ind] * Lambda0
                -sum(P1)
            }
            observed.llike.bs.dist.Q1 <- function(eta, theta, 
                z, t, delta, x, ind, dist, part = NULL) {
                beta = eta[1:ncol(x)]
                rho = exp(eta[ncol(x) + 1])
                lambda = exp(eta[ncol(x) + 2])
                Lambda0 = H.base(t, lambda, rho, dist)
                log.lambda0 = h.base(t, lambda, rho, dist)
                P1 = delta * x %*% beta + delta * log.lambda0 - 
                  z[ind] * Lambda0 * exp(x %*% beta)
                -sum(P1)
            }
            m = length(t)
            theta.last = 0.5
            z.last = rep(1, m)
            z1.last = rep(1, m)
            y.last = rep(0.5, m)
            r = fail.cluster(delta, cluster)
            dif = 10
            i = 1
            rho.last = 1
            lambda.last = 1
            if (ncol(x) == 0) {
                ## starting values: Weibull fit without frailty
                sr.aux = survreg(Surv(t, delta) ~ 1, dist = "weibull")
                rho.last = unname(1/sr.aux$scale)
                lambda.last = unname(exp(-coef(sr.aux)[1]/sr.aux$scale))
                if (dist == "gompertz") { gs <- .gomp.start(t, delta, NULL, cluster); rho.last <- gs$rho; lambda.last <- gs$lambda }
                if (dist == "loglogistic") { gs <- .llog.start(t, delta, NULL, cluster); rho.last <- gs$rho; lambda.last <- gs$lambda }
                while (i <= max.iter & dif > prec) {
                  Lambda0.last = H.base(t, lambda.last, rho.last, 
                    dist)
                  phi.last = (1 + sqrt(3 * theta.last + 1) - 
                    theta.last)/theta.last
                  p0.aux = r - 1/2
                  p1.aux = r + 1 - 1/2
                  a.aux = 2 * fail.cluster(Lambda0.last, cluster) + 
                    (phi.last + 1)/2
                  b.aux = phi.last^2/(2 * (phi.last + 1))
                  xi0.aux = (phi.last/(1 + phi.last)) * besselK(sqrt(a.aux * 
                    b.aux), nu = p0.aux, expon.scaled = TRUE)/(a.aux/b.aux)^(p0.aux/2)
                  xi1.aux = besselK(sqrt(a.aux * b.aux), nu = p1.aux, expon.scaled = TRUE)/(a.aux/b.aux)^(p1.aux/2)
                  nu.aux = xi1.aux/(xi0.aux + xi1.aux)
                  y.new = nu.aux
                  z.new = sqrt(b.aux/a.aux) * ((1 - nu.aux) * 
                    besselK(sqrt(a.aux * b.aux), nu = p0.aux + 
                      1, expon.scaled = TRUE)/besselK(sqrt(a.aux * b.aux), nu = p0.aux, expon.scaled = TRUE) + 
                    nu.aux * besselK(sqrt(a.aux * b.aux), nu = p1.aux + 
                      1, expon.scaled = TRUE)/besselK(sqrt(a.aux * b.aux), nu = p1.aux, expon.scaled = TRUE))
                  z1.new = sqrt(a.aux/b.aux) * ((1 - nu.aux) * 
                    besselK(sqrt(a.aux * b.aux), nu = p0.aux + 
                      1, expon.scaled = TRUE)/besselK(sqrt(a.aux * b.aux), nu = p0.aux, expon.scaled = TRUE) + 
                    nu.aux * besselK(sqrt(a.aux * b.aux), nu = p1.aux + 
                      1, expon.scaled = TRUE)/besselK(sqrt(a.aux * b.aux), nu = p1.aux, expon.scaled = TRUE)) - 
                    (2/b.aux) * ((1 - nu.aux) * p0.aux + nu.aux * 
                      p1.aux)
                  aux.1 = optim(c(log(rho.last), log(lambda.last)), 
                    observed.llike.bs.dist.Q1.0, method = "BFGS", 
                    theta = theta.last, z = z.new, t = t, delta = delta, 
                    x = x, ind = ind, dist = dist)
                  rho.new = exp(aux.1$par[1])
                  lambda.new = exp(aux.1$par[2])
                  theta.new = optim(theta.last, prof.BS, z = z.new, 
                    z1 = z1.new, y = y.new, method = "Brent", 
                    lower = 1e-04, upper = 4.9999)$par
                  ## ECME: CM-steps on the observed log-likelihood (scale of the
                  ## baseline hazard, then frailty parameter); monotone in the likelihood
                  .ecme.env(observed.llike.0.bs.dist, c("rho.new", "lambda.new", "theta.new"), scale = "lambda.new",
                    frail = c("theta.new"), lower = c(0, 0, 1e-04), upper = c(Inf, Inf, 4.9999),
                    env = environment(), post = NULL, t = t, delta = delta, 
                  ind = cluster)
                  dif = max(abs(c(rho.last, lambda.last, theta.last) - 
                    c(rho.new, lambda.new, theta.new)))
                  theta.last = theta.new
                  rho.last = rho.new
                  lambda.last = lambda.new
                  z.last = z.new
                  i = i + 1
                }
                aux.se = .hessian.sc(observed.llike.0.bs.dist, x0 = c(rho.last, 
                  lambda.last, theta.last), t = t, delta = delta, 
                  ind = cluster)
                se = sqrt(diag(.solve.sc(aux.se)))
                llike.obs = -observed.llike.0.bs.dist(c(rho.last, 
                  lambda.last, theta.last), t = t, delta = delta, 
                  ind = cluster)
                para = c(rho.new, lambda.new, theta.new)
                names(para) = names(se) = c("rho", "lambda", 
                  "theta")
            }
            if (ncol(x) > 0) {
                cox.aux = survreg(Surv(t, delta) ~ x, dist = "weibull")
                beta.last = -coef(cox.aux)[-1]/cox.aux$scale
                lambda.last = exp(-coef(cox.aux)[1]/cox.aux$scale)
                rho.last = 1/cox.aux$scale
                if (dist == "gompertz") { gs <- .gomp.start(t, delta, x, cluster); beta.last <- gs$beta; rho.last <- gs$rho; lambda.last <- gs$lambda }
                if (dist == "loglogistic") { gs <- .llog.start(t, delta, x, cluster); beta.last <- gs$beta; rho.last <- gs$rho; lambda.last <- gs$lambda }
                while (i <= max.iter & dif > prec) {
                  phi.last = (1 + sqrt(3 * theta.last + 1) - 
                    theta.last)/theta.last
                  Lambda0.last = H.base(t, lambda.last, rho.last, 
                    dist)
                  p0.aux = r - 1/2
                  p1.aux = r + 1 - 1/2
                  a.aux = 2 * fail.cluster(Lambda0.last * exp(x %*% 
                    beta.last), cluster) + (phi.last + 1)/2
                  b.aux = phi.last^2/(2 * (phi.last + 1))
                  xi0.aux = (phi.last/(1 + phi.last)) * besselK(sqrt(a.aux * 
                    b.aux), nu = p0.aux, expon.scaled = TRUE)/(a.aux/b.aux)^(p0.aux/2)
                  xi1.aux = besselK(sqrt(a.aux * b.aux), nu = p1.aux, expon.scaled = TRUE)/(a.aux/b.aux)^(p1.aux/2)
                  nu.aux = xi1.aux/(xi0.aux + xi1.aux)
                  y.new = nu.aux
                  z.new = sqrt(b.aux/a.aux) * ((1 - nu.aux) * 
                    besselK(sqrt(a.aux * b.aux), nu = p0.aux + 
                      1, expon.scaled = TRUE)/besselK(sqrt(a.aux * b.aux), nu = p0.aux, expon.scaled = TRUE) + 
                    nu.aux * besselK(sqrt(a.aux * b.aux), nu = p1.aux + 
                      1, expon.scaled = TRUE)/besselK(sqrt(a.aux * b.aux), nu = p1.aux, expon.scaled = TRUE))
                  z1.new = sqrt(a.aux/b.aux) * ((1 - nu.aux) * 
                    besselK(sqrt(a.aux * b.aux), nu = p0.aux + 
                      1, expon.scaled = TRUE)/besselK(sqrt(a.aux * b.aux), nu = p0.aux, expon.scaled = TRUE) + 
                    nu.aux * besselK(sqrt(a.aux * b.aux), nu = p1.aux + 
                      1, expon.scaled = TRUE)/besselK(sqrt(a.aux * b.aux), nu = p1.aux, expon.scaled = TRUE)) - 
                    (2/b.aux) * ((1 - nu.aux) * p0.aux + nu.aux * 
                      p1.aux)
                  aux.1 = optim(c(beta.last, log(rho.last), log(lambda.last)), 
                    observed.llike.bs.dist.Q1, method = "BFGS", 
                    theta = theta.last, z = z.new, t = t, delta = delta, 
                    x = x, ind = ind, dist = dist)
                  beta.new = aux.1$par[1:ncol(x)]
                  rho.new = exp(aux.1$par[ncol(x) + 1])
                  lambda.new = exp(aux.1$par[ncol(x) + 2])
                  theta.new = optim(theta.last, prof.BS, z = z.new, 
                    z1 = z1.new, y = y.new, method = "Brent", 
                    lower = 1e-04, upper = 4.9999)$par
                  ## ECME: CM-steps on the observed log-likelihood (scale of the
                  ## baseline hazard, then frailty parameter); monotone in the likelihood
                  .ecme.env(observed.llike.bs.dist, c("beta.new", "rho.new", "lambda.new", "theta.new"), scale = "lambda.new",
                    frail = c("theta.new"), lower = c(-Inf, 0, 0, 1e-04), upper = c(Inf, Inf, Inf, 4.9999),
                    env = environment(), post = NULL, t = t, 
                  x = x, delta = delta, ind = cluster)
                  dif = max(abs(c(beta.last, rho.last, lambda.last, 
                    theta.last) - c(beta.new, rho.new, lambda.new, 
                    theta.new)))
                  beta.last = beta.new
                  theta.last = theta.new
                  rho.last = rho.new
                  lambda.last = lambda.new
                  z.last = z.new
                  i = i + 1
                }
                aux.se = .hessian.sc(observed.llike.bs.dist, x0 = c(beta.last, 
                  rho.last, lambda.last, theta.last), t = t, 
                  x = x, delta = delta, ind = cluster)
                se = sqrt(diag(.solve.sc(aux.se)))
                llike.obs = -observed.llike.bs.dist(c(beta.last, 
                  rho.last, lambda.last, theta.last), t = t, 
                  x = x, delta = delta, ind = cluster)
                para = c(beta.last, rho.last, lambda.last, theta.last)
                names(para) = names(se) = c(colnames(x), "rho", 
                  "lambda", "theta")
            }
            object.out <- list(coefficients = para, se = se, 
                z = z.new)
            class(object.out) <- "extrafrail"
            object.out$t <- t
            object.out$delta <- delta
            object.out$id <- cluster
            object.out$x <- x
            object.out$dist <- dist
            object.out$dist.frail <- "BS"
            object.out$tau <- .safe.num(tau.BS(theta.last))
            object.out$logLik <- llike.obs
        }
        if (dist == "pe" | dist == "exponential") {
            dist.aux = "pe"
            if (dist == "exponential") {
                dist = "pe"
                part = 0
                dist.aux = "exponential"
            }
            observed.llike.0.bs.dist <- function(eta, t, delta, 
                ind, part = NULL) {
                lambda = eta[1:length(part)]
                theta = eta[length(part) + 1]
                phi = (1 + sqrt(3 * theta + 1) - theta)/theta
                Lambda0 = H.base(t, lambda = lambda, dist = dist, 
                  part = part)
                log.lambda0 = h.base(t, lambda = lambda, dist = dist, 
                  part = part)
                r = fail.cluster(delta, ind)
                p = r - 1/2
                a = 2 * fail.cluster(Lambda0, ind) + (phi + 1)/2
                b = phi^2/(2 * (phi + 1))
                P1 = phi/2 + (1/2) * log1p(phi) - log(2) - 0.5 * 
                  log(pi) - (p/2) * (log(a) - log(b)) + log(sqrt(b/a) * 
                  besselK(sqrt(a * b), nu = p + 1, expon.scaled = TRUE) + (phi/(1 + 
                  phi)) * besselK(sqrt(a * b), nu = p, expon.scaled = TRUE)) - 
                  sqrt(a * b)
                P2 = delta * log.lambda0
                -(sum(P1) + sum(P2))
            }
            observed.llike.bs.dist <- function(eta, t, delta, 
                x, ind, part = NULL) {
                beta = eta[1:ncol(x)]
                lambda = eta[ncol(x) + 1:length(part)]
                theta = eta[ncol(x) + length(part) + 1]
                phi = (1 + sqrt(3 * theta + 1) - theta)/theta
                Lambda0 = H.base(t, lambda = lambda, dist = dist, 
                  part = part)
                log.lambda0 = h.base(t, lambda = lambda, dist = dist, 
                  part = part)
                r = fail.cluster(delta, ind)
                p = r - 1/2
                a = 2 * fail.cluster(Lambda0 * exp(x %*% beta), 
                  ind) + (phi + 1)/2
                b = phi^2/(2 * (phi + 1))
                P1 = phi/2 + (1/2) * log1p(phi) - log(2) - 0.5 * 
                  log(pi) - (p/2) * (log(a) - log(b)) + log(sqrt(b/a) * 
                  besselK(sqrt(a * b), nu = p + 1, expon.scaled = TRUE) + (phi/(1 + 
                  phi)) * besselK(sqrt(a * b), nu = p, expon.scaled = TRUE)) - 
                  sqrt(a * b)
                P2 = delta * x %*% beta + delta * log.lambda0
                -(sum(P1) + sum(P2))
            }
            observed.llike.bs.dist.Q1.0 <- function(eta, theta, 
                z, t, delta, x, ind, dist, part = NULL) {
                lambda = exp(eta[1:length(part)])
                Lambda0 = H.base(t, lambda = lambda, dist = dist, 
                  part = part)
                log.lambda0 = h.base(t, lambda = lambda, dist = dist, 
                  part = part)
                P1 = delta * log.lambda0 - z[ind] * Lambda0
                -sum(P1)
            }
            observed.llike.bs.dist.Q1 <- function(eta, theta, 
                z, t, delta, x, ind, dist, part = NULL) {
                beta = eta[1:ncol(x)]
                lambda = exp(eta[ncol(x) + 1:length(part)])
                Lambda0 = H.base(t, lambda = lambda, dist = dist, 
                  part = part)
                log.lambda0 = h.base(t, lambda = lambda, dist = dist, 
                  part = part)
                P1 = delta * x %*% beta + delta * log.lambda0 - 
                  z[ind] * Lambda0 * exp(x %*% beta)
                -sum(P1)
            }
            m = length(t)
            theta.last = 0.5
            z.last = rep(1, m)
            z1.last = rep(1, m)
            y.last = rep(0.5, m)
            r = fail.cluster(delta, cluster)
            dif = 10
            i = 1
	    lambda.last = rep(1/mean(t[which(delta==1)]), 
                      length(part))
            if (ncol(x) == 0) {
                ## starting values: piecewise exponential fit without frailty
                lambda.last = .pe.start(t, delta, part, 0)
                while (i <= max.iter & dif > prec) {
                  Lambda0.last = H.base(t, lambda = lambda.last, 
                    dist = dist, part = part)
                  phi.last = (1 + sqrt(3 * theta.last + 1) - 
                    theta.last)/theta.last
                  p0.aux = r - 1/2
                  p1.aux = r + 1 - 1/2
                  a.aux = 2 * fail.cluster(Lambda0.last, cluster) + 
                    (phi.last + 1)/2
                  b.aux = phi.last^2/(2 * (phi.last + 1))
                  xi0.aux = (phi.last/(1 + phi.last)) * besselK(sqrt(a.aux * 
                    b.aux), nu = p0.aux, expon.scaled = TRUE)/(a.aux/b.aux)^(p0.aux/2)
                  xi1.aux = besselK(sqrt(a.aux * b.aux), nu = p1.aux, expon.scaled = TRUE)/(a.aux/b.aux)^(p1.aux/2)
                  nu.aux = xi1.aux/(xi0.aux + xi1.aux)
                  y.new = nu.aux
                  z.new = sqrt(b.aux/a.aux) * ((1 - nu.aux) * 
                    besselK(sqrt(a.aux * b.aux), nu = p0.aux + 
                      1, expon.scaled = TRUE)/besselK(sqrt(a.aux * b.aux), nu = p0.aux, expon.scaled = TRUE) + 
                    nu.aux * besselK(sqrt(a.aux * b.aux), nu = p1.aux + 
                      1, expon.scaled = TRUE)/besselK(sqrt(a.aux * b.aux), nu = p1.aux, expon.scaled = TRUE))
                  z1.new = sqrt(a.aux/b.aux) * ((1 - nu.aux) * 
                    besselK(sqrt(a.aux * b.aux), nu = p0.aux + 
                      1, expon.scaled = TRUE)/besselK(sqrt(a.aux * b.aux), nu = p0.aux, expon.scaled = TRUE) + 
                    nu.aux * besselK(sqrt(a.aux * b.aux), nu = p1.aux + 
                      1, expon.scaled = TRUE)/besselK(sqrt(a.aux * b.aux), nu = p1.aux, expon.scaled = TRUE)) - 
                    (2/b.aux) * ((1 - nu.aux) * p0.aux + nu.aux * 
                      p1.aux)
                  aux.1 = optim(log(lambda.last), observed.llike.bs.dist.Q1.0, 
                    method = "BFGS", theta = theta.last, z = z.new, 
                    t = t, delta = delta, x = x, ind = ind, dist = dist, 
                    part = part)
                  lambda.new = exp(aux.1$par[1:length(part)])
                  theta.new = optim(theta.last, prof.BS, z = z.new, 
                    z1 = z1.new, y = y.new, method = "Brent", 
                    lower = 1e-04, upper = 4.9999)$par
                  ## ECME: CM-steps on the observed log-likelihood (scale of the
                  ## baseline hazard, then frailty parameter); monotone in the likelihood
                  .ecme.env(observed.llike.0.bs.dist, c("lambda.new", "theta.new"), scale = "lambda.new",
                    frail = c("theta.new"), lower = c(0, 1e-04), upper = c(Inf, 4.9999),
                    env = environment(), post = NULL, t = t, delta = delta, ind = cluster, 
                  part = part)
                  dif = max(abs(c(lambda.last, theta.last) - 
                    c(lambda.new, theta.new)))
                  theta.last = theta.new
                  lambda.last = lambda.new
                  z.last = z.new
                  i = i + 1
                }
                aux.se = .hessian.sc(observed.llike.0.bs.dist, x0 = c(lambda.last, 
                  theta.last), t = t, delta = delta, ind = cluster, 
                  part = part)
                se = sqrt(diag(.solve.sc(aux.se)))
                llike.obs = -observed.llike.0.bs.dist(c(lambda.last, 
                  theta.last), t = t, delta = delta, ind = cluster, 
                  part = part)
                para = c(lambda.new, theta.new)
                names(para) = names(se) = c(paste("lambda", 1:length(part), 
                  sep = ""), "theta")
                if (dist.aux == "exponential") 
                  names(para) = names(se) = c("lambda", "theta")
            }
            if (ncol(x) > 0) {
                cox.aux = survreg(Surv(t, delta) ~ x, dist = "weibull")
                beta.last = -coef(cox.aux)[-1]/cox.aux$scale
                lambda.last = rep(1/mean(t[which(delta==1)]), 
                  length(part))
                ## starting values: piecewise exponential fit without frailty
                lambda.last = .pe.start(t, delta, part, c(x %*% beta.last))
                while (i <= max.iter & dif > prec) {
                  phi.last = (1 + sqrt(3 * theta.last + 1) - 
                    theta.last)/theta.last
                  Lambda0.last = H.base(t, lambda = lambda.last, 
                    dist = dist, part = part)
                  p0.aux = r - 1/2
                  p1.aux = r + 1 - 1/2
                  a.aux = 2 * fail.cluster(Lambda0.last * exp(x %*% 
                    beta.last), cluster) + (phi.last + 1)/2
                  b.aux = phi.last^2/(2 * (phi.last + 1))
                  xi0.aux = (phi.last/(1 + phi.last)) * besselK(sqrt(a.aux * 
                    b.aux), nu = p0.aux, expon.scaled = TRUE)/(a.aux/b.aux)^(p0.aux/2)
                  xi1.aux = besselK(sqrt(a.aux * b.aux), nu = p1.aux, expon.scaled = TRUE)/(a.aux/b.aux)^(p1.aux/2)
                  nu.aux = xi1.aux/(xi0.aux + xi1.aux)
                  y.new = nu.aux
                  z.new = sqrt(b.aux/a.aux) * ((1 - nu.aux) * 
                    besselK(sqrt(a.aux * b.aux), nu = p0.aux + 
                      1, expon.scaled = TRUE)/besselK(sqrt(a.aux * b.aux), nu = p0.aux, expon.scaled = TRUE) + 
                    nu.aux * besselK(sqrt(a.aux * b.aux), nu = p1.aux + 
                      1, expon.scaled = TRUE)/besselK(sqrt(a.aux * b.aux), nu = p1.aux, expon.scaled = TRUE))
                  z1.new = sqrt(a.aux/b.aux) * ((1 - nu.aux) * 
                    besselK(sqrt(a.aux * b.aux), nu = p0.aux + 
                      1, expon.scaled = TRUE)/besselK(sqrt(a.aux * b.aux), nu = p0.aux, expon.scaled = TRUE) + 
                    nu.aux * besselK(sqrt(a.aux * b.aux), nu = p1.aux + 
                      1, expon.scaled = TRUE)/besselK(sqrt(a.aux * b.aux), nu = p1.aux, expon.scaled = TRUE)) - 
                    (2/b.aux) * ((1 - nu.aux) * p0.aux + nu.aux * 
                      p1.aux)
                  aux.1 = optim(c(beta.last, log(lambda.last)), 
                    observed.llike.bs.dist.Q1, method = "BFGS", 
                    theta = theta.last, z = z.new, t = t, delta = delta, 
                    x = x, ind = ind, dist = dist, part = part)
                  beta.new = aux.1$par[1:ncol(x)]
                  lambda.new = exp(aux.1$par[ncol(x) + 1:length(part)])
                  theta.new = optim(theta.last, prof.BS, z = z.new, 
                    z1 = z1.new, y = y.new, method = "Brent", 
                    lower = 1e-04, upper = 4.9999)$par
                  ## ECME: CM-steps on the observed log-likelihood (scale of the
                  ## baseline hazard, then frailty parameter); monotone in the likelihood
                  .ecme.env(observed.llike.bs.dist, c("beta.new", "lambda.new", "theta.new"), scale = "lambda.new",
                    frail = c("theta.new"), lower = c(-Inf, 0, 1e-04), upper = c(Inf, Inf, 4.9999),
                    env = environment(), post = NULL, t = t, x = x, delta = delta, 
                  ind = cluster, part = part)
                  dif = max(abs(c(beta.last, lambda.last, theta.last) - 
                    c(beta.new, lambda.new, theta.new)))
                  beta.last = beta.new
                  theta.last = theta.new
                  lambda.last = lambda.new
                  z.last = z.new
                  i = i + 1
                }
                aux.se = .hessian.sc(observed.llike.bs.dist, x0 = c(beta.last, 
                  lambda.last, theta.last), t = t, x = x, delta = delta, 
                  ind = cluster, part = part)
                se = sqrt(diag(.solve.sc(aux.se)))
                llike.obs = -observed.llike.bs.dist(c(beta.last, 
                  lambda.last, theta.last), t = t, x = x, delta = delta, 
                  ind = cluster, part = part)
                para = c(beta.last, lambda.last, theta.last)
                names(para) = names(se) = c(colnames(x), paste("lambda", 
                  1:length(part), sep = ""), "theta")
                if (dist.aux == "exponential") 
                  names(para) = names(se) = c(colnames(x), "lambda", 
                    "theta")
            }
            object.out <- list(coefficients = para, se = se, 
                z = z.new)
            class(object.out) <- "extrafrail"
            object.out$t <- t
            object.out$delta <- delta
            object.out$id <- cluster
            object.out$x <- x
            object.out$dist <- dist.aux
            object.out$dist.frail <- "BS"
            object.out$tau <- .safe.num(tau.BS(theta.last))
            object.out$logLik <- llike.obs
            if (dist.aux == "pe") 
                object.out$part <- part
        }
        ## Nonparametric baseline. Lambda0 is estimated by the Breslow estimator
        ## (jumps at the observed failure times) with the log of the current
        ## frailty predictions as offset (M1-step via coxph). The reported
        ## log-likelihood is the profile (NPMLE) log-likelihood
        ## l(beta, theta) = sum_i log[(-1)^r_i L^(r_i)(s_i)] + sum delta*x'beta
        ##                 + sum_k d_k log(dLambda0(t_k)),
        ## obtained by replacing Lambda0 by its Breslow estimate. It can be used
        ## to compare frailty distributions fitted with the same nonparametric
        ## baseline (AIC), but it is not comparable with the log-likelihood of
        ## models with a parametric baseline. Standard errors are obtained from
        ## the Hessian of the profile log-likelihood (see .np.profile.hess). For
        ## H0: theta = 0 (boundary of the parameter space) the LRT statistic has
        ## asymptotic null distribution 0.5*chi2(0) + 0.5*chi2(1). The algorithm is
        ## an ECME: after the coxph step, the scale of the Breslow estimator and
        ## the frailty parameter(s) are updated by maximizing this profile
        ## log-likelihood (see .ecme.np.env).
        if (dist == "np") {
            observed.llike.0.bs <- function(eta, t, delta, ind, 
                cox.aux, pc = FALSE) {
                theta = eta
                phi = (1 + sqrt(3 * theta + 1) - theta)/theta
                Lambda0 = cumhazard.basal(t, cox.aux)
                r = fail.cluster(delta, ind)
                p = r - 1/2
                a = 2 * fail.cluster(Lambda0, ind) + (phi + 1)/2
                b = phi^2/(2 * (phi + 1))
                P1 = phi/2 + (1/2) * log1p(phi) - log(2) - 0.5 * 
                  log(pi) - (p/2) * (log(a) - log(b)) + log(sqrt(b/a) * 
                  besselK(sqrt(a * b), nu = p + 1, expon.scaled = TRUE) + (phi/(1 + 
                  phi)) * besselK(sqrt(a * b), nu = p, expon.scaled = TRUE)) - 
                  sqrt(a * b)
                if (pc) return(P1)
                -sum(P1)
            }
            observed.llike.bs <- function(eta, t, delta, x, ind, 
                cox.aux, pc = FALSE) {
                theta = eta[length(eta)]
                phi = (1 + sqrt(3 * theta + 1) - theta)/theta
                beta = eta[-length(eta)]
                Lambda0 = cumhazard.basal(t, cox.aux)
                r = fail.cluster(delta, ind)
                p = r - 1/2
                a = 2 * fail.cluster(Lambda0 * exp(x %*% beta), 
                  ind) + (phi + 1)/2
                b = phi^2/(2 * (phi + 1))
                P1 = phi/2 + (1/2) * log1p(phi) - log(2) - 0.5 * 
                  log(pi) - (p/2) * (log(a) - log(b)) + log(sqrt(b/a) * 
                  besselK(sqrt(a * b), nu = p + 1, expon.scaled = TRUE) + (phi/(1 + 
                  phi)) * besselK(sqrt(a * b), nu = p, expon.scaled = TRUE)) - 
                  sqrt(a * b)
                P2 = delta * x %*% beta
                if (pc) return(P1)
                -(sum(P1) + sum(P2))
            }
            cumhazard.basal <- function(t, coxph.object) .breslow(t, 
                delta, coxph.object$lp.full)
            m = length(t)
            theta.last = 0.5
            z.last = rep(1, m)
            r = fail.cluster(delta, cluster)
            dif = 10
            i = 1
            if (ncol(x) == 0) {
                while (i <= max.iter & dif > prec) {
                  phi.last = (1 + sqrt(3 * theta.last + 1) - 
                    theta.last)/theta.last
                  cox.aux = coxph(Surv(t, delta) ~ offset(log(z.last[cluster])))
                  cox.aux$lp.full = log(z.last[cluster])
                  ## ECME: CM-steps on the observed (profile) log-likelihood: scale of
                  ## the Breslow estimator, then frailty parameter(s)
                  .ecme.np.env(observed.llike.0.bs, beta = FALSE, frail = c("theta.last"),
                    lower = c(1e-04), upper = c(4.9999), env = environment(),
                    post = quote(phi.last <- (1 + sqrt(3 * theta.last + 1) - theta.last)/theta.last), t = t, delta = delta, ind = cluster)
                  Lambda0.new = cumhazard.basal(t, cox.aux)
                  p0.aux = r - 1/2
                  p1.aux = r + 1 - 1/2
                  a.aux = 2 * fail.cluster(Lambda0.new, cluster) + 
                    (phi.last + 1)/2
                  b.aux = phi.last^2/(2 * (phi.last + 1))
                  xi0.aux = (phi.last/(1 + phi.last)) * besselK(sqrt(a.aux * 
                    b.aux), nu = p0.aux, expon.scaled = TRUE)/(a.aux/b.aux)^(p0.aux/2)
                  xi1.aux = besselK(sqrt(a.aux * b.aux), nu = p1.aux, expon.scaled = TRUE)/(a.aux/b.aux)^(p1.aux/2)
                  nu.aux = xi1.aux/(xi0.aux + xi1.aux)
                  y.new = nu.aux
                  z.new = sqrt(b.aux/a.aux) * ((1 - nu.aux) * 
                    besselK(sqrt(a.aux * b.aux), nu = p0.aux + 
                      1, expon.scaled = TRUE)/besselK(sqrt(a.aux * b.aux), nu = p0.aux, expon.scaled = TRUE) + 
                    nu.aux * besselK(sqrt(a.aux * b.aux), nu = p1.aux + 
                      1, expon.scaled = TRUE)/besselK(sqrt(a.aux * b.aux), nu = p1.aux, expon.scaled = TRUE))
                  z1.new = sqrt(a.aux/b.aux) * ((1 - nu.aux) * 
                    besselK(sqrt(a.aux * b.aux), nu = p0.aux + 
                      1, expon.scaled = TRUE)/besselK(sqrt(a.aux * b.aux), nu = p0.aux, expon.scaled = TRUE) + 
                    nu.aux * besselK(sqrt(a.aux * b.aux), nu = p1.aux + 
                      1, expon.scaled = TRUE)/besselK(sqrt(a.aux * b.aux), nu = p1.aux, expon.scaled = TRUE)) - 
                    (2/b.aux) * ((1 - nu.aux) * p0.aux + nu.aux * 
                      p1.aux)
                  theta.new = optim(theta.last, prof.BS, z = z.new, 
                    z1 = z1.new, y = y.new, method = "Brent", 
                    lower = 1e-04, upper = 4.9999)$par
                  ## the frailty parameter(s) of this iteration are the ECME ones
                  theta.new = theta.last
                  dif = max(abs(theta.last - theta.new))
                  dif = max(dif, .ecme.dif)
                  theta.last = theta.new
                  z.last = z.new
                  i = i + 1
                }
                aux.se = .np.profile.hess(observed.llike.0.bs, x0 = c(theta.last), nb = 0, env = environment(), 
                  t = t, delta = delta, ind = cluster)
                llike.obs = -observed.llike.0.bs(c(theta.last), 
                  t = t, delta = delta, ind = cluster, cox.aux = cox.aux) + 
                  .breslow.jump.ll(t, delta, cox.aux$lp.full)
                se = sqrt(diag(.solve.sc(aux.se)))
                para = c(theta.new)
                names(para) = names(se) = c("theta")
            }
            if (ncol(x) > 0) {
                cox.aux = coxph(Surv(t, delta) ~ x)
                beta.last = coef(cox.aux)
                while (i <= max.iter & dif > prec) {
                  phi.last = (1 + sqrt(3 * theta.last + 1) - 
                    theta.last)/theta.last
                  cox.aux = coxph(Surv(t, delta) ~ x + offset(log(z.last[cluster])))
                  cox.aux$lp.full = c(x %*% coef(cox.aux)) + log(z.last[cluster])
                  beta.new = coef(cox.aux)
                  ## ECME: CM-steps on the observed (profile) log-likelihood: scale of
                  ## the Breslow estimator, then frailty parameter(s)
                  .ecme.np.env(observed.llike.bs, beta = TRUE, frail = c("theta.last"),
                    lower = c(1e-04), upper = c(4.9999), env = environment(),
                    post = quote(phi.last <- (1 + sqrt(3 * theta.last + 1) - theta.last)/theta.last), t = t, delta = delta, x = x, ind = cluster)
                  Lambda0.new = cumhazard.basal(t, cox.aux)
                  p0.aux = r - 1/2
                  p1.aux = r + 1 - 1/2
                  a.aux = 2 * fail.cluster(Lambda0.new * exp(x %*% 
                    beta.new), cluster) + (phi.last + 1)/2
                  b.aux = phi.last^2/(2 * (phi.last + 1))
                  xi0.aux = (phi.last/(1 + phi.last)) * besselK(sqrt(a.aux * 
                    b.aux), nu = p0.aux, expon.scaled = TRUE)/(a.aux/b.aux)^(p0.aux/2)
                  xi1.aux = besselK(sqrt(a.aux * b.aux), nu = p1.aux, expon.scaled = TRUE)/(a.aux/b.aux)^(p1.aux/2)
                  nu.aux = xi1.aux/(xi0.aux + xi1.aux)
                  y.new = nu.aux
                  z.new = sqrt(b.aux/a.aux) * ((1 - nu.aux) * 
                    besselK(sqrt(a.aux * b.aux), nu = p0.aux + 
                      1, expon.scaled = TRUE)/besselK(sqrt(a.aux * b.aux), nu = p0.aux, expon.scaled = TRUE) + 
                    nu.aux * besselK(sqrt(a.aux * b.aux), nu = p1.aux + 
                      1, expon.scaled = TRUE)/besselK(sqrt(a.aux * b.aux), nu = p1.aux, expon.scaled = TRUE))
                  z1.new = sqrt(a.aux/b.aux) * ((1 - nu.aux) * 
                    besselK(sqrt(a.aux * b.aux), nu = p0.aux + 
                      1, expon.scaled = TRUE)/besselK(sqrt(a.aux * b.aux), nu = p0.aux, expon.scaled = TRUE) + 
                    nu.aux * besselK(sqrt(a.aux * b.aux), nu = p1.aux + 
                      1, expon.scaled = TRUE)/besselK(sqrt(a.aux * b.aux), nu = p1.aux, expon.scaled = TRUE)) - 
                    (2/b.aux) * ((1 - nu.aux) * p0.aux + nu.aux * 
                      p1.aux)
                  theta.new = optim(theta.last, prof.BS, z = z.new, 
                    z1 = z1.new, y = y.new, method = "Brent", 
                    lower = 1e-04, upper = 4.9999)$par
                  ## the frailty parameter(s) of this iteration are the ECME ones
                  theta.new = theta.last
                  dif = max(abs(c(beta.last, theta.last) - c(beta.new, 
                    theta.new)))
                  dif = max(dif, .ecme.dif)
                  beta.last = beta.new
                  theta.last = theta.new
                  z.last = z.new
                  i = i + 1
                }
                aux.se = .np.profile.hess(observed.llike.bs, x0 = c(beta.last, 
                  theta.last), nb = ncol(x), env = environment(), t = t, delta = delta, x = x, ind = cluster)
                llike.obs = -observed.llike.bs(c(beta.last, 
                  theta.last), t = t, delta = delta, x = x, ind = cluster, 
                  cox.aux = cox.aux) + 
                  .breslow.jump.ll(t, delta, cox.aux$lp.full)
                se = sqrt(diag(.solve.sc(aux.se)))
                para = c(beta.new, theta.new)
                names(para) = names(se) = c(colnames(x), "theta")
            }
            bb = list(time = sort(unique(t)))
            bb$hazard = .breslow(t, delta, cox.aux$lp.full, at = bb$time)
            Lambda0 = cbind(bb$time, bb$hazard)
            colnames(Lambda0) = c("time", "hazard")
            object.out <- list(coefficients = para, se = se, 
                z = z.new)
            class(object.out) <- "extrafrail"
            object.out$t <- t
            object.out$delta <- delta
            object.out$id <- cluster
            object.out$Lambda0 <- Lambda0
            object.out$logLik <- llike.obs
            object.out$x <- x
            object.out$dist <- dist
            object.out$dist.frail <- "BS"
            object.out$tau <- .safe.num(tau.BS(theta.last))
        }
        object.out$vcov <- .vcov.ef(aux.se, function(q) q, 1, names(object.out$coefficients), object.out$se)
        object.out$iter <- i - 1
        object.out$converged <- (dif <= prec)
        object.out
    }
    frailtyTN <- function(formula, data, dist = "np", prec = 1e-04, 
        max.iter = 1000, part = NULL) {
        ratio <- function(x) exp(dnorm(x, log = TRUE) - pnorm(x, 
            log.p = TRUE))
        prof.TN <- function(nu, z, z2) {
            ll = log1p(nu + ratio(nu) - 1) - 0.5 * (z2 * (nu + 
                ratio(nu))^2 - 2 * z * (nu + ratio(nu)) * nu + 
                nu^2) - pnorm(nu, log.p = TRUE)
            -sum(ll)
        }
        fail.cluster <- function(delta, indice) as.vector(rowsum(as.vector(delta), 
            indice, reorder = TRUE))
        vari.tn <- function(nu) {
            (nu + ratio(nu))^(-2) - ratio(nu) * (nu + ratio(nu))^(-1)
        }
        C.k.aux <- function(x, k, ri, bi, nu) {
            exp((ri + k) * log(x) - x * bi - x^2 * 0.5 * (nu + 
                ratio(nu))^2)
        }
        C.k <- function(k, ri, bi, nu) {
            ## log of int_0^Inf x^(ri+k) exp(-x*bi - x^2*(nu+ratio(nu))^2/2) dx
            ## (closed form through a stable recursion, vectorized; see .lK.tn)
            .lK.tn(ri + k, bi, nu + ratio(nu))
        }
        dg <- function(x) {
            -2 * (x + ratio(x))^(-3) * (1 - ratio(x) * (x + ratio(x))) + 
                ratio(x) + ratio(x) * (x + ratio(x))^(-2) * (1 - 
                ratio(x) * (x + ratio(x)))
        }
        tau.TN.aux <- function(x, theta) {
            eq.vari.tn = function(nu, theta) {
                vari.tn(nu) - theta
            }
            nu = uniroot(eq.vari.tn, lower = -20, upper = 20, 
                theta = theta, extendInt = "yes")$root
            b = nu + exp(dnorm(nu, log = TRUE) - pnorm(nu, log.p = TRUE))
            L = exp(pnorm(nu - x/b, log.p = TRUE) - pnorm(nu, 
                log.p = TRUE) + (x/b) * (-nu + x/(2 * b)))
            L2 = L/b^2 * ((nu - x/b) * (exp(dnorm(nu - x/b, log = TRUE) - 
                pnorm(nu - x/b, log.p = TRUE)) + nu - x/b) + 
                1)
            pmax(0, x * L^2/b^2 * ((nu - x/b) * (exp(dnorm(nu - 
                x/b, log = TRUE) - pnorm(nu - x/b, log.p = TRUE)) + 
                nu - x/b) + 1))
        }
        L.deriv <- function(s, nu, n) {
            gamma = nu + ratio(nu)
            alpha = nu - s/gamma
            L0 = exp(pnorm(alpha, log.p = TRUE) - pnorm(nu, log.p = TRUE) + 
                (s/gamma) * (0.5 * s/gamma - nu))
            L1 = -(L0/gamma) * (alpha + ratio(alpha))
            L2 = (L0/gamma^2) * (alpha * (ratio(alpha) + alpha) + 
                1)
            if (n == 0) 
                L = L0
            if (n == 1) 
                L = L1
            if (n == 2) 
                L = L2
            if (n > 2) {
                L = c(L1, L2)
                for (i in 3:n) {
                  L[i] = (i - 1) * L[i - 2]/gamma^2 - alpha * 
                    L[i - 1]/gamma
                }
                L = L[n]
            }
            L
        }
        tau.TN = function(theta) {
            nu = uniroot(function(nu) vari.tn(nu) - theta, lower = -20, 
                upper = 20, extendInt = "yes")$root
            b = nu + ratio(nu)
            f = function(u) sapply(exp(u), function(x) x * exp(pnorm(nu - 
                x/b, log.p = TRUE) - pnorm(nu, log.p = TRUE) + (x/b) * 
                (-nu + x/(2 * b)) + .lM.tn(x, nu, 2))) * exp(u)
            4 * integrate(f, lower = -25, upper = 12, rel.tol = 1e-08)$value - 1
        }
        if (dist == "weibull" || dist == "gompertz" || dist == "loglogistic") {
            observed.llike.0.tn.dist <- function(eta, t, delta, 
                ind, dist, part = NULL) {
                rho = eta[1]
                lambda = eta[2]
                nu = eta[3]
                Lambda0 = H.base(t, lambda, rho, dist)
                log.lambda0 = h.base(t, lambda, rho, dist)
                r = fail.cluster(delta, ind)
                b = fail.cluster(Lambda0, ind)
                P1 = .lM.tn(b, nu, r)
                P2 = delta * log.lambda0
                -(sum(P1) + sum(P2))
            }
            observed.llike.tn.dist <- function(eta, t, delta, 
                x, ind, dist, part = NULL) {
                beta = eta[1:ncol(x)]
                rho = eta[ncol(x) + 1]
                lambda = eta[ncol(x) + 2]
                nu = eta[ncol(x) + 3]
                Lambda0 = H.base(t, lambda, rho, dist)
                log.lambda0 = h.base(t, lambda, rho, dist)
                r = fail.cluster(delta, ind)
                b = fail.cluster(Lambda0 * exp(x %*% beta), ind)
                P1 = .lM.tn(b, nu, r)
                P2 = delta * x %*% beta + delta * log.lambda0
                -(sum(P1) + sum(P2))
            }
            observed.llike.tn.dist.Q1.0 <- function(eta, z, t, 
                delta, x, ind, dist, part = NULL) {
                rho = exp(eta[1])
                lambda = exp(eta[2])
                Lambda0 = H.base(t, lambda, rho, dist)
                log.lambda0 = h.base(t, lambda, rho, dist)
                P1 = delta * log.lambda0 - z[ind] * Lambda0
                -sum(P1)
            }
            observed.llike.tn.dist.Q1 <- function(eta, z, t, 
                delta, x, ind, dist, part = NULL) {
                beta = eta[1:ncol(x)]
                rho = exp(eta[ncol(x) + 1])
                lambda = exp(eta[ncol(x) + 2])
                Lambda0 = H.base(t, lambda, rho, dist)
                log.lambda0 = h.base(t, lambda, rho, dist)
                P1 = delta * x %*% beta + delta * log.lambda0 - 
                  z[ind] * Lambda0 * exp(x %*% beta)
                -sum(P1)
            }
            m = length(t)
            nu.last = 2
            theta.last = vari.tn(nu.last)
            z.last = rep(1, m)
            z2.last = rep(1, m)
            r = fail.cluster(delta, cluster)
            dif = 10
            i = 1
            rho.last = 1
            lambda.last = 1
            if (ncol(x) == 0) {
                ## starting values: Weibull fit without frailty
                sr.aux = survreg(Surv(t, delta) ~ 1, dist = "weibull")
                rho.last = unname(1/sr.aux$scale)
                lambda.last = unname(exp(-coef(sr.aux)[1]/sr.aux$scale))
                if (dist == "gompertz") { gs <- .gomp.start(t, delta, NULL, cluster); rho.last <- gs$rho; lambda.last <- gs$lambda }
                if (dist == "loglogistic") { gs <- .llog.start(t, delta, NULL, cluster); rho.last <- gs$rho; lambda.last <- gs$lambda }
                while (i <= max.iter & dif > prec) {
                  Lambda0.last = H.base(t, lambda.last, rho.last, 
                    dist)
                  b.aux = fail.cluster(Lambda0.last, cluster) - 
                    nu.last * (nu.last + ratio(nu.last))
                  C0 = C.k(0, r, b.aux, nu.last)
                  C1 = C.k(1, r, b.aux, nu.last)
                  C2 = C.k(2, r, b.aux, nu.last)
                  z.new = exp(C1 - C0)
                  z2.new = exp(C2 - C0)
                  aux.1 = optim(c(log(rho.last), log(lambda.last)), 
                    observed.llike.tn.dist.Q1.0, method = "BFGS", 
                    z = z.new, t = t, delta = delta, x = x, ind = ind, 
                    dist = dist)
                  rho.new = exp(aux.1$par[1])
                  lambda.new = exp(aux.1$par[2])
                  nu.new = optim(nu.last, prof.TN, z = z.new, 
                    z2 = z2.new, method = "Brent", lower = max(-40, 
                      nu.last - 3), upper = min(40, nu.last + 
                      3))$par
                  theta.new = vari.tn(nu.new)
                  ## ECME: CM-steps on the observed log-likelihood (scale of the
                  ## baseline hazard, then frailty parameter); monotone in the likelihood
                  .ecme.env(observed.llike.0.tn.dist, c("rho.new", "lambda.new", "nu.new"), scale = "lambda.new",
                    frail = c("nu.new"), lower = c(0, 0, -40), upper = c(Inf, Inf, 40),
                    env = environment(), post = quote(theta.new <- vari.tn(nu.new)), t = t, delta = delta, 
                  ind = cluster, dist = dist)
                  dif = max(abs(c(rho.last, lambda.last, theta.last) - 
                    c(rho.new, lambda.new, theta.new)))
                  theta.last = theta.new
                  rho.last = rho.new
                  lambda.last = lambda.new
                  nu.last = nu.new
                  z.last = z.new
                  z2.last = z2.new
                  i = i + 1
                }
                theta.last = theta.new = vari.tn(nu.last)
                aux.se = .hessian.sc(observed.llike.0.tn.dist, x0 = c(rho.last, 
                  lambda.last, nu.last), t = t, delta = delta, 
                  ind = cluster, dist = dist)
                se = sqrt(diag(.solve.sc(aux.se)))
                se[length(se)] = se[length(se)] * abs(dg(nu.last))
                llike.obs = -observed.llike.0.tn.dist(c(rho.last, 
                  lambda.last, nu.last), t = t, delta = delta, 
                  ind = cluster, dist = dist)
                para = c(rho.new, lambda.new, theta.new)
                names(para) = names(se) = c("rho", "lambda", 
                  "theta")
            }
            if (ncol(x) > 0) {
                cox.aux = survreg(Surv(t, delta) ~ x, dist = "weibull")
                beta.last = -coef(cox.aux)[-1]/cox.aux$scale
                lambda.last = exp(-coef(cox.aux)[1]/cox.aux$scale)
                rho.last = 1/cox.aux$scale
                if (dist == "gompertz") { gs <- .gomp.start(t, delta, x, cluster); beta.last <- gs$beta; rho.last <- gs$rho; lambda.last <- gs$lambda }
                if (dist == "loglogistic") { gs <- .llog.start(t, delta, x, cluster); beta.last <- gs$beta; rho.last <- gs$rho; lambda.last <- gs$lambda }
                while (i <= max.iter & dif > prec) {
                  Lambda0.last = H.base(t, lambda.last, rho.last, 
                    dist)
                  b.aux = fail.cluster(Lambda0.last * exp(x %*% 
                    beta.last), cluster) - nu.last * (nu.last + 
                    ratio(nu.last))
                  C0 = C.k(0, r, b.aux, nu.last)
                  C1 = C.k(1, r, b.aux, nu.last)
                  C2 = C.k(2, r, b.aux, nu.last)
                  z.new = exp(C1 - C0)
                  z2.new = exp(C2 - C0)
                  aux.1 = optim(c(beta.last, log(rho.last), log(lambda.last)), 
                    observed.llike.tn.dist.Q1, method = "BFGS", 
                    z = z.new, t = t, delta = delta, x = x, ind = ind, 
                    dist = dist)
                  beta.new = aux.1$par[1:ncol(x)]
                  rho.new = exp(aux.1$par[ncol(x) + 1])
                  lambda.new = exp(aux.1$par[ncol(x) + 2])
                  nu.new = optim(nu.last, prof.TN, z = z.new, 
                    z2 = z2.new, method = "Brent", lower = -40, 
                    upper = 40)$par
                  theta.new = vari.tn(nu.new)
                  ## ECME: CM-steps on the observed log-likelihood (scale of the
                  ## baseline hazard, then frailty parameter); monotone in the likelihood
                  .ecme.env(observed.llike.tn.dist, c("beta.new", "rho.new", "lambda.new", "nu.new"), scale = "lambda.new",
                    frail = c("nu.new"), lower = c(-Inf, 0, 0, -40), upper = c(Inf, Inf, Inf, 40),
                    env = environment(), post = quote(theta.new <- vari.tn(nu.new)), t = t, x = x, 
                  delta = delta, ind = cluster, dist = dist)
                  dif = max(abs(c(beta.last, rho.last, lambda.last, 
                    theta.last) - c(beta.new, rho.new, lambda.new, 
                    theta.new)))
                  beta.last = beta.new
                  theta.last = theta.new
                  rho.last = rho.new
                  lambda.last = lambda.new
                  nu.last = nu.new
                  z.last = z.new
                  z2.last = z2.new
                  i = i + 1
                }
                theta.last = theta.new = vari.tn(nu.last)
                aux.se = .hessian.sc(observed.llike.tn.dist, x0 = c(beta.last, 
                  rho.last, lambda.last, nu.last), t = t, x = x, 
                  delta = delta, ind = cluster, dist = dist)
                se = sqrt(diag(.solve.sc(aux.se)))
                se[length(se)] = se[length(se)] * abs(dg(nu.last))
                llike.obs = -observed.llike.tn.dist(c(beta.last, 
                  rho.last, lambda.last, nu.last), t = t, x = x, 
                  delta = delta, ind = cluster, dist = dist)
                para = c(beta.new, rho.new, lambda.new, theta.new)
                names(para) = names(se) = c(colnames(x), "rho", 
                  "lambda", "theta")
            }
            object.out <- list(coefficients = para, se = se, 
                z = z.new, z2 = z2.new)
            class(object.out) <- "extrafrail"
            object.out$t <- t
            object.out$delta <- delta
            object.out$id <- cluster
            object.out$x <- x
            object.out$dist <- dist
            object.out$dist.frail <- "TN"
            object.out$tau <- .safe.num(tau.TN(theta.last))
            object.out$logLik <- llike.obs
        }
        if (dist == "pe" | dist == "exponential") {
            dist.aux = "pe"
            if (dist == "exponential") {
                dist = "pe"
                part = 0
                dist.aux = "exponential"
            }
            observed.llike.0.tn.dist <- function(eta, t, delta, 
                ind, dist, part = NULL) {
                lambda = eta[1:length(part)]
                nu = eta[length(part) + 1]
                Lambda0 = H.base(t, lambda = lambda, dist = dist, 
                  part = part)
                log.lambda0 = h.base(t, lambda = lambda, dist = dist, 
                  part = part)
                r = fail.cluster(delta, ind)
                b = fail.cluster(Lambda0, ind)
                P1 = .lM.tn(b, nu, r)
                P2 = delta * log.lambda0
                -(sum(P1) + sum(P2))
            }
            observed.llike.tn.dist <- function(eta, t, delta, 
                x, ind, dist, part = NULL) {
                beta = eta[1:ncol(x)]
                lambda = eta[ncol(x) + 1:length(part)]
                nu = eta[ncol(x) + length(part) + 1]
                Lambda0 = H.base(t, lambda = lambda, dist = dist, 
                  part = part)
                log.lambda0 = h.base(t, lambda = lambda, dist = dist, 
                  part = part)
                r = fail.cluster(delta, ind)
                b = fail.cluster(Lambda0 * exp(x %*% beta), ind)
                P1 = .lM.tn(b, nu, r)
                P2 = delta * x %*% beta + delta * log.lambda0
                -(sum(P1) + sum(P2))
            }
            observed.llike.tn.dist.Q1.0 <- function(eta, z, t, 
                delta, x, ind, dist, part = NULL) {
                lambda = exp(eta[1:length(part)])
                Lambda0 = H.base(t, lambda = lambda, dist = dist, 
                  part = part)
                log.lambda0 = h.base(t, lambda = lambda, dist = dist, 
                  part = part)
                P1 = delta * log.lambda0 - z[ind] * Lambda0
                -sum(P1)
            }
            observed.llike.tn.dist.Q1 <- function(eta, z, t, 
                delta, x, ind, dist, part = NULL) {
                beta = eta[1:ncol(x)]
                lambda = exp(eta[ncol(x) + 1:length(part)])
                Lambda0 = H.base(t, lambda = lambda, dist = dist, 
                  part = part)
                log.lambda0 = h.base(t, lambda = lambda, dist = dist, 
                  part = part)
                P1 = delta * x %*% beta + delta * log.lambda0 - 
                  z[ind] * Lambda0 * exp(x %*% beta)
                -sum(P1)
            }
            m = length(t)
            nu.last = 2
            theta.last = vari.tn(nu.last)
            z.last = rep(1, m)
            z2.last = rep(1, m)
            r = fail.cluster(delta, cluster)
            dif = 10
            i = 1
	    lambda.last = rep(1/mean(t[which(delta==1)]), 
                      length(part))
            if (ncol(x) == 0) {
                ## starting values: piecewise exponential fit without frailty
                lambda.last = .pe.start(t, delta, part, 0)
                while (i <= max.iter & dif > prec) {
                  Lambda0.last = H.base(t, lambda = lambda.last, 
                    dist = dist, part = part)
                  b.aux = fail.cluster(Lambda0.last, cluster) - 
                    nu.last * (nu.last + ratio(nu.last))
                  C0 = C.k(0, r, b.aux, nu.last)
                  C1 = C.k(1, r, b.aux, nu.last)
                  C2 = C.k(2, r, b.aux, nu.last)
                  z.new = exp(C1 - C0)
                  z2.new = exp(C2 - C0)
                  aux.1 = optim(log(lambda.last), observed.llike.tn.dist.Q1.0, 
                    method = "BFGS", z = z.new, t = t, delta = delta, 
                    x = x, ind = ind, dist = dist, part = part)
                  lambda.new = exp(aux.1$par)
                  nu.new = optim(nu.last, prof.TN, z = z.new, 
                    z2 = z2.new, method = "Brent", lower = -40, 
                    upper = 40)$par
                  theta.new = vari.tn(nu.new)
                  ## ECME: CM-steps on the observed log-likelihood (scale of the
                  ## baseline hazard, then frailty parameter); monotone in the likelihood
                  .ecme.env(observed.llike.0.tn.dist, c("lambda.new", "nu.new"), scale = "lambda.new",
                    frail = c("nu.new"), lower = c(0, -40), upper = c(Inf, 40),
                    env = environment(), post = quote(theta.new <- vari.tn(nu.new)), t = t, delta = delta, ind = cluster, 
                  dist = dist, part = part)
                  dif = max(abs(c(lambda.last, theta.last) - 
                    c(lambda.new, theta.new)))
                  theta.last = theta.new
                  lambda.last = lambda.new
                  nu.last = nu.new
                  z.last = z.new
                  z2.last = z2.new
                  i = i + 1
                }
                theta.last = theta.new = vari.tn(nu.last)
                aux.se = .hessian.sc(observed.llike.0.tn.dist, x0 = c(lambda.last, 
                  nu.last), t = t, delta = delta, ind = cluster, 
                  dist = dist, part = part)
                se = sqrt(diag(.solve.sc(aux.se)))
                llike.obs = -observed.llike.0.tn.dist(c(lambda.last, 
                  nu.last), t = t, delta = delta, ind = cluster, 
                  dist = dist, part = part)
                se[length(se)] = se[length(se)] * abs(dg(nu.last))
                para = c(lambda.new, theta.new)
                names(para) = names(se) = c(paste("lambda", 1:length(part), 
                  sep = ""), "theta")
                if (dist.aux == "exponential") 
                  names(para) = names(se) = c("lambda", "theta")
            }
            if (ncol(x) > 0) {
                cox.aux = survreg(Surv(t, delta) ~ x, dist = "weibull")
                beta.last = -coef(cox.aux)[-1]/cox.aux$scale
                lambda.last = rep(1/mean(t[which(delta==1)]), 
                  length(part))
                ## starting values: piecewise exponential fit without frailty
                lambda.last = .pe.start(t, delta, part, c(x %*% beta.last))
                while (i <= max.iter & dif > prec) {
                  Lambda0.last = H.base(t, lambda = lambda.last, 
                    dist = dist, part = part)
                  b.aux = fail.cluster(Lambda0.last * exp(x %*% 
                    beta.last), cluster) - nu.last * (nu.last + 
                    ratio(nu.last))
                  C0 = C.k(0, r, b.aux, nu.last)
                  C1 = C.k(1, r, b.aux, nu.last)
                  C2 = C.k(2, r, b.aux, nu.last)
                  z.new = exp(C1 - C0)
                  z2.new = exp(C2 - C0)
                  aux.1 = optim(c(beta.last, log(lambda.last)), 
                    observed.llike.tn.dist.Q1, method = "BFGS", 
                    z = z.new, t = t, delta = delta, x = x, ind = ind, 
                    dist = dist, part = part)
                  beta.new = aux.1$par[1:ncol(x)]
                  lambda.new = exp(aux.1$par[ncol(x) + 1:length(part)])
                  nu.new = optim(nu.last, prof.TN, z = z.new, 
                    z2 = z2.new, method = "Brent", lower = -40, 
                    upper = 40)$par
                  theta.new = vari.tn(nu.new)
                  ## ECME: CM-steps on the observed log-likelihood (scale of the
                  ## baseline hazard, then frailty parameter); monotone in the likelihood
                  .ecme.env(observed.llike.tn.dist, c("beta.new", "lambda.new", "nu.new"), scale = "lambda.new",
                    frail = c("nu.new"), lower = c(-Inf, 0, -40), upper = c(Inf, Inf, 40),
                    env = environment(), post = quote(theta.new <- vari.tn(nu.new)), t = t, x = x, delta = delta, 
                  ind = cluster, dist = dist, part = part)
                  dif = max(abs(c(beta.last, lambda.last, theta.last) - 
                    c(beta.new, lambda.new, theta.new)))
                  beta.last = beta.new
                  theta.last = theta.new
                  lambda.last = lambda.new
                  nu.last = nu.new
                  z.last = z.new
                  z2.last = z2.new
                  i = i + 1
                }
                theta.last = theta.new = vari.tn(nu.last)
                aux.se = .hessian.sc(observed.llike.tn.dist, x0 = c(beta.last, 
                  lambda.last, nu.last), t = t, x = x, delta = delta, 
                  ind = cluster, dist = dist, part = part)
                se = sqrt(diag(.solve.sc(aux.se)))
                se[length(se)] = se[length(se)] * abs(dg(nu.last))
                llike.obs = -observed.llike.tn.dist(c(beta.last, 
                  lambda.last, nu.last), t = t, x = x, delta = delta, 
                  ind = cluster, dist = dist, part = part)
                para = c(beta.last, lambda.last, theta.last)
                names(para) = names(se) = c(colnames(x), paste("lambda", 
                  1:length(part), sep = ""), "theta")
                if (dist.aux == "exponential") 
                  names(para) = names(se) = c(colnames(x), "lambda", 
                    "theta")
            }
            object.out <- list(coefficients = para, se = se, 
                z = z.new, z2 = z2.new)
            class(object.out) <- "extrafrail"
            object.out$t <- t
            object.out$delta <- delta
            object.out$id <- cluster
            object.out$x <- x
            object.out$dist <- dist.aux
            object.out$dist.frail <- "TN"
            object.out$tau <- .safe.num(tau.TN(theta.last))
            object.out$logLik <- llike.obs
            if (dist.aux == "pe") 
                object.out$part <- part
        }
        ## Nonparametric baseline. Lambda0 is estimated by the Breslow estimator
        ## (jumps at the observed failure times) with the log of the current
        ## frailty predictions as offset (M1-step via coxph). The reported
        ## log-likelihood is the profile (NPMLE) log-likelihood
        ## l(beta, theta) = sum_i log[(-1)^r_i L^(r_i)(s_i)] + sum delta*x'beta
        ##                 + sum_k d_k log(dLambda0(t_k)),
        ## obtained by replacing Lambda0 by its Breslow estimate. It can be used
        ## to compare frailty distributions fitted with the same nonparametric
        ## baseline (AIC), but it is not comparable with the log-likelihood of
        ## models with a parametric baseline. Standard errors are obtained from
        ## the Hessian of the profile log-likelihood (see .np.profile.hess). For
        ## H0: theta = 0 (boundary of the parameter space) the LRT statistic has
        ## asymptotic null distribution 0.5*chi2(0) + 0.5*chi2(1). The algorithm is
        ## an ECME: after the coxph step, the scale of the Breslow estimator and
        ## the frailty parameter(s) are updated by maximizing this profile
        ## log-likelihood (see .ecme.np.env).
        if (dist == "np") {
            observed.llike.0.tn <- function(eta, t, delta, ind, 
                cox.aux, pc = FALSE) {
                nu = eta
                Lambda0 = cumhazard.basal(t, cox.aux)
                r = fail.cluster(delta, ind)
                b = fail.cluster(Lambda0, ind)
                P1 = .lM.tn(b, nu, r)
                if (pc) return(P1)
                -sum(P1)
            }
            observed.llike.tn <- function(eta, t, delta, x, ind, 
                cox.aux, pc = FALSE) {
                nu = eta[length(eta)]
                beta = eta[-length(eta)]
                Lambda0 = cumhazard.basal(t, cox.aux)
                r = fail.cluster(delta, ind)
                b = fail.cluster(Lambda0 * exp(x %*% beta), ind)
                P1 = .lM.tn(b, nu, r)
                P2 = delta * x %*% beta
                if (pc) return(P1)
                -(sum(P1) + sum(P2))
            }
            cumhazard.basal <- function(t, coxph.object) .breslow(t, 
                delta, coxph.object$lp.full)
            m = length(t)
            nu.last = 2
            theta.last = vari.tn(nu.last)
            z.last = rep(1, m)
            z2.last = rep(1, m)
            r = fail.cluster(delta, cluster)
            dif = 10
            i = 1
            if (ncol(x) == 0) {
                while (i <= max.iter & dif > prec) {
                  cox.aux = coxph(Surv(t, delta) ~ offset(log(z.last[cluster])))
                  cox.aux$lp.full = log(z.last[cluster])
                  ## ECME: CM-steps on the observed (profile) log-likelihood: scale of
                  ## the Breslow estimator, then frailty parameter(s)
                  .ecme.np.env(observed.llike.0.tn, beta = FALSE, frail = c("nu.last"),
                    lower = c(-40), upper = c(40), env = environment(),
                    post = quote(theta.last <- vari.tn(nu.last)), t = t, delta = delta, ind = cluster)
                  Lambda0.new = cumhazard.basal(t, cox.aux)
                  b.aux = fail.cluster(Lambda0.new, cluster) - 
                    nu.last * (nu.last + ratio(nu.last))
                  C0 = C.k(0, r, b.aux, nu.last)
                  C1 = C.k(1, r, b.aux, nu.last)
                  C2 = C.k(2, r, b.aux, nu.last)
                  z.new = exp(C1 - C0)
                  z2.new = exp(C2 - C0)
                  nu.new = optim(nu.last, prof.TN, z = z.new, 
                    z2 = z2.new, method = "Brent", lower = -40, 
                    upper = 40)$par
                  theta.new = vari.tn(nu.new)
                  ## the frailty parameter(s) of this iteration are the ECME ones
                  nu.new = nu.last
                  theta.new = vari.tn(nu.new)
                  dif = max(abs(theta.last - theta.new))
                  dif = max(dif, .ecme.dif)
                  theta.last = theta.new
                  nu.last = nu.new
                  z.last = z.new
                  z2.last = z2.new
                  i = i + 1
                }
                aux.se = .np.profile.hess(observed.llike.0.tn, x0 = c(nu.last), nb = 0, env = environment(), 
                  t = t, delta = delta, ind = cluster)
                llike.obs = -observed.llike.0.tn(c(nu.last), 
                  t = t, delta = delta, ind = cluster, cox.aux = cox.aux) + 
                  .breslow.jump.ll(t, delta, cox.aux$lp.full)
                se = sqrt(diag(.solve.sc(aux.se)))
                se[length(se)] = se[length(se)] * abs(dg(nu.last))
                para = c(theta.new)
                names(para) = names(se) = c("theta")
            }
            if (ncol(x) > 0) {
                cox.aux = coxph(Surv(t, delta) ~ x)
                beta.last = coef(cox.aux)
                while (i <= max.iter & dif > prec) {
                  cox.aux = coxph(Surv(t, delta) ~ x + offset(log(z.last[cluster])))
                  cox.aux$lp.full = c(x %*% coef(cox.aux)) + log(z.last[cluster])
                  beta.new = coef(cox.aux)
                  ## ECME: CM-steps on the observed (profile) log-likelihood: scale of
                  ## the Breslow estimator, then frailty parameter(s)
                  .ecme.np.env(observed.llike.tn, beta = TRUE, frail = c("nu.last"),
                    lower = c(-40), upper = c(40), env = environment(),
                    post = quote(theta.last <- vari.tn(nu.last)), t = t, delta = delta, x = x, ind = cluster)
                  Lambda0.new = cumhazard.basal(t, cox.aux)
                  b.aux = fail.cluster(Lambda0.new * exp(x %*% 
                    beta.new), cluster) - nu.last * (nu.last + 
                    ratio(nu.last))
                  C0 = C.k(0, r, b.aux, nu.last)
                  C1 = C.k(1, r, b.aux, nu.last)
                  C2 = C.k(2, r, b.aux, nu.last)
                  z.new = exp(C1 - C0)
                  z2.new = exp(C2 - C0)
                  nu.new = optim(nu.last, prof.TN, z = z.new, 
                    z2 = z2.new, method = "Brent", lower = -40, 
                    upper = 40)$par
                  theta.new = vari.tn(nu.new)
                  ## the frailty parameter(s) of this iteration are the ECME ones
                  nu.new = nu.last
                  theta.new = vari.tn(nu.new)
                  dif = max(abs(c(beta.last, theta.last) - c(beta.new, 
                    theta.new)))
                  dif = max(dif, .ecme.dif)
                  beta.last = beta.new
                  theta.last = theta.new
                  nu.last = nu.new
                  z.last = z.new
                  z2.last = z2.new
                  i = i + 1
                }
                aux.se = .np.profile.hess(observed.llike.tn, x0 = c(beta.last, 
                  nu.last), nb = ncol(x), env = environment(), t = t, delta = delta, x = x, ind = cluster)
                llike.obs = -observed.llike.tn(c(beta.last, 
                  nu.last), t = t, delta = delta, x = x, ind = cluster, 
                  cox.aux = cox.aux) + 
                  .breslow.jump.ll(t, delta, cox.aux$lp.full)
                se = sqrt(diag(.solve.sc(aux.se)))
                se[length(se)] = se[length(se)] * abs(dg(nu.last))
                para = c(beta.new, theta.new)
                names(para) = names(se) = c(colnames(x), "theta")
            }
            bb = list(time = sort(unique(t)))
            bb$hazard = .breslow(t, delta, cox.aux$lp.full, at = bb$time)
            Lambda0 = cbind(bb$time, bb$hazard)
            colnames(Lambda0) = c("time", "hazard")
            object.out <- list(coefficients = para, se = se, 
                z = z.new, z2 = z2.new)
            class(object.out) <- "extrafrail"
            object.out$t <- t
            object.out$delta <- delta
            object.out$id <- cluster
            object.out$Lambda0 <- Lambda0
            object.out$logLik <- llike.obs
            object.out$x <- x
            object.out$dist <- dist
            object.out$dist.frail <- "TN"
            object.out$tau <- .safe.num(tau.TN(theta.last))
        }
        object.out$vcov <- .vcov.ef(aux.se, function(q) vari.tn(q), 1, names(object.out$coefficients), object.out$se)
        object.out$iter <- i - 1
        object.out$converged <- (dif <= prec)
        object.out
    }
frailtyMIG <- function(formula, data, dist = "np", prec = 1e-04, 
        max.iter = 1000, part = NULL) {
	Var_U <- function(m) {(m-1)*(m+1)*(m^2-m-1)/m^2}
        prof.MIG <- function(m, u1, y, a.0, a.1, b, p, nu.aux) {            
		kappa = (1-nu.aux)*m^(-2)*sqrt(b)*besselK(sqrt(a.0*b), nu=p+1, expon.scaled = TRUE)/(sqrt(a.0)*besselK(sqrt(a.0*b), nu=p, expon.scaled = TRUE))+nu.aux*(m+1)^(-2)*sqrt(b)*besselK(sqrt(a.1*b), nu=p+1, expon.scaled = TRUE)/(sqrt(a.1)*besselK(sqrt(a.1*b), nu=p, expon.scaled = TRUE))
		kappa1 = (m+1)^(-1)*nu.aux+m^(-1)*(1-nu.aux)
            ll = log(m)-0.5*log1p(-m)-0.5*(m^2/(1-m))*(u1+kappa-2*kappa1)+
			y*log1p(-m)+(1-y)*log(m)
            -sum(ll)
        }
        fail.cluster <- function(delta, indice) as.vector(rowsum(as.vector(delta), 
            indice, reorder = TRUE))
        tau.MIG <- function(m) {
            aux.int <- function(x, m) {
		a1<-(m/(1-m))*(1-sqrt(1+2*(1-m)*x))
		a2<-(m^2/(1-m^2))*(1-sqrt(1+2*(1+m)^2*(1-m)*x/m^2))
                L.z <- m*exp(a1)+(1-m)*exp(a2)
			p1<-m^2*(exp(a1)*(1-m)*(1+2*(1-m)*x)^(-3/2)+(1+2*(1-m)*x)^(-1)*m*exp(a1))
			p2<-(1-m^2)*(exp(a2)*(1+m)^2*(1-m)*m^(-2)*(1+2*(1+m)^2*(1-m)*x/m^2)^(-3/2)+(1+2*(1+m)^2*(1-m)*x/m^2)^(-1)*exp(a2)*(1+m))
                L2.z <- p1+p2
                x * L.z * L2.z
            }
            4 * integrate(aux.int, lower = 0, upper = Inf, m=m)$value - 1
        }
        if (dist == "weibull" || dist == "gompertz" || dist == "loglogistic") {
            observed.llike.0.mig.dist <- function(eta, t, delta, 
                ind, part = NULL) {
                rho = eta[1]
                lambda = eta[2]
                m = eta[3]
                Lambda0 = H.base(t, lambda, rho, dist)
                log.lambda0 = h.base(t, lambda, rho, dist)
		    r = fail.cluster(delta, ind)
		    A = fail.cluster(Lambda0, cluster)
		    a.0=2*A+1/(1-m)
		    a.1=2*A+m^2/((m+1)^2*(1-m))
		    b=m^2/(1-m)
		    p=r-1/2
		    aux1=log(m)+m/(1-m)+log(2)+.lbK(sqrt(a.0*b),p)-(p/2)*(log(a.0)-log(b))
		    aux2=log(1-m)+m^2/(1-m^2)+log(2)+.lbK(sqrt(a.1*b),p)-(p/2)*(log(a.1)-log(b))
		    P1 = log(m)-0.5*(log(2*pi)+log1p(-m))+.lse(aux1,aux2)
                P2 = delta * log.lambda0
                -(sum(P1) + sum(P2))
            }
            observed.llike.mig.dist <- function(eta, t, delta, 
                x, ind, part = NULL) {
                beta = eta[1:ncol(x)]
                rho = eta[ncol(x) + 1]
                lambda = eta[ncol(x) + 2]
                m = eta[ncol(x) + 3]
                Lambda0 = H.base(t, lambda, rho, dist)
                log.lambda0 = h.base(t, lambda, rho, dist)
		    r = fail.cluster(delta, ind)
		    A = fail.cluster(Lambda0*exp(x %*% beta), cluster)
		    a.0=2*A+1/(1-m)
		    a.1=2*A+m^2/((m+1)^2*(1-m))
		    b=m^2/(1-m)
		    p=r-1/2
		    aux1=log(m)+m/(1-m)+log(2)+.lbK(sqrt(a.0*b),p)-(p/2)*(log(a.0)-log(b))
		    aux2=log(1-m)+m^2/(1-m^2)+log(2)+.lbK(sqrt(a.1*b),p)-(p/2)*(log(a.1)-log(b))
		    P1 = log(m)-0.5*(log(2*pi)+log1p(-m))+.lse(aux1,aux2)
                P2 = delta * x %*% beta + delta * log.lambda0
                -(sum(P1) + sum(P2))
            }
            observed.llike.mig.dist.Q1.0 <- function(eta, 
                z, t, delta, x, ind, dist, part = NULL) {
                rho = exp(eta[1])
                lambda = exp(eta[2])
                Lambda0 = H.base(t, lambda, rho, dist)
                log.lambda0 = h.base(t, lambda, rho, dist)
                P1 = delta * log.lambda0 - z[ind] * Lambda0
                -sum(P1)
            }
            observed.llike.mig.dist.Q1 <- function(eta, 
                z, t, delta, x, ind, dist, part = NULL) {
                beta = eta[1:ncol(x)]
                rho = exp(eta[ncol(x) + 1])
                lambda = exp(eta[ncol(x) + 2])
                Lambda0 = H.base(t, lambda, rho, dist)
                log.lambda0 = h.base(t, lambda, rho, dist)
                P1 = delta * x %*% beta + delta * log.lambda0 - 
                  z[ind] * Lambda0 * exp(x %*% beta)
                -sum(P1)
            }
            mm = length(t)
            m.last = 0.75
            u.last = rep(1, mm)
            u1.last = rep(1, mm)
            y.last = rep(0.5, mm)
            dif = 10
            i = 1
            rho.last = 1
            lambda.last = 1
            if (ncol(x) == 0) {
                ## starting values: Weibull fit without frailty
                sr.aux = survreg(Surv(t, delta) ~ 1, dist = "weibull")
                rho.last = unname(1/sr.aux$scale)
                lambda.last = unname(exp(-coef(sr.aux)[1]/sr.aux$scale))
                if (dist == "gompertz") { gs <- .gomp.start(t, delta, NULL, cluster); rho.last <- gs$rho; lambda.last <- gs$lambda }
                if (dist == "loglogistic") { gs <- .llog.start(t, delta, NULL, cluster); rho.last <- gs$rho; lambda.last <- gs$lambda }
                while (i <= max.iter & dif > prec) {
                  Lambda0.last = H.base(t, lambda.last, rho.last, 
                    dist)
			r = fail.cluster(delta, ind)
			A = fail.cluster(Lambda0.last, cluster)
			a.0=2*A+1/(1-m.last)
			a.1=2*A+m.last^2/((m.last+1)^2*(1-m.last))
			b=m.last^2/(1-m.last)
			p=r-1/2
                  xi0.aux = log(m.last)+.lbK(sqrt(a.0*b), p)-(p/2)*log(a.0)+m.last/(1-m.last)
                  xi1.aux = log(1-m.last)+.lbK(sqrt(a.1*b), p)-(p/2)*log(a.1)+m.last^2/((m.last+1)*(1-m.last))
                  nu.aux = plogis(xi1.aux - xi0.aux)
                  y.new = nu.aux
                  u.new = (1-nu.aux)*sqrt(b)*besselK(sqrt(a.0*b), nu=p+1, expon.scaled = TRUE)/(sqrt(a.0)*besselK(sqrt(a.0*b), nu=p, expon.scaled = TRUE))+nu.aux*sqrt(b)*besselK(sqrt(a.1*b), nu=p+1, expon.scaled = TRUE)/(sqrt(a.1)*besselK(sqrt(a.1*b), nu=p, expon.scaled = TRUE))
                  u1.new = (1-nu.aux)*sqrt(a.0)*besselK(sqrt(a.0*b), nu=p+1, expon.scaled = TRUE)/(sqrt(b)*besselK(sqrt(a.0*b), nu=p, expon.scaled = TRUE))+nu.aux*sqrt(a.1)*besselK(sqrt(a.1*b), nu=p+1, expon.scaled = TRUE)/(sqrt(b)*besselK(sqrt(a.1*b), nu=p, expon.scaled = TRUE))-2*p/b
                  aux.1 = optim(c(log(rho.last), log(lambda.last)), 
                    observed.llike.mig.dist.Q1.0, method = "BFGS", 
                    z = u.new, t = t, delta = delta, 
                    x = x, ind = ind, dist = dist)
                  rho.new = exp(aux.1$par[1])
                  lambda.new = exp(aux.1$par[2])
                  m.new = optimize(prof.MIG, c(0.0001,0.9999), 
			u1 = u1.new, y = y.new, a.0=a.0, a.1=a.1, b=b, p=p, nu.aux=nu.aux)$minimum
                  ## ECME: CM-steps on the observed log-likelihood (scale of the
                  ## baseline hazard, then frailty parameter); monotone in the likelihood
                  .ecme.env(observed.llike.0.mig.dist, c("rho.new", "lambda.new", "m.new"), scale = "lambda.new",
                    frail = c("m.new"), lower = c(0, 0, 1e-04), upper = c(Inf, Inf, 0.9999),
                    env = environment(), post = NULL, t = t, delta = delta, 
                  ind = cluster)
                  dif = max(abs(c(rho.last, lambda.last, m.last) - 
                    c(rho.new, lambda.new, m.new)))
                  dif = max(dif, abs(Var_U(m.last) - Var_U(m.new)))
                  m.last = m.new
                  rho.last = rho.new
                  lambda.last = lambda.new
                  y.last = y.new
			u.last = u.new
			u1.last = u1.new
                  i = i + 1
                }
                aux.se = .hessian.sc(observed.llike.0.mig.dist, x0 = c(rho.last, 
                  lambda.last, m.last), t = t, delta = delta, 
                  ind = cluster)
                se = sqrt(diag(.solve.sc(aux.se)))
                llike.obs = -observed.llike.0.mig.dist(c(rho.last, 
                  lambda.last, m.last), t = t, delta = delta, 
                  ind = cluster)
                para = c(rho.new, lambda.new, Var_U(m.new))
			se[length(se)] = se[length(se)]*abs((2*m.new^4-m.new^3-m.new-2)/m.new^3)
                names(para) = names(se) = c("rho", "lambda", 
                  "theta")
            }
            if (ncol(x) > 0) {
                cox.aux = survreg(Surv(t, delta) ~ x, dist = "weibull")
                beta.last = -coef(cox.aux)[-1]/cox.aux$scale
                lambda.last = exp(-coef(cox.aux)[1]/cox.aux$scale)
                rho.last = 1/cox.aux$scale
                if (dist == "gompertz") { gs <- .gomp.start(t, delta, x, cluster); beta.last <- gs$beta; rho.last <- gs$rho; lambda.last <- gs$lambda }
                if (dist == "loglogistic") { gs <- .llog.start(t, delta, x, cluster); beta.last <- gs$beta; rho.last <- gs$rho; lambda.last <- gs$lambda }
                while (i <= max.iter & dif > prec) {
                  Lambda0.last = H.base(t, lambda.last, rho.last, 
                    dist)
			r = fail.cluster(delta, ind)
			A = fail.cluster(Lambda0.last*exp(x %*% beta.last), cluster)
			a.0=2*A+1/(1-m.last)
			a.1=2*A+m.last^2/((m.last+1)^2*(1-m.last))
			b=m.last^2/(1-m.last)
			p=r-1/2
                  xi0.aux = log(m.last)+.lbK(sqrt(a.0*b), p)-(p/2)*log(a.0)+m.last/(1-m.last)
                  xi1.aux = log(1-m.last)+.lbK(sqrt(a.1*b), p)-(p/2)*log(a.1)+m.last^2/((m.last+1)*(1-m.last))
                  nu.aux = plogis(xi1.aux - xi0.aux)
                  y.new = nu.aux
                  u.new = (1-nu.aux)*sqrt(b)*besselK(sqrt(a.0*b), nu=p+1, expon.scaled = TRUE)/(sqrt(a.0)*besselK(sqrt(a.0*b), nu=p, expon.scaled = TRUE))+nu.aux*sqrt(b)*besselK(sqrt(a.1*b), nu=p+1, expon.scaled = TRUE)/(sqrt(a.1)*besselK(sqrt(a.1*b), nu=p, expon.scaled = TRUE))
                  u1.new = (1-nu.aux)*sqrt(a.0)*besselK(sqrt(a.0*b), nu=p+1, expon.scaled = TRUE)/(sqrt(b)*besselK(sqrt(a.0*b), nu=p, expon.scaled = TRUE))+nu.aux*sqrt(a.1)*besselK(sqrt(a.1*b), nu=p+1, expon.scaled = TRUE)/(sqrt(b)*besselK(sqrt(a.1*b), nu=p, expon.scaled = TRUE))-2*p/b
                  aux.1 = optim(c(beta.last, log(rho.last), log(lambda.last)), 
                    observed.llike.mig.dist.Q1, method = "BFGS",
                    z = u.new, t = t, delta = delta, 
                    x = x, ind = ind, dist = dist)
                  beta.new = aux.1$par[1:ncol(x)]
                  rho.new = exp(aux.1$par[ncol(x) + 1])
                  lambda.new = exp(aux.1$par[ncol(x) + 2])
                  m.new = optimize(prof.MIG, c(0.0001,0.9999), 
			u1 = u1.new, y = y.new, a.0=a.0, a.1=a.1, b=b, p=p, nu.aux=nu.aux)$minimum
                  ## ECME: CM-steps on the observed log-likelihood (scale of the
                  ## baseline hazard, then frailty parameter); monotone in the likelihood
                  .ecme.env(observed.llike.mig.dist, c("beta.new", "rho.new", "lambda.new", "m.new"), scale = "lambda.new",
                    frail = c("m.new"), lower = c(-Inf, 0, 0, 1e-04), upper = c(Inf, Inf, Inf, 0.9999),
                    env = environment(), post = NULL, t = t, 
                  x = x, delta = delta, ind = cluster)
                  dif = max(abs(c(beta.last, rho.last, lambda.last, 
                    m.last) - c(beta.new, rho.new, lambda.new, 
                    m.new)))
                  beta.last = beta.new
                  dif = max(dif, abs(Var_U(m.last) - Var_U(m.new)))
                  m.last = m.new
                  rho.last = rho.new
                  lambda.last = lambda.new
                  y.last = y.new
			u.last = u.new
			u1.last = u1.new
                  i = i + 1
                }
                aux.se = .hessian.sc(observed.llike.mig.dist, x0 = c(beta.last, 
                  rho.last, lambda.last, m.last), t = t, 
                  x = x, delta = delta, ind = cluster)
                se = sqrt(diag(.solve.sc(aux.se)))
			se[length(se)] = se[length(se)]*abs((2*m.new^4-m.new^3-m.new-2)/m.new^3)
                llike.obs = -observed.llike.mig.dist(c(beta.last, 
                  rho.last, lambda.last, m.last), t = t, 
                  x = x, delta = delta, ind = cluster)
                para = c(beta.new, rho.new, lambda.new, Var_U(m.new))
                names(para) = names(se) = c(colnames(x), "rho", 
                  "lambda", "theta")
            }
            object.out <- list(coefficients = para, se = se, 
                z = u.new)
            class(object.out) <- "extrafrail"
            object.out$t <- t
            object.out$delta <- delta
            object.out$id <- cluster
            object.out$x <- x
            object.out$dist <- dist
            object.out$dist.frail <- "MIG"
            object.out$tau <- .safe.num(tau.MIG(m.last))
            object.out$logLik <- llike.obs
        }
        if (dist == "pe" | dist == "exponential") {
            dist.aux = "pe"
            if (dist == "exponential") {
                dist = "pe"
                part = 0
                dist.aux = "exponential"
            }
            observed.llike.0.mig.dist <- function(eta, t, delta, 
                ind, part = NULL) {
                lambda = eta[1:length(part)]
                m = eta[length(part) + 1]
                Lambda0 = H.base(t, lambda = lambda, dist = dist, 
                  part = part)
                log.lambda0 = h.base(t, lambda = lambda, dist = dist, 
                  part = part)
		    r = fail.cluster(delta, ind)
		    A = fail.cluster(Lambda0, cluster)
		    a.0=2*A+1/(1-m)
		    a.1=2*A+m^2/((m+1)^2*(1-m))
		    b=m^2/(1-m)
		    p=r-1/2
		    aux1=log(m)+m/(1-m)+log(2)+.lbK(sqrt(a.0*b),p)-(p/2)*(log(a.0)-log(b))
		    aux2=log(1-m)+m^2/(1-m^2)+log(2)+.lbK(sqrt(a.1*b),p)-(p/2)*(log(a.1)-log(b))
		    P1 = log(m)-0.5*(log(2*pi)+log1p(-m))+.lse(aux1,aux2)
                P2 = delta * log.lambda0
                -(sum(P1) + sum(P2))
            }
            observed.llike.mig.dist <- function(eta, t, delta, 
                x, ind, part = NULL) {
                beta = eta[1:ncol(x)]
                lambda = eta[ncol(x) + 1:length(part)]
                m = eta[ncol(x) + length(part) + 1]
                Lambda0 = H.base(t, lambda = lambda, dist = dist, 
                  part = part)
                log.lambda0 = h.base(t, lambda = lambda, dist = dist, 
                  part = part)
		    r = fail.cluster(delta, ind)
		    A = fail.cluster(Lambda0*exp(x %*% beta), cluster)
		    a.0=2*A+1/(1-m)
		    a.1=2*A+m^2/((m+1)^2*(1-m))
		    b=m^2/(1-m)
		    p=r-1/2
		    aux1=log(m)+m/(1-m)+log(2)+.lbK(sqrt(a.0*b),p)-(p/2)*(log(a.0)-log(b))
		    aux2=log(1-m)+m^2/(1-m^2)+log(2)+.lbK(sqrt(a.1*b),p)-(p/2)*(log(a.1)-log(b))
		    P1 = log(m)-0.5*(log(2*pi)+log1p(-m))+.lse(aux1,aux2)
                P2 = delta * x %*% beta + delta * log.lambda0
                -(sum(P1) + sum(P2))
            }
            observed.llike.mig.dist.Q1.0 <- function(eta, 
                z, t, delta, x, ind, dist, part = NULL) {
                lambda = exp(eta[1:length(part)])
                Lambda0 = H.base(t, lambda = lambda, dist = dist, 
                  part = part)
                log.lambda0 = h.base(t, lambda = lambda, dist = dist, 
                  part = part)
                P1 = delta * log.lambda0 - z[ind] * Lambda0
                -sum(P1)
            }
            observed.llike.mig.dist.Q1 <- function(eta, 
                z, t, delta, x, ind, dist, part = NULL) {
                beta = eta[1:ncol(x)]
                lambda = exp(eta[ncol(x) + 1:length(part)])
                Lambda0 = H.base(t, lambda = lambda, dist = dist, 
                  part = part)
                log.lambda0 = h.base(t, lambda = lambda, dist = dist, 
                  part = part)
                P1 = delta * x %*% beta + delta * log.lambda0 - 
                  z[ind] * Lambda0 * exp(x %*% beta)
                -sum(P1)
            }
            mm = length(t)
            m.last = 0.75
            u.last = rep(1, mm)
            u1.last = rep(1, mm)
            y.last = rep(0.5, mm)
            dif = 10
            i = 1
                lambda.last = rep(1/mean(t[which(delta==1)]), 
                  length(part))
            if (ncol(x) == 0) {
                ## starting values: piecewise exponential fit without frailty
                lambda.last = .pe.start(t, delta, part, 0)
                while (i <= max.iter & dif > prec) {
                  Lambda0.last = H.base(t, lambda = lambda.last, 
                    dist = dist, part = part)
			r = fail.cluster(delta, ind)
			A = fail.cluster(Lambda0.last, cluster)
			a.0=2*A+1/(1-m.last)
			a.1=2*A+m.last^2/((m.last+1)^2*(1-m.last))
			b=m.last^2/(1-m.last)
			p=r-1/2
                  xi0.aux = log(m.last)+.lbK(sqrt(a.0*b), p)-(p/2)*log(a.0)+m.last/(1-m.last)
                  xi1.aux = log(1-m.last)+.lbK(sqrt(a.1*b), p)-(p/2)*log(a.1)+m.last^2/((m.last+1)*(1-m.last))
                  nu.aux = plogis(xi1.aux - xi0.aux)
                  y.new = nu.aux
                  u.new = (1-nu.aux)*sqrt(b)*besselK(sqrt(a.0*b), nu=p+1, expon.scaled = TRUE)/(sqrt(a.0)*besselK(sqrt(a.0*b), nu=p, expon.scaled = TRUE))+nu.aux*sqrt(b)*besselK(sqrt(a.1*b), nu=p+1, expon.scaled = TRUE)/(sqrt(a.1)*besselK(sqrt(a.1*b), nu=p, expon.scaled = TRUE))
                  u1.new = (1-nu.aux)*sqrt(a.0)*besselK(sqrt(a.0*b), nu=p+1, expon.scaled = TRUE)/(sqrt(b)*besselK(sqrt(a.0*b), nu=p, expon.scaled = TRUE))+nu.aux*sqrt(a.1)*besselK(sqrt(a.1*b), nu=p+1, expon.scaled = TRUE)/(sqrt(b)*besselK(sqrt(a.1*b), nu=p, expon.scaled = TRUE))-2*p/b
                  aux.1 = optim(c(log(lambda.last)), 
                    observed.llike.mig.dist.Q1.0, method = "BFGS", 
                    z = u.new, t = t, delta = delta, 
                    x = x, ind = ind, dist = dist, part=part)
			lambda.new = exp(aux.1$par)
                  m.new = optimize(prof.MIG, c(0.0001,0.9999), 
			u1 = u1.new, y = y.new, a.0=a.0, a.1=a.1, b=b, p=p, nu.aux=nu.aux)$minimum
                  ## ECME: CM-steps on the observed log-likelihood (scale of the
                  ## baseline hazard, then frailty parameter); monotone in the likelihood
                  .ecme.env(observed.llike.0.mig.dist, c("lambda.new", "m.new"), scale = "lambda.new",
                    frail = c("m.new"), lower = c(0, 1e-04), upper = c(Inf, 0.9999),
                    env = environment(), post = NULL, t = t, delta = delta, ind = cluster, 
                  part = part)
                  dif = max(abs(c(lambda.last, m.last) - 
                    c(lambda.new, m.new)))
                  dif = max(dif, abs(Var_U(m.last) - Var_U(m.new)))
                  m.last = m.new
                  lambda.last = lambda.new
                  y.last = y.new
			u.last = u.new
			u1.last = u1.new
                  i = i + 1
                }
                aux.se = .hessian.sc(observed.llike.0.mig.dist, x0 = c(lambda.last, 
                  m.last), t = t, delta = delta, ind = cluster, 
                  part = part)
                se = sqrt(diag(.solve.sc(aux.se)))
			se[length(se)] = se[length(se)]*abs((2*m.new^4-m.new^3-m.new-2)/m.new^3)
                 llike.obs = -observed.llike.0.mig.dist(c(lambda.last, 
                  m.last), t = t, delta = delta, ind = cluster, 
                  part = part)
                para = c(lambda.new, Var_U(m.new))
                names(para) = names(se) = c(paste("lambda", 1:length(part), 
                  sep = ""), "theta")
               if (dist.aux == "exponential") 
                  names(para) = names(se) = c("lambda", "theta")
            }
            if (ncol(x) > 0) {
                cox.aux = survreg(Surv(t, delta) ~ x, dist = "weibull")
                beta.last = -coef(cox.aux)[-1]/cox.aux$scale
                lambda.last = rep(1/mean(t[which(delta==1)]), 
                  length(part))
                ## starting values: piecewise exponential fit without frailty
                lambda.last = .pe.start(t, delta, part, c(x %*% beta.last))
                while (i <= max.iter & dif > prec) {
                  Lambda0.last = H.base(t, lambda = lambda.last, 
                    dist = dist, part = part)
			r = fail.cluster(delta, ind)
			A = fail.cluster(Lambda0.last*exp(x %*% beta.last), cluster)
			a.0=2*A+1/(1-m.last)
			a.1=2*A+m.last^2/((m.last+1)^2*(1-m.last))
			b=m.last^2/(1-m.last)
			p=r-1/2
                  xi0.aux = log(m.last)+.lbK(sqrt(a.0*b), p)-(p/2)*log(a.0)+m.last/(1-m.last)
                  xi1.aux = log(1-m.last)+.lbK(sqrt(a.1*b), p)-(p/2)*log(a.1)+m.last^2/((m.last+1)*(1-m.last))
                  nu.aux = plogis(xi1.aux - xi0.aux)
                  y.new = nu.aux
                  u.new = (1-nu.aux)*sqrt(b)*besselK(sqrt(a.0*b), nu=p+1, expon.scaled = TRUE)/(sqrt(a.0)*besselK(sqrt(a.0*b), nu=p, expon.scaled = TRUE))+nu.aux*sqrt(b)*besselK(sqrt(a.1*b), nu=p+1, expon.scaled = TRUE)/(sqrt(a.1)*besselK(sqrt(a.1*b), nu=p, expon.scaled = TRUE))
                  u1.new = (1-nu.aux)*sqrt(a.0)*besselK(sqrt(a.0*b), nu=p+1, expon.scaled = TRUE)/(sqrt(b)*besselK(sqrt(a.0*b), nu=p, expon.scaled = TRUE))+nu.aux*sqrt(a.1)*besselK(sqrt(a.1*b), nu=p+1, expon.scaled = TRUE)/(sqrt(b)*besselK(sqrt(a.1*b), nu=p, expon.scaled = TRUE))-2*p/b
                  aux.1 = optim(c(beta.last, log(lambda.last)), 
                    observed.llike.mig.dist.Q1, method = "BFGS",
                    z = u.new, t = t, delta = delta, 
                    x = x, ind = ind, dist = dist, part=part)
			beta.new = aux.1$par[1:ncol(x)]
                  lambda.new = exp(aux.1$par[ncol(x) + 1:length(part)])
                  m.new = optimize(prof.MIG, c(0.0001,0.9999), 
			u1 = u1.new, y = y.new, a.0=a.0, a.1=a.1, b=b, p=p, nu.aux=nu.aux)$minimum
                  ## ECME: CM-steps on the observed log-likelihood (scale of the
                  ## baseline hazard, then frailty parameter); monotone in the likelihood
                  .ecme.env(observed.llike.mig.dist, c("beta.new", "lambda.new", "m.new"), scale = "lambda.new",
                    frail = c("m.new"), lower = c(-Inf, 0, 1e-04), upper = c(Inf, Inf, 0.9999),
                    env = environment(), post = NULL, t = t, x = x, delta = delta, 
                  ind = cluster, part = part)
                  dif = max(abs(c(beta.last, lambda.last, 
                    m.last) - c(beta.new, lambda.new, 
                    m.new)))
                  beta.last = beta.new
                  dif = max(dif, abs(Var_U(m.last) - Var_U(m.new)))
                  m.last = m.new
                  lambda.last = lambda.new
                  y.last = y.new
			u.last = u.new
			u1.last = u1.new
                  i = i + 1
                }
                aux.se = .hessian.sc(observed.llike.mig.dist, x0 = c(beta.last, 
                  lambda.last, m.last), t = t, x = x, delta = delta, 
                  ind = cluster, part = part)
                se = sqrt(diag(.solve.sc(aux.se)))
			se[length(se)] = se[length(se)]*abs((2*m.new^4-m.new^3-m.new-2)/m.new^3)
                llike.obs = -observed.llike.mig.dist(c(beta.last, 
                  lambda.last, m.last), t = t, x = x, delta = delta, 
                  ind = cluster, part = part)
                para = c(beta.last, lambda.last, Var_U(m.last))
                names(para) = names(se) = c(colnames(x), paste("lambda", 
                  1:length(part), sep = ""), "theta")
                if (dist.aux == "exponential") 
                  names(para) = names(se) = c(colnames(x), "lambda", 
                    "theta")
            }
            object.out <- list(coefficients = para, se = se, 
                z = u.new)
            class(object.out) <- "extrafrail"
            object.out$t <- t
            object.out$delta <- delta
            object.out$id <- cluster
            object.out$x <- x
            object.out$dist <- dist.aux
            object.out$dist.frail <- "MIG"
            object.out$tau <- .safe.num(tau.MIG(m.last))
            object.out$logLik <- llike.obs
            if (dist.aux == "pe") 
                object.out$part <- part
        }
        ## Nonparametric baseline. Lambda0 is estimated by the Breslow estimator
        ## (jumps at the observed failure times) with the log of the current
        ## frailty predictions as offset (M1-step via coxph). The reported
        ## log-likelihood is the profile (NPMLE) log-likelihood
        ## l(beta, theta) = sum_i log[(-1)^r_i L^(r_i)(s_i)] + sum delta*x'beta
        ##                 + sum_k d_k log(dLambda0(t_k)),
        ## obtained by replacing Lambda0 by its Breslow estimate. It can be used
        ## to compare frailty distributions fitted with the same nonparametric
        ## baseline (AIC), but it is not comparable with the log-likelihood of
        ## models with a parametric baseline. Standard errors are obtained from
        ## the Hessian of the profile log-likelihood (see .np.profile.hess). For
        ## H0: theta = 0 (boundary of the parameter space) the LRT statistic has
        ## asymptotic null distribution 0.5*chi2(0) + 0.5*chi2(1). The algorithm is
        ## an ECME: after the coxph step, the scale of the Breslow estimator and
        ## the frailty parameter(s) are updated by maximizing this profile
        ## log-likelihood (see .ecme.np.env).
        if (dist == "np") {
            observed.llike.0.mig <- function(eta, t, delta, ind, 
                cox.aux, pc = FALSE) {
                m = eta
                Lambda0 = cumhazard.basal(t, cox.aux)
		    r = fail.cluster(delta, ind)
		    A = fail.cluster(Lambda0, cluster)
		    a.0=2*A+1/(1-m)
		    a.1=2*A+m^2/((m+1)^2*(1-m))
		    b=m^2/(1-m)
		    p=r-1/2
		    aux1=log(m)+m/(1-m)+log(2)+.lbK(sqrt(a.0*b),p)-(p/2)*(log(a.0)-log(b))
		    aux2=log(1-m)+m^2/(1-m^2)+log(2)+.lbK(sqrt(a.1*b),p)-(p/2)*(log(a.1)-log(b))
		    P1 = log(m)-0.5*(log(2*pi)+log1p(-m))+.lse(aux1,aux2)
                if (pc) return(P1)
                -sum(P1)
            }
            observed.llike.mig <- function(eta, t, delta, x, ind, 
                cox.aux, pc = FALSE) {
                m = eta[length(eta)]
                beta = eta[-length(eta)]
                Lambda0 = cumhazard.basal(t, cox.aux)
		    r = fail.cluster(delta, ind)
		    A = fail.cluster(Lambda0*exp(x %*% beta), cluster)
		    a.0=2*A+1/(1-m)
		    a.1=2*A+m^2/((m+1)^2*(1-m))
		    b=m^2/(1-m)
		    p=r-1/2
		    aux1=log(m)+m/(1-m)+log(2)+.lbK(sqrt(a.0*b),p)-(p/2)*(log(a.0)-log(b))
		    aux2=log(1-m)+m^2/(1-m^2)+log(2)+.lbK(sqrt(a.1*b),p)-(p/2)*(log(a.1)-log(b))
		    P1 = log(m)-0.5*(log(2*pi)+log1p(-m))+.lse(aux1,aux2)
                P2 = delta * x %*% beta
                if (pc) return(P1)
                -(sum(P1) + sum(P2))
            }
            cumhazard.basal <- function(t, coxph.object) .breslow(t, 
                delta, coxph.object$lp.full)
            mm = length(t)
            m.last = 0.75
            u.last = rep(1, mm)
            u1.last = rep(1, mm)
            y.last = rep(0.5, mm)
            dif = 10
            i = 1
            if (ncol(x) == 0) {
                while (i <= max.iter & dif > prec) {
                  cox.aux = coxph(Surv(t, delta) ~ offset(log(u.last[cluster])))
                  cox.aux$lp.full = log(u.last[cluster])
                  ## ECME: CM-steps on the observed (profile) log-likelihood: scale of
                  ## the Breslow estimator, then frailty parameter(s)
                  .ecme.np.env(observed.llike.0.mig, beta = FALSE, frail = c("m.last"),
                    lower = c(1e-04), upper = c(0.9999), env = environment(),
                    post = NULL, t = t, delta = delta, ind = cluster)
                  Lambda0.new = cumhazard.basal(t, cox.aux)
			r = fail.cluster(delta, ind)
			A = fail.cluster(Lambda0.new, cluster)
			a.0=2*A+1/(1-m.last)
			a.1=2*A+m.last^2/((m.last+1)^2*(1-m.last))
			b=m.last^2/(1-m.last)
			p=r-1/2
                  xi0.aux = log(m.last)+.lbK(sqrt(a.0*b), p)-(p/2)*log(a.0)+m.last/(1-m.last)
                  xi1.aux = log(1-m.last)+.lbK(sqrt(a.1*b), p)-(p/2)*log(a.1)+m.last^2/((m.last+1)*(1-m.last))
                  nu.aux = plogis(xi1.aux - xi0.aux)
                  y.new = nu.aux
                  u.new = (1-nu.aux)*sqrt(b)*besselK(sqrt(a.0*b), nu=p+1, expon.scaled = TRUE)/(sqrt(a.0)*besselK(sqrt(a.0*b), nu=p, expon.scaled = TRUE))+nu.aux*sqrt(b)*besselK(sqrt(a.1*b), nu=p+1, expon.scaled = TRUE)/(sqrt(a.1)*besselK(sqrt(a.1*b), nu=p, expon.scaled = TRUE))
                  u1.new = (1-nu.aux)*sqrt(a.0)*besselK(sqrt(a.0*b), nu=p+1, expon.scaled = TRUE)/(sqrt(b)*besselK(sqrt(a.0*b), nu=p, expon.scaled = TRUE))+nu.aux*sqrt(a.1)*besselK(sqrt(a.1*b), nu=p+1, expon.scaled = TRUE)/(sqrt(b)*besselK(sqrt(a.1*b), nu=p, expon.scaled = TRUE))-2*p/b
                  m.new = optimize(prof.MIG, c(0.0001,0.9999), 
			u1 = u1.new, y = y.new, a.0=a.0, a.1=a.1, b=b, p=p, nu.aux=nu.aux)$minimum
                  ## the frailty parameter(s) of this iteration are the ECME ones
                  m.new = m.last
                  dif = max(abs(m.last - m.new))
                  dif = max(dif, .ecme.dif)
                  dif = max(dif, abs(Var_U(m.last) - Var_U(m.new)))
                  m.last = m.new
                  y.last = y.new
			u.last = u.new
			u1.last = u1.new
                  i = i + 1
                }
                aux.se = .np.profile.hess(observed.llike.0.mig, x0 = c(m.last), nb = 0, env = environment(), 
                  t = t, delta = delta, ind = cluster)
                llike.obs = -observed.llike.0.mig(c(m.last), 
                  t = t, delta = delta, ind = cluster, cox.aux = cox.aux) + 
                  .breslow.jump.ll(t, delta, cox.aux$lp.full)
                se = sqrt(diag(.solve.sc(aux.se)))
			se[length(se)] = se[length(se)]*abs((2*m.new^4-m.new^3-m.new-2)/m.new^3)
                para = c(Var_U(m.new))
                names(para) = names(se) = c("theta")
            }
            if (ncol(x) > 0) {
                cox.aux = coxph(Surv(t, delta) ~ x)
                beta.last = coef(cox.aux)
                while (i <= max.iter & dif > prec) {
                  cox.aux = coxph(Surv(t, delta) ~ x + offset(log(u.last[cluster])))
                  cox.aux$lp.full = c(x %*% coef(cox.aux)) + log(u.last[cluster])
                  beta.new = coef(cox.aux)
                  ## ECME: CM-steps on the observed (profile) log-likelihood: scale of
                  ## the Breslow estimator, then frailty parameter(s)
                  .ecme.np.env(observed.llike.mig, beta = TRUE, frail = c("m.last"),
                    lower = c(1e-04), upper = c(0.9999), env = environment(),
                    post = NULL, t = t, delta = delta, x = x, ind = cluster)
                  Lambda0.new = cumhazard.basal(t, cox.aux)
			r = fail.cluster(delta, ind)
			A = fail.cluster(Lambda0.new*exp(x %*% beta.new), cluster)
			a.0=2*A+1/(1-m.last)
			a.1=2*A+m.last^2/((m.last+1)^2*(1-m.last))
			b=m.last^2/(1-m.last)
			p=r-1/2
                  xi0.aux = log(m.last)+.lbK(sqrt(a.0*b), p)-(p/2)*log(a.0)+m.last/(1-m.last)
                  xi1.aux = log(1-m.last)+.lbK(sqrt(a.1*b), p)-(p/2)*log(a.1)+m.last^2/((m.last+1)*(1-m.last))
                  nu.aux = plogis(xi1.aux - xi0.aux)
                  y.new = nu.aux
                  u.new = (1-nu.aux)*sqrt(b)*besselK(sqrt(a.0*b), nu=p+1, expon.scaled = TRUE)/(sqrt(a.0)*besselK(sqrt(a.0*b), nu=p, expon.scaled = TRUE))+nu.aux*sqrt(b)*besselK(sqrt(a.1*b), nu=p+1, expon.scaled = TRUE)/(sqrt(a.1)*besselK(sqrt(a.1*b), nu=p, expon.scaled = TRUE))
                  u1.new = (1-nu.aux)*sqrt(a.0)*besselK(sqrt(a.0*b), nu=p+1, expon.scaled = TRUE)/(sqrt(b)*besselK(sqrt(a.0*b), nu=p, expon.scaled = TRUE))+nu.aux*sqrt(a.1)*besselK(sqrt(a.1*b), nu=p+1, expon.scaled = TRUE)/(sqrt(b)*besselK(sqrt(a.1*b), nu=p, expon.scaled = TRUE))-2*p/b
                  m.new = optimize(prof.MIG, c(0.0001,0.9999), 
			u1 = u1.new, y = y.new, a.0=a.0, a.1=a.1, b=b, p=p, nu.aux=nu.aux)$minimum
                  ## the frailty parameter(s) of this iteration are the ECME ones
                  m.new = m.last
                  dif = max(abs(c(beta.last, m.last) - c(beta.new, m.new)))
                  dif = max(dif, .ecme.dif)
                  beta.last = beta.new
                  dif = max(dif, abs(Var_U(m.last) - Var_U(m.new)))
                  m.last = m.new
                  y.last = y.new
			u.last = u.new
			u1.last = u1.new
                  i = i + 1
                }
                aux.se = .np.profile.hess(observed.llike.mig, x0 = c(beta.last, 
                  m.last), nb = ncol(x), env = environment(), t = t, delta = delta, x = x, ind = cluster)
                llike.obs = -observed.llike.mig(c(beta.last, 
                  m.last), t = t, delta = delta, x = x, ind = cluster, 
                  cox.aux = cox.aux) + 
                  .breslow.jump.ll(t, delta, cox.aux$lp.full)
                se = sqrt(diag(.solve.sc(aux.se)))
			se[length(se)] = se[length(se)]*abs((2*m.new^4-m.new^3-m.new-2)/m.new^3)
                para = c(beta.new, Var_U(m.new))
                names(para) = names(se) = c(colnames(x), "theta")
            }
            bb = list(time = sort(unique(t)))
            bb$hazard = .breslow(t, delta, cox.aux$lp.full, at = bb$time)
            Lambda0 = cbind(bb$time, bb$hazard)
            colnames(Lambda0) = c("time", "hazard")
            object.out <- list(coefficients = para, se = se, 
                z = u.new)
            class(object.out) <- "extrafrail"
            object.out$t <- t
            object.out$delta <- delta
            object.out$id <- cluster
            object.out$Lambda0 <- Lambda0
            object.out$logLik <- llike.obs
            object.out$x <- x
            object.out$dist <- dist
            object.out$dist.frail <- "MIG"
            object.out$tau <- .safe.num(tau.MIG(m.last))
        }
        object.out$vcov <- .vcov.ef(aux.se, function(q) Var_U(q), 1, names(object.out$coefficients), object.out$se)
        object.out$iter <- i - 1
        object.out$converged <- (dif <= prec)
        object.out
    }

frailtyMBS <- function(formula, data, dist = "np", prec = 1e-04, 
                       max.iter = 1000, part = NULL) {
Var_U <- function(m) { theta <- (m^2) / (1 - m);var_u=((m+1)^2*(1-m)+m^3)*((2*theta+5)*(theta+1)^(-2)+1)-1;return(var_u)}
d.Var_U<-function(m){  theta <- (m^2) / (1 - m); (-2 * m + 1) * ((2 * theta + 5) / (theta + 1)^2 + 1) + (-m^2 + m + 1) * ((-2 * (theta + 4) / (theta + 1)^3) * ((2 * m) / (1 - m) + (m^2) / (1 - m)^2))}
  prof.MBS <- function(m, u, y, v, a.0, a.1, nu.0, nu.1, b.0, b.1, p.0, p.1) {            
    ## v contains the posterior probabilities P(V_i=1|data)
    gamma=v
    ##kappa es E((V_i-1/2)*log(m+Y_i))
    kappa=E.g(m, type=4, a.0, a.1, b.0, b.1, p.0, p.1, nu.0, nu.1, gamma)
    ##kappa1 es E(Ui/(m+Yi))
    kappa1=E.g(m, type=2, a.0, a.1, b.0, b.1, p.0, p.1, nu.0, nu.1, gamma)
    ##kappa2 es E((m+Yi)/Ui)
    kappa2=E.g(m, type=3, a.0, a.1, b.0, b.1, p.0, p.1, nu.0, nu.1, gamma)
    ll = y*log1p(-m)+(1-y)*log(m)+kappa+(1/2-v)*log1p((1-m)/m^2)-.lbK(0.5*m^2/(1-m), 1/2)-(m^2/(1-m)+1)*kappa1/4-m^4*(1-m)^(-1)*(m^2+1-m)^(-1)*kappa2/4
    -sum(ll)
  }
  ## posterior probability P(V_i=1 | data) (V_i selects the GIG(-1/2) component of each BS)
  gpost.fun <- function(m, a.0, a.1, b.0, b.1, p.0, p.1) {
    lk <- function(p, a, b) .lbK(sqrt(a*b), p) - (p/2)*(log(a) - log(b))
    w0 <- 0.5*log1p((1-m)/m^2) + .lse(log(m) - 0.5*log(m) + lk(p.0, a.0, b.0), log(1-m) - 0.5*log(m+1) + lk(p.0, a.1, b.1))
    w1 <- -0.5*log1p((1-m)/m^2) + .lse(log(m) + 0.5*log(m) + lk(p.1, a.0, b.0), log(1-m) + 0.5*log(m+1) + lk(p.1, a.1, b.1))
    plogis(w1 - w0)
  }
  a<-function(y, a.0, a.1){ifelse(y==0, a.0, a.1)}
  b<-function(y, b.0, b.1){ifelse(y==0, b.0, b.1)}
  p<-function(y, p.0, p.1){ifelse(y==0, p.0, p.1)}
  nu<-function(y, nu.0, nu.1){ifelse(y==0, nu.0, nu.1)}
  g<-function(y, v, m, a.0, a.1, b.0, b.1, p.0, p.1, type=1)
  {
    ##type=1 for Esp(U|...), type=2 for E(U/(m+Y)|...), type=3 for E((m+Y)/U|...) and type=4 for E((V-1/2)*log(m+Y)|...)
    if(type==1){gg=sqrt(b(y,b.0, b.1)/a(y,a.0, a.1))*besselK(sqrt(a(y,a.0, a.1)*b(y,b.0, b.1)),nu=p(v,p.0, p.1)+1, expon.scaled = TRUE)/besselK(sqrt(a(y,a.0, a.1)*b(y,b.0, b.1)),nu=p(v,p.0, p.1), expon.scaled = TRUE)}
    if(type==2){gg=(m+y)^(-1)*sqrt(b(y,b.0, b.1)/a(y,a.0, a.1))*besselK(sqrt(a(y,a.0, a.1)*b(y,b.0, b.1)),nu=p(v,p.0, p.1)+1, expon.scaled = TRUE)/besselK(sqrt(a(y,a.0, a.1)*b(y,b.0, b.1)),nu=p(v,p.0, p.1), expon.scaled = TRUE)}
    if(type==3){gg=(m+y)*sqrt(a(y,a.0, a.1)/b(y,b.0, b.1))*besselK(sqrt(a(y,a.0, a.1)*b(y,b.0, b.1)),nu=p(v,p.0, p.1)+1, expon.scaled = TRUE)/besselK(sqrt(a(y,a.0, a.1)*b(y,b.0, b.1)),nu=p(v,p.0, p.1), expon.scaled = TRUE)-2*(m+y)*p(v,p.0, p.1)/b(y,b.0, b.1)}
    if(type==4){gg=(v-1/2)*log(m+y)}
    gg
  }
  E.g<-function(m, type=1, a.0, a.1, b.0, b.1, p.0, p.1, nu.0, nu.1, gamma)
  {
    zeros=rep(0, length(a.0))
    ones=rep(1, length(a.0))
    g(zeros,zeros,m,a.0, a.1, b.0, b.1, p.0, p.1,type)*(1-gamma)+g(zeros,ones,m,a.0, a.1, b.0, b.1, p.0, p.1,type)*gamma+(g(ones,zeros,m,a.0, a.1, b.0, b.1, p.0, p.1,type)-g(zeros,zeros,m,a.0, a.1, b.0, b.1, p.0, p.1,type))*nu(zeros,nu.0,nu.1)*(1-gamma)+(g(ones,ones,m,a.0, a.1, b.0, b.1, p.0, p.1,type)-g(zeros,ones,m,a.0, a.1, b.0, b.1, p.0, p.1,type))*nu(ones,nu.0,nu.1)*gamma
  }
  fail.cluster <- function(delta, indice) as.vector(rowsum(as.vector(delta), 
            indice, reorder = TRUE))
  ###
  ##Hay que modificar este tau
  ###
  tau.MBS <- function(m) {
    
    
    L_MBS_deriv <- function(t, m, n) {
      
      a <- (m^2 / (1 - m) + 1) / (2 * m)
      b <- (m * (m^2 / (1 - m))^2) / (2 * (m^2 / (1 - m) + 1))
      c <- (m^2 / (1 - m) + 1) / (2 * (m + 1))
      d <- ((m + 1) * (m^2 / (1 - m))^2) / (2 * (m^2 / (1 - m) + 1))
      
      # Define the modified Bessel functions
      K <- function(nu, x) {
        return(besselK(x, nu))
      }
      sqrt_term_m <- sqrt(m^2 / (1 - m) + 1)
      sqrt_term_m1 <- sqrt((m^2 / (1 - m)) + 1 + 4 * m * t)
      sqrt_term_m1_m1 <- sqrt((m^2 / (1 - m)) + 1 + 4 * (m + 1) * t)
      L_m <- exp((m^2 / (1 - m) * (sqrt_term_m - sqrt_term_m1)) / (2 * sqrt_term_m))
      L_m1 <- exp((m^2 / (1 - m) * (sqrt_term_m - sqrt_term_m1_m1)) / (2 * sqrt_term_m))
      term1 <- (1 / 2) * m * L_m * (1 + sqrt_term_m / sqrt_term_m1)
      term2 <- (1 / 2) * (1 - m) * L_m1 * (1 + sqrt_term_m / sqrt_term_m1_m1)
      L0 <- term1 + term2
      
      term1_deriv <- -(m / 2) *(( (a / b)^(1/4) / (sqrt((a + 2 * t) / b))^(3/2) * K(3/2, sqrt(b * (a + 2 * t))) / K(1/2, sqrt(a * b))) +
                                  ((a / b)^(-1/4) / (sqrt((a + 2 * t) / b))^(1/2) * K(1/2, sqrt(b * (a + 2 * t))) / K(-1/2, sqrt(a * b))))
      term2_deriv <- -(1 - m) / 2 * (( (c / d)^(1/4) / (sqrt((c + 2 * t) / d))^(3/2) * K(3/2, sqrt(d * (c + 2 * t))) / K(1/2, sqrt(c * d))) +
                                       ((c / d)^(-1/4) / (sqrt((c + 2 * t) / d))^(1/2) * K(1/2, sqrt(d * (c + 2 * t))) / K(-1/2, sqrt(c * d))))
      L1 <- term1_deriv + term2_deriv 
      
      
      term1_deriv2 <-(m / 2)*(( (a / b)^(1/4) / (sqrt((a + 2 * t) / b))^(5/2) * K(5/2, sqrt(b * (a + 2 * t))) / K(1/2, sqrt(a * b))) +
                                ((a / b)^(-1/4) / (sqrt((a + 2 * t) / b))^(3/2) * K(3/2, sqrt(b * (a + 2 * t))) / K(-1/2, sqrt(a * b))))
      term2_deriv2 <- (1 - m) / 2 * (( (c / d)^(1/4) / (sqrt((c + 2 * t) / d))^(5/2) * K(5/2, sqrt(d * (c + 2 * t))) / K(1/2, sqrt(c * d))) +
                                       ((c / d)^(-1/4) / (sqrt((c + 2 * t) / d))^(3/2) * K(3/2, sqrt(d * (c + 2 * t))) / K(-1/2, sqrt(c * d))))
      L2 <- term1_deriv2 + term2_deriv2
      if (n == 0) L = L0
      if (n == 1) L = L1
      if (n == 2) L = L2
      L
    }
    aux.int <- function(x, m) {
      x*L_MBS_deriv(x, m, 0)*L_MBS_deriv(x, m, 2)
    }
    4 * integrate(aux.int, lower = 0, upper = Inf, m=m)$value - 1
  }
  
  if (dist == "weibull" || dist == "gompertz" || dist == "loglogistic") {
    observed.llike.0.mbs.dist <- function(eta, t, delta, 
                                          ind, part = NULL) {
      rho = eta[1]
      lambda = eta[2]
      m = eta[3]
      Lambda0 = H.base(t, lambda, rho, dist)
      log.lambda0 = h.base(t, lambda, rho, dist)
      r = fail.cluster(delta, ind)
      A = fail.cluster(Lambda0, cluster)
      theta=m^2/(1-m)
      p=r-1/2
      a.m=2*A+(theta+1)/(2*m)
      b.m=m*theta^2/(2*(theta+1))
      a.m1=2*A+(theta+1)/(2*(m+1))
      b.m1=(m+1)*theta^2/(2*(theta+1))
      aux1=log(m)-0.5*log(pi*m)+(p/2)*log(b.m/a.m)+log(m*theta*(theta+1)^(-1)*besselK(sqrt(a.m*b.m),nu=p,expon.scaled=TRUE)+sqrt(b.m/a.m)*besselK(sqrt(a.m*b.m),nu=p+1,expon.scaled=TRUE))-sqrt(a.m*b.m)
      aux2=log(1-m)-0.5*log(pi*(m+1))+(p/2)*log(b.m1/a.m1)+log((m+1)*theta*(theta+1)^(-1)*besselK(sqrt(a.m1*b.m1),nu=p,expon.scaled=TRUE)+sqrt(b.m1/a.m1)*besselK(sqrt(a.m1*b.m1),nu=p+1,expon.scaled=TRUE))-sqrt(a.m1*b.m1)
      P1 = (theta/2)-log(2)+(1/2)*log1p(theta)+.lse(aux1,aux2)
      P2 = delta * log.lambda0
      -(sum(P1) + sum(P2))
    }
    observed.llike.mbs.dist <- function(eta, t, delta, 
                                        x, ind, part = NULL) {
      beta = eta[1:ncol(x)]
      rho = eta[ncol(x) + 1]
      lambda = eta[ncol(x) + 2]
      m = eta[ncol(x) + 3]
      Lambda0 = H.base(t, lambda, rho, dist)
      log.lambda0 = h.base(t, lambda, rho, dist)
      r = fail.cluster(delta, ind)
      A = fail.cluster(Lambda0*exp(x %*% beta), cluster)
      theta=m^2/(1-m)
      p=r-1/2
      a.m=2*A+(theta+1)/(2*m)
      b.m=m*theta^2/(2*(theta+1))
      a.m1=2*A+(theta+1)/(2*(m+1))
      b.m1=(m+1)*theta^2/(2*(theta+1))
      aux1=log(m)-0.5*log(pi*m)+(p/2)*log(b.m/a.m)+log(m*theta*(theta+1)^(-1)*besselK(sqrt(a.m*b.m),nu=p,expon.scaled=TRUE)+sqrt(b.m/a.m)*besselK(sqrt(a.m*b.m),nu=p+1,expon.scaled=TRUE))-sqrt(a.m*b.m)
      aux2=log(1-m)-0.5*log(pi*(m+1))+(p/2)*log(b.m1/a.m1)+log((m+1)*theta*(theta+1)^(-1)*besselK(sqrt(a.m1*b.m1),nu=p,expon.scaled=TRUE)+sqrt(b.m1/a.m1)*besselK(sqrt(a.m1*b.m1),nu=p+1,expon.scaled=TRUE))-sqrt(a.m1*b.m1)
      P1 = (theta/2)-log(2)+(1/2)*log1p(theta)+.lse(aux1,aux2)
      P2 = delta * x %*% beta + delta * log.lambda0
      -(sum(P1) + sum(P2))
    }
    observed.llike.mbs.dist.Q1.0 <- function(eta, 
                                             z, t, delta, x, ind, dist, part = NULL) {
      rho = exp(eta[1])
      lambda = exp(eta[2])
      Lambda0 = H.base(t, lambda, rho, dist)
      log.lambda0 = h.base(t, lambda, rho, dist)
      P1 = delta * log.lambda0 - z[ind] * Lambda0
      -sum(P1)
    }
    observed.llike.mbs.dist.Q1 <- function(eta, 
                                           z, t, delta, x, ind, dist, part = NULL) {
      beta = eta[1:ncol(x)]
      rho = exp(eta[ncol(x) + 1])
      lambda = exp(eta[ncol(x) + 2])
      Lambda0 = H.base(t, lambda, rho, dist)
      log.lambda0 = h.base(t, lambda, rho, dist)
      P1 = delta * x %*% beta + delta * log.lambda0 - 
        z[ind] * Lambda0 * exp(x %*% beta)
      -sum(P1)
    }
    mm = length(t)
    m.last = 0.5
    u.last = rep(1, mm)
    v.last = rep(0.5, mm)
    y.last = rep(0.5, mm)
    dif = 10
    i = 1
    rho.last = 1
    lambda.last = 1
    if (ncol(x) == 0) {
      ## starting values: Weibull fit without frailty
      sr.aux = survreg(Surv(t, delta) ~ 1, dist = "weibull")
      rho.last = unname(1/sr.aux$scale)
      lambda.last = unname(exp(-coef(sr.aux)[1]/sr.aux$scale))
      if (dist == "gompertz") { gs <- .gomp.start(t, delta, NULL, cluster); rho.last <- gs$rho; lambda.last <- gs$lambda }
      if (dist == "loglogistic") { gs <- .llog.start(t, delta, NULL, cluster); rho.last <- gs$rho; lambda.last <- gs$lambda }
      while (i <= max.iter & dif > prec) {
        Lambda0.last = H.base(t, lambda.last, rho.last, 
                              dist)
        r = fail.cluster(delta, ind)
        A = fail.cluster(Lambda0.last, cluster)
        gamma=m.last^2/(2*m.last^2+1-m.last)
        a.0=2*A+(m.last^2/(1-m.last)+1)/(2*m.last)
        a.1=2*A+(m.last^2/(1-m.last)+1)/(2*(m.last+1))
        b.0=(m.last)*(m.last^2/(1-m.last))^2/(2*(m.last^2/(1-m.last)+1))
        b.1=(m.last+1)*(m.last^2/(1-m.last))^2/(2*(m.last^2/(1-m.last)+1))
        p.0=r+1/2
        p.1=r+1/2-1
        nu.0=plogis(.lbK(sqrt(a.1*b.1), p.0)-(p.0/2)*log(a.1/b.1)-0.5*log(m.last+1)+log(1-m.last)-(.lbK(sqrt(a.0*b.0), p.0)-(p.0/2)*log(a.0/b.0)+0.5*log(m.last)))
        nu.1=plogis(.lbK(sqrt(a.1*b.1), p.1)-(p.1/2)*log(a.1/b.1)+0.5*log(m.last+1)+log(1-m.last)-(.lbK(sqrt(a.0*b.0), p.1)-(p.1/2)*log(a.0/b.0)+1.5*log(m.last)))
        gamma=gpost.fun(m.last, a.0, a.1, b.0, b.1, p.0, p.1)
        u.new=E.g(m.last, type=1, a.0, a.1, b.0, b.1, p.0, p.1, nu.0, nu.1, gamma)
        y.new=nu.0*(1-gamma)+nu.1*gamma
        v.new=gamma
        aux.1 = optim(c(log(rho.last), log(lambda.last)), 
                      observed.llike.mbs.dist.Q1.0, method = "BFGS", 
                      z = u.new, t = t, delta = delta, 
                      x = x, ind = ind, dist = dist)
        rho.new = exp(aux.1$par[1])
        lambda.new = exp(aux.1$par[2])
        m.new = m.last  # the frailty parameter is updated in the ECME step below
                  ## (the conditional maximization of Q, optimize(prof.MBS, ...), is not needed)
                  ## ECME: CM-steps on the observed log-likelihood (scale of the
                  ## baseline hazard, then frailty parameter); monotone in the likelihood
                  .ecme.env(observed.llike.0.mbs.dist, c("rho.new", "lambda.new", "m.new"), scale = "lambda.new",
                    frail = c("m.new"), lower = c(0, 0, 1e-04), upper = c(Inf, Inf, 0.9999),
                    env = environment(), post = NULL, t = t, delta = delta, 
                       ind = cluster)
        dif = max(abs(c(rho.last, lambda.last, m.last) - 
                        c(rho.new, lambda.new, m.new)))
        dif = max(dif, abs(Var_U(m.last) - Var_U(m.new)))
        m.last = m.new
        rho.last = rho.new
        lambda.last = lambda.new
        y.last = y.new
        u.last = u.new
        v.last = v.new
        i = i + 1
      }
      m.last=m.new=max(m.new, 0.001)
      aux.se = .hessian.sc(observed.llike.0.mbs.dist, x0 = c(rho.last, 
                                                         lambda.last, m.last), t = t, delta = delta, 
                       ind = cluster)
      se = sqrt(diag(.solve.sc(aux.se)))
      llike.obs = -observed.llike.0.mbs.dist(c(rho.last, 
                                               lambda.last, m.last), t = t, delta = delta, 
                                             ind = cluster)
      para = c(rho.new, lambda.new, Var_U(m.new))
      se[length(se)] = se[length(se)]*abs(d.Var_U(m.new))
      names(para) = names(se) = c("rho", "lambda", 
                                  "theta")
    }
    if (ncol(x) > 0) {
      cox.aux = survreg(Surv(t, delta) ~ x, dist = "weibull")
      beta.last = -coef(cox.aux)[-1]/cox.aux$scale
      lambda.last = exp(-coef(cox.aux)[1]/cox.aux$scale)
      rho.last = 1/cox.aux$scale
      if (dist == "gompertz") { gs <- .gomp.start(t, delta, x, cluster); beta.last <- gs$beta; rho.last <- gs$rho; lambda.last <- gs$lambda }
      if (dist == "loglogistic") { gs <- .llog.start(t, delta, x, cluster); beta.last <- gs$beta; rho.last <- gs$rho; lambda.last <- gs$lambda }
      while (i <= max.iter & dif > prec) {
        Lambda0.last = H.base(t, lambda.last, rho.last, 
                              dist)
        r = fail.cluster(delta, ind)
        A = fail.cluster(Lambda0.last*exp(x %*% beta.last), cluster)
        gamma=m.last^2/(2*m.last^2+1-m.last)
        a.0=2*A+(m.last^2/(1-m.last)+1)/(2*m.last)
        a.1=2*A+(m.last^2/(1-m.last)+1)/(2*(m.last+1))
        b.0=(m.last)*(m.last^2/(1-m.last))^2/(2*(m.last^2/(1-m.last)+1))
        b.1=(m.last+1)*(m.last^2/(1-m.last))^2/(2*(m.last^2/(1-m.last)+1))
        p.0=r+1/2
        p.1=r+1/2-1
        nu.0=plogis(.lbK(sqrt(a.1*b.1), p.0)-(p.0/2)*log(a.1/b.1)-0.5*log(m.last+1)+log(1-m.last)-(.lbK(sqrt(a.0*b.0), p.0)-(p.0/2)*log(a.0/b.0)+0.5*log(m.last)))
        nu.1=plogis(.lbK(sqrt(a.1*b.1), p.1)-(p.1/2)*log(a.1/b.1)+0.5*log(m.last+1)+log(1-m.last)-(.lbK(sqrt(a.0*b.0), p.1)-(p.1/2)*log(a.0/b.0)+1.5*log(m.last)))
        gamma=gpost.fun(m.last, a.0, a.1, b.0, b.1, p.0, p.1)
        u.new=E.g(m.last, type=1, a.0, a.1, b.0, b.1, p.0, p.1, nu.0, nu.1, gamma)
        y.new=nu.0*(1-gamma)+nu.1*gamma
        v.new=gamma
        aux.1 = optim(c(beta.last, log(rho.last), log(lambda.last)), 
                      observed.llike.mbs.dist.Q1, method = "BFGS",
                      z = u.new, t = t, delta = delta, 
                      x = x, ind = ind, dist = dist)
        beta.new = aux.1$par[1:ncol(x)]
        rho.new = exp(aux.1$par[ncol(x) + 1])
        lambda.new = exp(aux.1$par[ncol(x) + 2])
        m.new = m.last  # the frailty parameter is updated in the ECME step below
                  ## (the conditional maximization of Q, optimize(prof.MBS, ...), is not needed)
                  ## ECME: CM-steps on the observed log-likelihood (scale of the
                  ## baseline hazard, then frailty parameter); monotone in the likelihood
                  .ecme.env(observed.llike.mbs.dist, c("beta.new", "rho.new", "lambda.new", "m.new"), scale = "lambda.new",
                    frail = c("m.new"), lower = c(-Inf, 0, 0, 1e-04), upper = c(Inf, Inf, Inf, 0.9999),
                    env = environment(), post = NULL, t = t, 
                       x = x, delta = delta, ind = cluster)
        dif = max(abs(c(beta.last, rho.last, lambda.last, 
                        m.last) - c(beta.new, rho.new, lambda.new, 
                                    m.new)))
        beta.last = beta.new
        dif = max(dif, abs(Var_U(m.last) - Var_U(m.new)))
        m.last = m.new
        rho.last = rho.new
        lambda.last = lambda.new
        y.last = y.new
        u.last = u.new
        v.last = v.new
        i = i + 1
      }
      aux.se = .hessian.sc(observed.llike.mbs.dist, x0 = c(beta.last, 
                                                       rho.last, lambda.last, m.last), t = t, 
                       x = x, delta = delta, ind = cluster)
      se = sqrt(diag(.solve.sc(aux.se)))
      se[length(se)] = se[length(se)]*abs(d.Var_U(m.new))
      llike.obs = -observed.llike.mbs.dist(c(beta.last, 
                                             rho.last, lambda.last, m.last), t = t, 
                                           x = x, delta = delta, ind = cluster)
      para = c(beta.new, rho.new, lambda.new, Var_U(m.new))
      names(para) = names(se) = c(colnames(x), "rho", 
                                  "lambda", "theta")
    }
    m.last=m.new=max(m.new, 0.001)
    object.out <- list(coefficients = para, se = se, 
                       z = u.new)
    class(object.out) <- "extrafrail"
    object.out$t <- t
    object.out$delta <- delta
    object.out$id <- cluster
    object.out$x <- x
    object.out$dist <- dist
    object.out$dist.frail <- "MBS"
    object.out$tau <- .safe.num(tau.MBS(m.last))
    object.out$logLik <- llike.obs
  }
  if (dist == "pe" | dist == "exponential") {
    dist.aux = "pe"
    if (dist == "exponential") {
      dist = "pe"
      part = 0
      dist.aux = "exponential"
    }
    observed.llike.0.mbs.dist <- function(eta, t, delta, 
                                          ind, part = NULL) {
      lambda = eta[1:length(part)]
      m = eta[length(part) + 1]
      Lambda0 = H.base(t, lambda = lambda, dist = dist, 
                       part = part)
      log.lambda0 = h.base(t, lambda = lambda, dist = dist, 
                           part = part)
      r = fail.cluster(delta, ind)
      A = fail.cluster(Lambda0, cluster)
      theta=m^2/(1-m)
      p=r-1/2
      a.m=2*A+(theta+1)/(2*m)
      b.m=m*theta^2/(2*(theta+1))
      a.m1=2*A+(theta+1)/(2*(m+1))
      b.m1=(m+1)*theta^2/(2*(theta+1))
      aux1=log(m)-0.5*log(pi*m)+(p/2)*log(b.m/a.m)+log(m*theta*(theta+1)^(-1)*besselK(sqrt(a.m*b.m),nu=p,expon.scaled=TRUE)+sqrt(b.m/a.m)*besselK(sqrt(a.m*b.m),nu=p+1,expon.scaled=TRUE))-sqrt(a.m*b.m)
      aux2=log(1-m)-0.5*log(pi*(m+1))+(p/2)*log(b.m1/a.m1)+log((m+1)*theta*(theta+1)^(-1)*besselK(sqrt(a.m1*b.m1),nu=p,expon.scaled=TRUE)+sqrt(b.m1/a.m1)*besselK(sqrt(a.m1*b.m1),nu=p+1,expon.scaled=TRUE))-sqrt(a.m1*b.m1)
      P1 = (theta/2)-log(2)+(1/2)*log1p(theta)+.lse(aux1,aux2)
      P2 = delta * log.lambda0
      -(sum(P1) + sum(P2))
    }
    observed.llike.mbs.dist <- function(eta, t, delta, 
                                        x, ind, part = NULL) {
      beta = eta[1:ncol(x)]
      lambda = eta[ncol(x) + 1:length(part)]
      m = eta[ncol(x) + length(part) + 1]
     Lambda0 = H.base(t, lambda = lambda, dist = dist, 
                       part = part)
      log.lambda0 = h.base(t, lambda = lambda, dist = dist, 
                           part = part)
      r = fail.cluster(delta, ind)
      A = fail.cluster(Lambda0*exp(x %*% beta), cluster)
      theta=m^2/(1-m)
      p=r-1/2
      a.m=2*A+(theta+1)/(2*m)
      b.m=m*theta^2/(2*(theta+1))
      a.m1=2*A+(theta+1)/(2*(m+1))
      b.m1=(m+1)*theta^2/(2*(theta+1))
      aux1=log(m)-0.5*log(pi*m)+(p/2)*log(b.m/a.m)+log(m*theta*(theta+1)^(-1)*besselK(sqrt(a.m*b.m),nu=p,expon.scaled=TRUE)+sqrt(b.m/a.m)*besselK(sqrt(a.m*b.m),nu=p+1,expon.scaled=TRUE))-sqrt(a.m*b.m)
      aux2=log(1-m)-0.5*log(pi*(m+1))+(p/2)*log(b.m1/a.m1)+log((m+1)*theta*(theta+1)^(-1)*besselK(sqrt(a.m1*b.m1),nu=p,expon.scaled=TRUE)+sqrt(b.m1/a.m1)*besselK(sqrt(a.m1*b.m1),nu=p+1,expon.scaled=TRUE))-sqrt(a.m1*b.m1)
      P1 = (theta/2)-log(2)+(1/2)*log1p(theta)+.lse(aux1,aux2)
      P2 = delta * x %*% beta + delta * log.lambda0
      -(sum(P1) + sum(P2))
    }
    observed.llike.mbs.dist.Q1.0 <- function(eta, 
                                             z, t, delta, x, ind, dist, part = NULL) {
      lambda = exp(eta[1:length(part)])
      Lambda0 = H.base(t, lambda = lambda, dist = dist, 
                       part = part)
      log.lambda0 = h.base(t, lambda = lambda, dist = dist, 
                           part = part)
      P1 = delta * log.lambda0 - z[ind] * Lambda0
      -sum(P1)
    }
    observed.llike.mbs.dist.Q1 <- function(eta, 
                                           z, t, delta, x, ind, dist, part = NULL) {
      beta = eta[1:ncol(x)]
      lambda = exp(eta[ncol(x) + 1:length(part)])
      Lambda0 = H.base(t, lambda = lambda, dist = dist, 
                       part = part)
      log.lambda0 = h.base(t, lambda = lambda, dist = dist, 
                           part = part)
      P1 = delta * x %*% beta + delta * log.lambda0 - 
        z[ind] * Lambda0 * exp(x %*% beta)
      -sum(P1)
    }
    mm = length(t)
    m.last = 0.5
    u.last = rep(1, mm)
    v.last = rep(0.5, mm)
    y.last = rep(0.5, mm)
    dif = 10
    i = 1
    lambda.last = rep(1/mean(t[which(delta==1)]), 
                      length(part))
    if (ncol(x) == 0) {
      ## starting values: piecewise exponential fit without frailty
      lambda.last = .pe.start(t, delta, part, 0)
      while (i <= max.iter & dif > prec) {
        Lambda0.last = H.base(t, lambda = lambda.last, 
                              dist = dist, part = part)
        r = fail.cluster(delta, ind)
        A = fail.cluster(Lambda0.last, cluster)
        gamma=m.last^2/(2*m.last^2+1-m.last)
        a.0=2*A+(m.last^2/(1-m.last)+1)/(2*m.last)
        a.1=2*A+(m.last^2/(1-m.last)+1)/(2*(m.last+1))
        b.0=(m.last)*(m.last^2/(1-m.last))^2/(2*(m.last^2/(1-m.last)+1))
        b.1=(m.last+1)*(m.last^2/(1-m.last))^2/(2*(m.last^2/(1-m.last)+1))
        p.0=r+1/2
        p.1=r+1/2-1
        nu.0=plogis(.lbK(sqrt(a.1*b.1), p.0)-(p.0/2)*log(a.1/b.1)-0.5*log(m.last+1)+log(1-m.last)-(.lbK(sqrt(a.0*b.0), p.0)-(p.0/2)*log(a.0/b.0)+0.5*log(m.last)))
        nu.1=plogis(.lbK(sqrt(a.1*b.1), p.1)-(p.1/2)*log(a.1/b.1)+0.5*log(m.last+1)+log(1-m.last)-(.lbK(sqrt(a.0*b.0), p.1)-(p.1/2)*log(a.0/b.0)+1.5*log(m.last)))
        gamma=gpost.fun(m.last, a.0, a.1, b.0, b.1, p.0, p.1)
        u.new=E.g(m.last, type=1, a.0, a.1, b.0, b.1, p.0, p.1, nu.0, nu.1, gamma)
        y.new=nu.0*(1-gamma)+nu.1*gamma
        v.new=gamma
        aux.1 = optim(c(log(lambda.last)), 
                      observed.llike.mbs.dist.Q1.0, method = "BFGS", 
                      z = u.new, t = t, delta = delta, 
                      x = x, ind = ind, dist = dist, part=part)
        lambda.new = exp(aux.1$par)
        m.new = m.last  # the frailty parameter is updated in the ECME step below
                  ## (the conditional maximization of Q, optimize(prof.MBS, ...), is not needed)
                  ## ECME: CM-steps on the observed log-likelihood (scale of the
                  ## baseline hazard, then frailty parameter); monotone in the likelihood
                  .ecme.env(observed.llike.0.mbs.dist, c("lambda.new", "m.new"), scale = "lambda.new",
                    frail = c("m.new"), lower = c(0, 1e-04), upper = c(Inf, 0.9999),
                    env = environment(), post = NULL, t = t, delta = delta, ind = cluster, 
                       part = part)
        dif = max(abs(c(lambda.last, m.last) - 
                        c(lambda.new, m.new)))
        dif = max(dif, abs(Var_U(m.last) - Var_U(m.new)))
        m.last = m.new
        lambda.last = lambda.new
        y.last = y.new
        u.last = u.new
        v.last = v.new
        i = i + 1
      }
      m.last=m.new=max(m.new, 0.001)
      aux.se = .hessian.sc(observed.llike.0.mbs.dist, x0 = c(lambda.last, 
                                                         m.last), t = t, delta = delta, ind = cluster, 
                       part = part)
      se = sqrt(diag(.solve.sc(aux.se)))
      se[length(se)] = se[length(se)]*abs(d.Var_U(m.new))
      llike.obs = -observed.llike.0.mbs.dist(c(lambda.last, 
                                               m.last), t = t, delta = delta, ind = cluster, 
                                             part = part)
      para = c(lambda.new, Var_U(m.new))
      names(para) = names(se) = c(paste("lambda", 1:length(part), 
                                        sep = ""), "theta")
      if (dist.aux == "exponential") 
        names(para) = names(se) = c("lambda", "theta")
    }
    if (ncol(x) > 0) {
      cox.aux = survreg(Surv(t, delta) ~ x, dist = "weibull")
      beta.last = -coef(cox.aux)[-1]/cox.aux$scale
      lambda.last = rep(sum(delta)/sum(t), 
                        length(part))
	
      ## starting values: piecewise exponential fit without frailty
      lambda.last = .pe.start(t, delta, part, c(x %*% beta.last))
      while (i <= max.iter & dif > prec) {
        Lambda0.last = H.base(t, lambda = lambda.last, 
                              dist = dist, part = part)
        r = fail.cluster(delta, ind)
        A = fail.cluster(Lambda0.last*exp(x %*% beta.last), cluster)
        gamma=m.last^2/(2*m.last^2+1-m.last)
        a.0=2*A+(m.last^2/(1-m.last)+1)/(2*m.last)
        a.1=2*A+(m.last^2/(1-m.last)+1)/(2*(m.last+1))
        b.0=(m.last)*(m.last^2/(1-m.last))^2/(2*(m.last^2/(1-m.last)+1))
        b.1=(m.last+1)*(m.last^2/(1-m.last))^2/(2*(m.last^2/(1-m.last)+1))
        p.0=r+1/2
        p.1=r+1/2-1
        nu.0=plogis(.lbK(sqrt(a.1*b.1), p.0)-(p.0/2)*log(a.1/b.1)-0.5*log(m.last+1)+log(1-m.last)-(.lbK(sqrt(a.0*b.0), p.0)-(p.0/2)*log(a.0/b.0)+0.5*log(m.last)))
        nu.1=plogis(.lbK(sqrt(a.1*b.1), p.1)-(p.1/2)*log(a.1/b.1)+0.5*log(m.last+1)+log(1-m.last)-(.lbK(sqrt(a.0*b.0), p.1)-(p.1/2)*log(a.0/b.0)+1.5*log(m.last)))
        gamma=gpost.fun(m.last, a.0, a.1, b.0, b.1, p.0, p.1)
        u.new=E.g(m.last, type=1, a.0, a.1, b.0, b.1, p.0, p.1, nu.0, nu.1, gamma)
        y.new=nu.0*(1-gamma)+nu.1*gamma
        v.new=gamma
        aux.1 = optim(c(beta.last, log(lambda.last)), 
                      observed.llike.mbs.dist.Q1, method = "BFGS",
                      z = u.new, t = t, delta = delta, 
                      x = x, ind = ind, dist = dist, part=part)
        beta.new = aux.1$par[1:ncol(x)]
        lambda.new = exp(aux.1$par[ncol(x) + 1:length(part)])
        m.new = m.last  # the frailty parameter is updated in the ECME step below
                  ## (the conditional maximization of Q, optimize(prof.MBS, ...), is not needed)
                  ## ECME: CM-steps on the observed log-likelihood (scale of the
                  ## baseline hazard, then frailty parameter); monotone in the likelihood
                  .ecme.env(observed.llike.mbs.dist, c("beta.new", "lambda.new", "m.new"), scale = "lambda.new",
                    frail = c("m.new"), lower = c(-Inf, 0, 1e-04), upper = c(Inf, Inf, 0.9999),
                    env = environment(), post = NULL, t = t, x = x, delta = delta, 
                       ind = cluster, part = part)
        dif = max(abs(c(beta.last, lambda.last, 
                        m.last) - c(beta.new, lambda.new, 
                                    m.new)))
        beta.last = beta.new
        dif = max(dif, abs(Var_U(m.last) - Var_U(m.new)))
        m.last = m.new
        lambda.last = lambda.new
        y.last = y.new
        u.last = u.new
        v.last = v.new
        i = i + 1
      }
      m.last=m.new=max(m.new, 0.001)
      aux.se = .hessian.sc(observed.llike.mbs.dist, x0 = c(beta.last, 
                                                       lambda.last, m.last), t = t, x = x, delta = delta, 
                       ind = cluster, part = part)
      se = sqrt(diag(.solve.sc(aux.se)))
      se[length(se)] = se[length(se)]*abs(d.Var_U(m.new))
      llike.obs = -observed.llike.mbs.dist(c(beta.last, 
                                             lambda.last, m.last), t = t, x = x, delta = delta, 
                                           ind = cluster, part = part)
      para = c(beta.last, lambda.last, Var_U(m.last))
      names(para) = names(se) = c(colnames(x), paste("lambda", 
                                                     1:length(part), sep = ""), "theta")
      if (dist.aux == "exponential") 
        names(para) = names(se) = c(colnames(x), "lambda", 
                                    "theta")
    }
    object.out <- list(coefficients = para, se = se, 
                       z = u.new)
    class(object.out) <- "extrafrail"
    object.out$t <- t
    object.out$delta <- delta
    object.out$id <- cluster
    object.out$x <- x
    object.out$dist <- dist.aux
    object.out$dist.frail <- "MBS"
    object.out$tau <- .safe.num(tau.MBS(m.last))
    object.out$logLik <- llike.obs
    if (dist.aux == "pe") 
      object.out$part <- part
  }
  ## Nonparametric baseline. Lambda0 is estimated by the Breslow estimator
        ## (jumps at the observed failure times) with the log of the current
        ## frailty predictions as offset (M1-step via coxph). The reported
        ## log-likelihood is the profile (NPMLE) log-likelihood
        ## l(beta, theta) = sum_i log[(-1)^r_i L^(r_i)(s_i)] + sum delta*x'beta
        ##                 + sum_k d_k log(dLambda0(t_k)),
        ## obtained by replacing Lambda0 by its Breslow estimate. It can be used
        ## to compare frailty distributions fitted with the same nonparametric
        ## baseline (AIC), but it is not comparable with the log-likelihood of
        ## models with a parametric baseline. Standard errors are obtained from
        ## the Hessian of the profile log-likelihood (see .np.profile.hess). For
        ## H0: theta = 0 (boundary of the parameter space) the LRT statistic has
        ## asymptotic null distribution 0.5*chi2(0) + 0.5*chi2(1). The algorithm is
        ## an ECME: after the coxph step, the scale of the Breslow estimator and
        ## the frailty parameter(s) are updated by maximizing this profile
        ## log-likelihood (see .ecme.np.env).
        if (dist == "np") {
    observed.llike.0.mbs <- function(eta, t, delta, ind, 
                                     cox.aux, pc = FALSE) {
      m = eta
      Lambda0 = cumhazard.basal(t, cox.aux)
      r = fail.cluster(delta, ind)
      A = fail.cluster(Lambda0, cluster)
      theta=m^2/(1-m)
      p=r-1/2
      a.m=2*A+(theta+1)/(2*m)
      b.m=m*theta^2/(2*(theta+1))
      a.m1=2*A+(theta+1)/(2*(m+1))
      b.m1=(m+1)*theta^2/(2*(theta+1))
      aux1=log(m)-0.5*log(pi*m)+(p/2)*log(b.m/a.m)+log(m*theta*(theta+1)^(-1)*besselK(sqrt(a.m*b.m),nu=p,expon.scaled=TRUE)+sqrt(b.m/a.m)*besselK(sqrt(a.m*b.m),nu=p+1,expon.scaled=TRUE))-sqrt(a.m*b.m)
      aux2=log(1-m)-0.5*log(pi*(m+1))+(p/2)*log(b.m1/a.m1)+log((m+1)*theta*(theta+1)^(-1)*besselK(sqrt(a.m1*b.m1),nu=p,expon.scaled=TRUE)+sqrt(b.m1/a.m1)*besselK(sqrt(a.m1*b.m1),nu=p+1,expon.scaled=TRUE))-sqrt(a.m1*b.m1)
      P1 = (theta/2)-log(2)+(1/2)*log1p(theta)+.lse(aux1,aux2)
      if (pc) return(P1)
      -sum(P1)
    }
    observed.llike.mbs <- function(eta, t, delta, x, ind, 
                                   cox.aux, pc = FALSE) {
      m = eta[length(eta)]
      beta = eta[-length(eta)]
      Lambda0 = cumhazard.basal(t, cox.aux)
      r = fail.cluster(delta, ind)
      A = fail.cluster(Lambda0*exp(x %*% beta), cluster)
      theta=m^2/(1-m)
      p=r-1/2
      a.m=2*A+(theta+1)/(2*m)
      b.m=m*theta^2/(2*(theta+1))
      a.m1=2*A+(theta+1)/(2*(m+1))
      b.m1=(m+1)*theta^2/(2*(theta+1))
      aux1=log(m)-0.5*log(pi*m)+(p/2)*log(b.m/a.m)+log(m*theta*(theta+1)^(-1)*besselK(sqrt(a.m*b.m),nu=p,expon.scaled=TRUE)+sqrt(b.m/a.m)*besselK(sqrt(a.m*b.m),nu=p+1,expon.scaled=TRUE))-sqrt(a.m*b.m)
      aux2=log(1-m)-0.5*log(pi*(m+1))+(p/2)*log(b.m1/a.m1)+log((m+1)*theta*(theta+1)^(-1)*besselK(sqrt(a.m1*b.m1),nu=p,expon.scaled=TRUE)+sqrt(b.m1/a.m1)*besselK(sqrt(a.m1*b.m1),nu=p+1,expon.scaled=TRUE))-sqrt(a.m1*b.m1)
      P1 = (theta/2)-log(2)+(1/2)*log1p(theta)+.lse(aux1,aux2)
      P2 = delta * x %*% beta
      if (pc) return(P1)
      -(sum(P1) + sum(P2))
    }
    cumhazard.basal <- function(t, coxph.object) .breslow(t, 
                delta, coxph.object$lp.full)
    mm = length(t)
    m.last = 0.5
    u.last = rep(1, mm)
    v.last = rep(0.5, mm)
    y.last = rep(0.5, mm)
    dif = 10
    i = 1
    if (ncol(x) == 0) {
      while (i <= max.iter & dif > prec) {
        cox.aux = coxph(Surv(t, delta) ~ offset(log(u.last[cluster])))
        cox.aux$lp.full = log(u.last[cluster])
                  ## ECME: CM-steps on the observed (profile) log-likelihood: scale of
                  ## the Breslow estimator, then frailty parameter(s)
                  .ecme.np.env(observed.llike.0.mbs, beta = FALSE, frail = c("m.last"),
                    lower = c(1e-04), upper = c(0.9999), env = environment(),
                    post = NULL, t = t, delta = delta, ind = cluster)
        Lambda0.new = cumhazard.basal(t, cox.aux)
        r = fail.cluster(delta, ind)
        A = fail.cluster(Lambda0.new, cluster)
        gamma=m.last^2/(2*m.last^2+1-m.last)
        a.0=2*A+(m.last^2/(1-m.last)+1)/(2*m.last)
        a.1=2*A+(m.last^2/(1-m.last)+1)/(2*(m.last+1))
        b.0=(m.last)*(m.last^2/(1-m.last))^2/(2*(m.last^2/(1-m.last)+1))
        b.1=(m.last+1)*(m.last^2/(1-m.last))^2/(2*(m.last^2/(1-m.last)+1))
        p.0=r+1/2
        p.1=r+1/2-1
        nu.0=plogis(.lbK(sqrt(a.1*b.1), p.0)-(p.0/2)*log(a.1/b.1)-0.5*log(m.last+1)+log(1-m.last)-(.lbK(sqrt(a.0*b.0), p.0)-(p.0/2)*log(a.0/b.0)+0.5*log(m.last)))
        nu.1=plogis(.lbK(sqrt(a.1*b.1), p.1)-(p.1/2)*log(a.1/b.1)+0.5*log(m.last+1)+log(1-m.last)-(.lbK(sqrt(a.0*b.0), p.1)-(p.1/2)*log(a.0/b.0)+1.5*log(m.last)))
        gamma=gpost.fun(m.last, a.0, a.1, b.0, b.1, p.0, p.1)
        u.new=E.g(m.last, type=1, a.0, a.1, b.0, b.1, p.0, p.1, nu.0, nu.1, gamma)
        y.new=nu.0*(1-gamma)+nu.1*gamma
        v.new=gamma
        m.new = m.last  # the frailty parameter is updated in the ECME step below
                  ## (the conditional maximization of Q, optimize(prof.MBS, ...), is not needed)
        ## the frailty parameter(s) of this iteration are the ECME ones
        m.new = m.last
        dif = max(abs(m.last - m.new))
        dif = max(dif, .ecme.dif)
        dif = max(dif, abs(Var_U(m.last) - Var_U(m.new)))
        m.last = m.new
        y.last = y.new
        u.last = u.new
        v.last = v.new
        i = i + 1
      }
      m.last=m.new=max(m.new, 0.001)
      aux.se = .np.profile.hess(observed.llike.0.mbs, x0 = c(m.last), nb = 0, env = environment(), 
                       t = t, delta = delta, ind = cluster)
                llike.obs = -observed.llike.0.mbs(c(m.last), 
                       t = t, delta = delta, ind = cluster, cox.aux = cox.aux) + 
                  .breslow.jump.ll(t, delta, cox.aux$lp.full)
      se = sqrt(diag(.solve.sc(aux.se)))
      se[length(se)] = se[length(se)]*abs(d.Var_U(m.new))
      para = c(Var_U(m.new))
      names(para) = names(se) = c("theta")
    }
    if (ncol(x) > 0) {
      cox.aux = coxph(Surv(t, delta) ~ x)
      beta.last = coef(cox.aux)
      while (i <= max.iter & dif > prec) {
        cox.aux = coxph(Surv(t, delta) ~ x + offset(log(u.last[cluster])))
        cox.aux$lp.full = c(x %*% coef(cox.aux)) + log(u.last[cluster])
        beta.new = coef(cox.aux)
                  ## ECME: CM-steps on the observed (profile) log-likelihood: scale of
                  ## the Breslow estimator, then frailty parameter(s)
                  .ecme.np.env(observed.llike.mbs, beta = TRUE, frail = c("m.last"),
                    lower = c(1e-04), upper = c(0.9999), env = environment(),
                    post = NULL, t = t, delta = delta, x = x, ind = cluster)
        Lambda0.new = cumhazard.basal(t, cox.aux)
        r = fail.cluster(delta, ind)
        A = fail.cluster(Lambda0.new*exp(x %*% beta.new), cluster)
        gamma=m.last^2/(2*m.last^2+1-m.last)
        a.0=2*A+(m.last^2/(1-m.last)+1)/(2*m.last)
        a.1=2*A+(m.last^2/(1-m.last)+1)/(2*(m.last+1))
        b.0=(m.last)*(m.last^2/(1-m.last))^2/(2*(m.last^2/(1-m.last)+1))
        b.1=(m.last+1)*(m.last^2/(1-m.last))^2/(2*(m.last^2/(1-m.last)+1))
        p.0=r+1/2
        p.1=r+1/2-1
        nu.0=plogis(.lbK(sqrt(a.1*b.1), p.0)-(p.0/2)*log(a.1/b.1)-0.5*log(m.last+1)+log(1-m.last)-(.lbK(sqrt(a.0*b.0), p.0)-(p.0/2)*log(a.0/b.0)+0.5*log(m.last)))
        nu.1=plogis(.lbK(sqrt(a.1*b.1), p.1)-(p.1/2)*log(a.1/b.1)+0.5*log(m.last+1)+log(1-m.last)-(.lbK(sqrt(a.0*b.0), p.1)-(p.1/2)*log(a.0/b.0)+1.5*log(m.last)))
        gamma=gpost.fun(m.last, a.0, a.1, b.0, b.1, p.0, p.1)
        u.new=E.g(m.last, type=1, a.0, a.1, b.0, b.1, p.0, p.1, nu.0, nu.1, gamma)
        y.new=nu.0*(1-gamma)+nu.1*gamma
        v.new=gamma
        m.new = m.last  # the frailty parameter is updated in the ECME step below
                  ## (the conditional maximization of Q, optimize(prof.MBS, ...), is not needed)
        ## the frailty parameter(s) of this iteration are the ECME ones
        m.new = m.last
        dif = max(abs(c(beta.last, m.last) - c(beta.new, m.new)))
        dif = max(dif, .ecme.dif)
        beta.last = beta.new
        dif = max(dif, abs(Var_U(m.last) - Var_U(m.new)))
        m.last = m.new
        y.last = y.new
        u.last = u.new
        v.last = v.new
        i = i + 1
      }
      m.last=m.new=max(m.new, 0.001)
      aux.se = .np.profile.hess(observed.llike.mbs, x0 = c(beta.last, 
		m.last), nb = ncol(x), env = environment(), t = t, delta = delta, x = x, ind = cluster)
                llike.obs = -observed.llike.mbs(c(beta.last, 
		m.last), t = t, delta = delta, x = x, ind = cluster,
		cox.aux = cox.aux) + 
                  .breslow.jump.ll(t, delta, cox.aux$lp.full)
      se = sqrt(diag(.solve.sc(aux.se)))
      se[length(se)] = se[length(se)]*abs(d.Var_U(m.new))
      para = c(beta.new, Var_U(m.new))
      names(para) = names(se) = c(colnames(x), "theta")
    }
    bb = list(time = sort(unique(t)))
    bb$hazard = .breslow(t, delta, cox.aux$lp.full, at = bb$time)
    Lambda0 = cbind(bb$time, bb$hazard)
    colnames(Lambda0) = c("time", "hazard")
    object.out <- list(coefficients = para, se = se, 
                       z = u.new)
    class(object.out) <- "extrafrail"
    object.out$t <- t
    object.out$delta <- delta
    object.out$id <- cluster
    object.out$Lambda0 <- Lambda0
    object.out$logLik <- llike.obs
    object.out$x <- x
    object.out$dist <- dist
    object.out$dist.frail <- "MBS"
    object.out$tau <- .safe.num(tau.MBS(m.last))
  }
  object.out$vcov <- .vcov.ef(aux.se, function(q) Var_U(q), 1, names(object.out$coefficients), object.out$se)
  object.out$iter <- i - 1
  object.out$converged <- (dif <= prec)
  object.out
}
    frailtyGE <- function(formula, data, dist = "np", prec = 1e-04, 
        max.iter = 1000, part=NULL) {
        fail.cluster <- function(delta, indice) as.vector(rowsum(as.vector(delta), 
            indice, reorder = TRUE))
	vari.ge <- function(alpha){ (trigamma(1)-trigamma(alpha+1))/(digamma(alpha+1)-digamma(1))^2 }
	dg <- function(x) {-psigamma(x+1,2)/(digamma(x+1)-digamma(1))^2-2*trigamma(x+1)*(trigamma(1)-trigamma(x+1))/(digamma(x+1)-digamma(1))^3} #derivative of theta in relacion to alpha
      tau.GE.aux <- function(x, theta) {
	   eq.vari.ge=function(alpha, theta){vari.ge(alpha)-theta}
	   alpha=uniroot(eq.vari.ge, lower=0.00001, upper=40, theta=theta, extendInt="yes")$root
    	   y = digamma(alpha+1)-digamma(1)
    	   L = exp(lgamma(alpha+1) + lgamma(x/y+1) - lgamma(alpha+x/y+1))
	   aux = trigamma(x/y+1) - trigamma(alpha+x/y+1) + (digamma(x/y+1)-digamma(alpha+x/y+1))^2
	   x*L^2*aux/y^2
      }
	L.deriv<-function(alpha, s, n){
	   y = digamma(alpha+1)-digamma(1)
	   C <- function(x,i) {R = c(); for (j in 1:length(x)) R[j] = choose(i-1, x[j]-1); R}
	   g <- function(x) {RR=c(); for(j in 1:length(x)) RR[j] = psigamma(s/y+1,x[j]-1)-psigamma(alpha+s/y+1,x[j]-1); RR}
	   L_i = c(); L0 = exp(lgamma(alpha+1)+lgamma(s/y+1)-lgamma(alpha+s/y+1))
	   if(n==0){return(L0)}
	   L_i[1] = L0*g(1)/y
	   if (n>1)
	   {
	  	for (i in 2:n) L_i[i] = sum(c(C(1:(i-1),i)*L_i[(i-1):1]*g(1:(i-1))/y^(1:(i-1)), L0*g(i)/y^(i)))
	   }
	   L_i[n]
	}
	C.k.aux<-function(x, k, ri, bi, alpha){
		exp((ri+k)*log(x)-x*bi+(alpha-1)*log(1-exp(-x)))}
	C.k<-function(k, ri, bi, alpha){
		## log of int_0^Inf x^(ri+k) exp(-x*bi) (1-exp(-x))^(alpha-1) dx
		## (closed form through Beta-function moments, vectorized; see .lI.ge)
		.lI.ge(ri+k, bi, alpha)}
	C.k2.aux<-function(x, ri, bi, alpha){
		log1p(-exp(-x))*exp(ri*log(x)-x*bi+(alpha-1)*log(1-exp(-x)))}
	C.k2<-function(ri, bi, alpha){
		## conditional expectation E[log(1-exp(-W)) | data] (closed form; see .dlI.ge)
		.dlI.ge(ri, bi, alpha)}
	## log[(-1)^r L^(r)(s)] = log E[Z^r exp(-sZ)] (closed form, vectorized)
	lLr.ge <- function(s, alpha, r) {
		y = digamma(alpha+1)-digamma(1)
		log(alpha) - r*log(y) + .lI.ge(r, s/y+1, alpha)}
	tau.GE=function(theta) 4*integrate(tau.GE.aux,lower=0,upper=Inf,theta=theta, stop.on.error = FALSE)$value-1
          if (dist == "weibull" || dist == "gompertz" || dist == "loglogistic") {
	        observed.llike.0.ge.dist <- function(eta, t, delta, 
                ind, dist, part=NULL) {
                rho = eta[1]
                lambda = eta[2]
                alpha = eta[3]
                Lambda0 = H.base(t, lambda, rho, dist, part = part)
                log.lambda0 = h.base(t, lambda, rho, dist)
                r = fail.cluster(delta, ind)
                b = fail.cluster(Lambda0, ind) 
                P1 = lLr.ge(b, alpha, r)
                P2 = delta * log.lambda0
                -(sum(P1) + sum(P2))
          }
            observed.llike.ge.dist <- function(eta, t, delta, 
                x, ind, dist, part=NULL) {
                beta = eta[1:ncol(x)]
                rho = eta[ncol(x) + 1]
                lambda = eta[ncol(x) + 2]
                alpha = eta[ncol(x) + 3]
                Lambda0 = H.base(t, lambda, rho, dist, part = part)
                log.lambda0 = h.base(t, lambda, rho, dist)
                r = fail.cluster(delta, ind)
                b = fail.cluster(Lambda0 * exp(x %*% beta), ind)
                P1 = lLr.ge(b, alpha, r)
                P2 = delta * x %*% beta + delta * log.lambda0
                -(sum(P1) + sum(P2))
            }
            observed.llike.ge.dist.Q1.0 <- function(eta, alpha,
                w1, t, delta, x, ind, dist, part=NULL) {
                  rho = exp(eta[1])
                  lambda = exp(eta[2])
		    gamma = digamma(alpha+1)-digamma(1)
                Lambda0 = H.base(t, lambda, rho, dist, part = part)
                log.lambda0 = h.base(t, lambda, rho, dist)
                P1 = delta * log.lambda0 - w1[ind] * Lambda0 / gamma
                -sum(P1)
            }
            observed.llike.ge.dist.Q2.0 <- function(eta, rho=1, lambda,
                w1, w2, t, delta, x, ind, dist, part=NULL) {
                  alpha = eta
		    gamma = digamma(alpha+1)-digamma(1)
                Lambda0 = H.base(t, lambda, rho, dist, part = part)
                P1 = - w1[ind] * Lambda0 / gamma - delta * log(gamma)
		    P2 =  log(alpha) + alpha * w2
                -(sum(P1)+sum(P2))
            }		
            observed.llike.ge.dist.Q1 <- function(eta, alpha,
                w1, t, delta, x, ind, dist, part=NULL) {
                  beta = eta[1:ncol(x)]
                  rho = exp(eta[ncol(x) + 1])
                  lambda = exp(eta[ncol(x) + 2])
		    gamma = digamma(alpha+1)-digamma(1)
                Lambda0 = H.base(t, lambda, rho, dist, part = part)
                log.lambda0 = h.base(t, lambda, rho, dist)
                P1 = delta * x %*% beta + delta * log.lambda0 - 
                  w1[ind] * Lambda0 * exp(x %*% beta) / gamma
                -sum(P1)
            }
            observed.llike.ge.dist.Q2 <- function(eta, beta, rho=1, lambda,
                w1, w2, t, delta, x, ind, dist, part=NULL) {
                  alpha = eta
		    gamma = digamma(alpha+1)-digamma(1)
                Lambda0 = H.base(t, lambda, rho, dist, part = part)
                P1 = - w1[ind] * Lambda0 * exp(x %*% beta) / gamma - delta*log(gamma)
		    P2 = log(alpha) + alpha * w2
                -(sum(P1)+sum(P2))
            }
            m = length(t)
            alpha.last = 2
	   	theta.last = vari.ge(alpha.last)
            w1.last = rep(1, m)
            w2.last = rep(1, m)
            r = fail.cluster(delta, cluster)
            dif = 10
            i = 1
            rho.last = 1
            lambda.last = 1
            if (ncol(x) == 0) {
                ## starting values: Weibull fit without frailty
                sr.aux = survreg(Surv(t, delta) ~ 1, dist = "weibull")
                rho.last = unname(1/sr.aux$scale)
                lambda.last = unname(exp(-coef(sr.aux)[1]/sr.aux$scale))
                if (dist == "gompertz") { gs <- .gomp.start(t, delta, NULL, cluster); rho.last <- gs$rho; lambda.last <- gs$lambda }
                if (dist == "loglogistic") { gs <- .llog.start(t, delta, NULL, cluster); rho.last <- gs$rho; lambda.last <- gs$lambda }
                while (i <= max.iter & dif > prec) {
                  Lambda0.last = H.base(t, lambda.last, rho.last, dist)
			H0=fail.cluster(Lambda0.last, cluster)
			   bi = 1+H0/(digamma(alpha.last+1)-digamma(1)) 
  			C0=C.k(0, r, bi, alpha.last)
                  C1=C.k(1, r, bi, alpha.last)
                  C2=C.k2(r, bi, alpha.last)
                  w1.new = exp(C1 - C0)
			w2.new = C2
                  aux.1 = optim(c(log(rho.last), log(lambda.last)), 
                    observed.llike.ge.dist.Q1.0, method = "BFGS", 
                    alpha = alpha.last, w1 = w1.new, t = t, delta = delta, 
                    x = x, ind = ind, dist = dist)
                    rho.new = exp(aux.1$par[1])
                    lambda.new = exp(aux.1$par[2])
			alpha.new = .brent.log(observed.llike.ge.dist.Q2.0, 1e-03, 1e+06, w1 = w1.new, w2 = w2.new,
			  rho=rho.new, lambda=lambda.new, t=t, delta=delta, ind=ind, dist=dist)
			  theta.new = vari.ge(alpha.new) 
                  ## ECME: CM-steps on the observed log-likelihood (scale of the
                  ## baseline hazard, then frailty parameter); monotone in the likelihood
                  .ecme.env(observed.llike.0.ge.dist, c("rho.new", "lambda.new", "alpha.new"), scale = "lambda.new",
                    frail = c("alpha.new"), lower = c(0, 0, 1e-03), upper = c(Inf, Inf, 1e+06),
                    env = environment(), post = quote(theta.new <- vari.ge(alpha.new)), t = t, delta = delta, 
                  ind = cluster, dist = dist)
                  dif = max(abs(c(rho.last, lambda.last, theta.last) - 
                    		  c(rho.new, lambda.new, theta.new)))
                  theta.last = theta.new
                  rho.last = rho.new
                  lambda.last = lambda.new
                  alpha.last = alpha.new
                  w1.last = w1.new
                  w2.last = w2.new
                  i = i + 1
                }
                theta.last = theta.new = vari.ge(alpha.last)
                aux.se = .hessian.sc(observed.llike.0.ge.dist, x0 = c(rho.last, 
                  lambda.last, alpha.last), t = t, delta = delta, 
                  ind = cluster, dist = dist)
                se = sqrt(diag(.solve.sc(aux.se)))
        		se[length(se)] = se[length(se)] * abs(dg(alpha.last))
		    llike.obs = -observed.llike.0.ge.dist(c(rho.last, 
                  lambda.last, alpha.last), t = t, delta = delta, 
                  ind = cluster, dist = dist)
                para = c(rho.new, lambda.new, theta.new)
                names(para) = names(se) = c("rho", "lambda", 
                  "theta")
            }
            if (ncol(x) > 0) {
                cox.aux = survreg(Surv(t, delta) ~ x, dist = "weibull")
                beta.last = -coef(cox.aux)[-1]/cox.aux$scale
                lambda.last = exp(-coef(cox.aux)[1]/cox.aux$scale)
                rho.last = 1/cox.aux$scale
                if (dist == "gompertz") { gs <- .gomp.start(t, delta, x, cluster); beta.last <- gs$beta; rho.last <- gs$rho; lambda.last <- gs$lambda }
                if (dist == "loglogistic") { gs <- .llog.start(t, delta, x, cluster); beta.last <- gs$beta; rho.last <- gs$rho; lambda.last <- gs$lambda }
                while (i <= max.iter & dif > prec) {
                  Lambda0.last = H.base(t, lambda.last, rho.last, dist)
			   H0 = fail.cluster(Lambda0.last*exp(x%*%beta.last), cluster)
			   bi = 1+H0/(digamma(alpha.last+1)-digamma(1)) 
			C0=C.k(0, r, bi, alpha.last)
                  C1=C.k(1, r, bi, alpha.last)
                  C2=C.k2(r, bi, alpha.last)
                   w1.new = exp(C1 - C0)
			 w2.new = C2
                  aux.1 = optim(c(beta.last, log(rho.last), log(lambda.last)), 
                    observed.llike.ge.dist.Q1, method = "BFGS", 
                    alpha = alpha.last, w1 = w1.new, t = t, delta = delta, 
                    x = x, ind = ind, dist = dist)
                  beta.new = aux.1$par[1:ncol(x)]
                  rho.new = exp(aux.1$par[ncol(x) + 1])
                  lambda.new = exp(aux.1$par[ncol(x) + 2])
			alpha.new = .brent.log(observed.llike.ge.dist.Q2, 1e-03, 1e+06, w1 = w1.new, w2 = w2.new, 
				rho=rho.new, lambda=lambda.new, beta=beta.new, t=t, delta=delta, x=x, ind=ind, dist=dist)
			theta.new = vari.ge(alpha.new)
                  ## ECME: CM-steps on the observed log-likelihood (scale of the
                  ## baseline hazard, then frailty parameter); monotone in the likelihood
                  .ecme.env(observed.llike.ge.dist, c("beta.new", "rho.new", "lambda.new", "alpha.new"), scale = "lambda.new",
                    frail = c("alpha.new"), lower = c(-Inf, 0, 0, 1e-03), upper = c(Inf, Inf, Inf, 1e+06),
                    env = environment(), post = quote(theta.new <- vari.ge(alpha.new)), t = t, 
                  x = x, delta = delta, ind = cluster, dist = dist)
                  dif = max(abs(c(beta.last, rho.last, lambda.last, theta.last) - 
					  c(beta.new, rho.new, lambda.new, theta.new)))
                  beta.last = beta.new
                  theta.last = theta.new
                  rho.last = rho.new
                  lambda.last = lambda.new
			alpha.last = alpha.new
                  w1.last = w1.new
                  w2.last = w2.new
                  i = i + 1
                }
                theta.last = theta.new = vari.ge(alpha.last)
                aux.se = .hessian.sc(observed.llike.ge.dist, x0 = c(beta.last, 
                  rho.last, lambda.last, alpha.last), t = t, 
                  x = x, delta = delta, ind = cluster, dist = dist)
                se = sqrt(diag(.solve.sc(aux.se)))
			se[length(se)] = se[length(se)] * abs(dg(alpha.last))
                llike.obs = -observed.llike.ge.dist(c(beta.last, 
                  rho.last, lambda.last, alpha.last), t = t, 
                  x = x, delta = delta, ind = cluster, dist = dist)
                para = c(beta.new, rho.new, lambda.new, theta.new)
                names(para) = names(se) = c(colnames(x), "rho", 
                  "lambda", "theta")
            }
            object.out <- list(coefficients = para, se = se, 
                z = w1.new/(digamma(alpha.new+1)-digamma(1)), 
                z1 = w1.new/(digamma(alpha.new+1)-digamma(1)))
            class(object.out) <- "extrafrail"
            object.out$t <- t
            object.out$delta <- delta
            object.out$id <- cluster
            object.out$x <- x
            object.out$dist <- dist
            object.out$dist.frail <- "GE"
            object.out$tau <- .safe.num(tau.GE(theta.last))
            object.out$logLik <- llike.obs
        }
#----------------------------------------------------
# BASELINE PE O EXP
#----------------------------------------------------
	if (dist == "pe" | dist=="exponential") {
		 dist.aux="pe"
		if(dist=="exponential"){dist="pe"; part=0; dist.aux="exponential"}
            observed.llike.0.ge.dist <- function(eta, t, delta, 
                ind, dist, part=NULL) {
                lambda = eta[1:length(part)]
                alpha = eta[length(part)+1]
                Lambda0 = H.base(t, lambda=lambda, dist=dist, part=part)
                log.lambda0 = h.base(t, lambda=lambda, dist=dist, part=part)
                r = fail.cluster(delta, ind)
                b = fail.cluster(Lambda0, ind)
                P1 = lLr.ge(b, alpha, r)
                P2 = delta * log.lambda0
                -(sum(P1) + sum(P2))
            }
            observed.llike.ge.dist <- function(eta, t, delta, 
                x, ind, dist, part=NULL) {
                beta = eta[1:ncol(x)]
                lambda = eta[ncol(x)+1:length(part)]
                alpha = eta[ncol(x) + length(part) + 1]
                Lambda0 = H.base(t, lambda=lambda, dist=dist, part=part)
                log.lambda0 = h.base(t, lambda=lambda, dist=dist, part=part)
                r = fail.cluster(delta, ind)
                b = fail.cluster(Lambda0 * exp(x %*% beta), ind)
                P1 = lLr.ge(b, alpha, r)
                P2 = delta * x %*% beta + delta * log.lambda0
                -(sum(P1) + sum(P2))
            }
            observed.llike.ge.dist.Q1.0 <- function(eta, alpha,
                w1, t, delta, x, ind, dist, part=NULL) {
                  lambda = exp(eta[1:length(part)])
		    gamma = digamma(alpha+1)-digamma(1)
                Lambda0 = H.base(t, lambda=lambda, dist=dist, part=part)
                log.lambda0 = h.base(t, lambda=lambda, dist=dist, part=part)
                P1 = delta * log.lambda0 - w1[ind] * Lambda0 / gamma
                -sum(P1)
            }
            observed.llike.ge.dist.Q2.0 <- function(eta, rho=1, lambda,
                w1, w2, t, delta, x, ind, dist, part=NULL) {
                  alpha = eta
		    gamma = digamma(alpha+1)-digamma(1)
                Lambda0 = H.base(t, lambda, rho, dist, part = part)
                P1 = - w1[ind] * Lambda0 / gamma - delta * log(gamma)
		    P2 =  log(alpha) + alpha * w2
                -(sum(P1)+sum(P2))
            }		
            observed.llike.ge.dist.Q1 <- function(eta, alpha,
                w1, t, delta, x, ind, dist, part=NULL) {
                  beta = eta[1:ncol(x)]
                  lambda = exp(eta[ncol(x)+1:length(part)])
		    gamma = digamma(alpha+1)-digamma(1)
    		    Lambda0 = H.base(t, lambda=lambda, dist=dist, part=part)
                log.lambda0 = h.base(t, lambda=lambda, dist=dist, part=part)
                P1 = delta * x %*% beta + delta * log.lambda0 - 
              	w1[ind] * Lambda0 * exp(x %*% beta) / gamma
                -sum(P1)
            }
            observed.llike.ge.dist.Q2 <- function(eta, beta, rho=1, lambda,
                w1, w2, t, delta, x, ind, dist, part=NULL) {
                  alpha = eta
		    gamma = digamma(alpha+1)-digamma(1)
                Lambda0 = H.base(t, lambda, rho, dist, part = part)
                P1 = - w1[ind] * Lambda0 * exp(x %*% beta) / gamma - delta*log(gamma)
		    P2 = log(alpha) + alpha * w2
                -(sum(P1)+sum(P2))
            }
            m = length(t)
		alpha.last=2
            theta.last = vari.ge(alpha.last)
            w1.last = rep(1, m)
            w2.last = rep(1, m)
            r = fail.cluster(delta, cluster)
            dif = 10
            i = 1
            lambda.last = rep(1/mean(t), length(part))
            if (ncol(x) == 0) {
                ## starting values: piecewise exponential fit without frailty
                lambda.last = .pe.start(t, delta, part, 0)
                while (i <= max.iter & dif > prec) {
                  Lambda0.last = H.base(t, lambda=lambda.last, dist=dist, part=part)
                  H0=fail.cluster(Lambda0.last, cluster)
			   bi = 1+H0/(digamma(alpha.last+1)-digamma(1)) 
  			C0=C.k(0, r, bi, alpha.last)
                  C1=C.k(1, r, bi, alpha.last)
                  C2=C.k2(r, bi, alpha.last)
                  w1.new = exp(C1 - C0)
			w2.new = C2
                  aux.1 = optim(log(lambda.last), 
                    observed.llike.ge.dist.Q1.0, method = "BFGS", 
                    w1 = w1.new, t = t, delta = delta, alpha = alpha.last,
                    x = x, ind = ind, dist = dist, part = part)
                    lambda.new = exp(aux.1$par)
			  alpha.new = .brent.log(observed.llike.ge.dist.Q2.0, 1e-03, 1e+06, w1 = w1.new, w2 = w2.new,
			  lambda = lambda.new, t = t, delta = delta, ind = ind, dist = dist, part = part)
			  theta.new = vari.ge(alpha.new) 				
                  ## ECME: CM-steps on the observed log-likelihood (scale of the
                  ## baseline hazard, then frailty parameter); monotone in the likelihood
                  .ecme.env(observed.llike.0.ge.dist, c("lambda.new", "alpha.new"), scale = "lambda.new",
                    frail = c("alpha.new"), lower = c(0, 1e-03), upper = c(Inf, 1e+06),
                    env = environment(), post = quote(theta.new <- vari.ge(alpha.new)), t = t, delta = delta, 
                ind = cluster, dist = dist, part=part)
                  dif = max(abs(c(lambda.last, theta.last) - 
                    		  c(lambda.new, theta.new)))
                  theta.last = theta.new
                  lambda.last = lambda.new
			alpha.last = alpha.new
                  w1.last = w1.new
                  w2.last = w2.new
                  i = i + 1
                }
                theta.last = theta.new = vari.ge(alpha.last)
                aux.se = .hessian.sc(observed.llike.0.ge.dist, x0 = c(lambda.last, 
		       alpha.last), t = t, delta = delta, 
                ind = cluster, dist = dist, part=part)
                se = sqrt(diag(.solve.sc(aux.se)))
                llike.obs = -observed.llike.0.ge.dist(c(lambda.last, alpha.last), t = t, delta = delta, 
                   ind = cluster, dist = dist, part=part)	
			 se[length(se)] = se[length(se)] * abs(dg(alpha.last))
                para = c(lambda.new, theta.new)
                names(para) = names(se) = c(paste("lambda",1:length(part),sep=""), "theta")
                if(dist.aux=="exponential") names(para) = names(se) = c("lambda", "theta")
            }
            if (ncol(x) > 0) {
                cox.aux = survreg(Surv(t, delta) ~ x, dist = "weibull")
                beta.last = -coef(cox.aux)[-1]/cox.aux$scale
                lambda.last = rep(exp(-coef(cox.aux)[1]/cox.aux$scale), length(part))
              ## starting values: piecewise exponential fit without frailty
              lambda.last = .pe.start(t, delta, part, c(x %*% beta.last))
              while (i <= max.iter & dif > prec) {
                  Lambda0.last = H.base(t, lambda=lambda.last, dist=dist, part=part)
			H0=fail.cluster(Lambda0.last*exp(x%*%beta.last), cluster)
			   bi = 1+H0/(digamma(alpha.last+1)-digamma(1)) 
		     C0=C.k(0, r, bi, alpha.last)
                  C1=C.k(1, r, bi, alpha.last)
                  C2=C.k2(r, bi, alpha.last)
                   w1.new = exp(C1 - C0)
		      w2.new = C2
                  aux.1 = optim(c(beta.last, log(lambda.last)), 
                    observed.llike.ge.dist.Q1, method = "BFGS", 
                    w1 = w1.new, t = t, delta = delta, alpha = alpha.last,
                    x = x, ind = ind, dist = dist, part=part)
                  beta.new = aux.1$par[1:ncol(x)]
                    lambda.new = exp(aux.1$par[ncol(x) + 1:length(part)])
                    alpha.new = .brent.log(observed.llike.ge.dist.Q2, 1e-03, 1e+06, w1 = w1.new, w2 = w2.new, 
				lambda=lambda.new, beta=beta.new, t=t, delta=delta, x=x, ind=ind, dist=dist, part=part)	
		        theta.new = vari.ge(alpha.new)
                  ## ECME: CM-steps on the observed log-likelihood (scale of the
                  ## baseline hazard, then frailty parameter); monotone in the likelihood
                  .ecme.env(observed.llike.ge.dist, c("beta.new", "lambda.new", "alpha.new"), scale = "lambda.new",
                    frail = c("alpha.new"), lower = c(-Inf, 0, 1e-03), upper = c(Inf, Inf, 1e+06),
                    env = environment(), post = quote(theta.new <- vari.ge(alpha.new)), t = t, 
                  x = x, delta = delta, ind = cluster, dist = dist, part=part)
                  dif = max(abs(c(beta.last, lambda.last, theta.last) - 
					  c(beta.new, lambda.new, theta.new)))
                  beta.last = beta.new
                  theta.last = theta.new
                  lambda.last = lambda.new
			alpha.last = alpha.new
                  w1.last = w1.new
                  w2.last = w2.new
                  i = i + 1
                }
                theta.last = theta.new = vari.ge(alpha.last)
                aux.se = .hessian.sc(observed.llike.ge.dist, x0 = c(beta.last, 
                  lambda.last, alpha.last), t = t, 
                  x = x, delta = delta, ind = cluster, dist = dist, part=part)
                se = sqrt(diag(.solve.sc(aux.se)))
			se[length(se)] = se[length(se)] * abs(dg(alpha.last))
                llike.obs = -observed.llike.ge.dist(c(beta.last, 
                  lambda.last, alpha.last), t = t, 
                  x = x, delta = delta, ind = cluster, dist = dist, part=part)
			para = c(beta.last, lambda.last, theta.last)
                names(para) = names(se) = c(colnames(x), paste("lambda",1:length(part),sep=""), "theta")
		if(dist.aux=="exponential") names(para) = names(se) = c(colnames(x), "lambda", "theta")
            }
            object.out <- list(coefficients = para, se = se, 
                z = w1.new/(digamma(alpha.new+1)-digamma(1)), 
                z1 = w1.new/(digamma(alpha.new+1)-digamma(1)))
            class(object.out) <- "extrafrail"
            object.out$t <- t
            object.out$delta <- delta
            object.out$id <- cluster
            object.out$x <- x
            object.out$dist <- dist.aux
            object.out$dist.frail <- "GE"
            object.out$tau <- .safe.num(tau.GE(theta.last))
            object.out$logLik <- llike.obs
	    if(dist.aux=="pe") object.out$part <- part
        }
#----------------------------------------------------
# BASELINE NP
#----------------------------------------------------
	## Nonparametric baseline. Lambda0 is estimated by the Breslow estimator
        ## (jumps at the observed failure times) with the log of the current
        ## frailty predictions as offset (M1-step via coxph). The reported
        ## log-likelihood is the profile (NPMLE) log-likelihood
        ## l(beta, theta) = sum_i log[(-1)^r_i L^(r_i)(s_i)] + sum delta*x'beta
        ##                 + sum_k d_k log(dLambda0(t_k)),
        ## obtained by replacing Lambda0 by its Breslow estimate. It can be used
        ## to compare frailty distributions fitted with the same nonparametric
        ## baseline (AIC), but it is not comparable with the log-likelihood of
        ## models with a parametric baseline. Standard errors are obtained from
        ## the Hessian of the profile log-likelihood (see .np.profile.hess). For
        ## H0: theta = 0 (boundary of the parameter space) the LRT statistic has
        ## asymptotic null distribution 0.5*chi2(0) + 0.5*chi2(1). The algorithm is
        ## an ECME: after the coxph step, the scale of the Breslow estimator and
        ## the frailty parameter(s) are updated by maximizing this profile
        ## log-likelihood (see .ecme.np.env).
        if (dist == "np") {
            observed.llike.0.ge <- function(eta, t, delta, ind, 
                cox.aux, pc = FALSE) {
                alpha = eta
                Lambda0 = cumhazard.basal(t, cox.aux)
                r = fail.cluster(delta, ind)
                b = fail.cluster(Lambda0, ind)
                P1 = lLr.ge(b, alpha, r)
                if (pc) return(P1)
                -sum(P1)
            }
            observed.llike.ge <- function(eta, t, delta, x, ind, 
                cox.aux, pc = FALSE) {
                alpha = eta[length(eta)]
                beta = eta[-length(eta)]
                Lambda0 = cumhazard.basal(t, cox.aux)
                r = fail.cluster(delta, ind)
                b = fail.cluster(Lambda0 * exp(x %*% beta), ind)
                P1 = lLr.ge(b, alpha, r)
                P2 = delta * x %*% beta
                if (pc) return(P1)
                -(sum(P1) + sum(P2))
            }
            cumhazard.basal <- function(t, coxph.object) .breslow(t, 
                delta, coxph.object$lp.full)
            observed.llike.ge.Q2.0 <- function(eta, Lambda0,
                w1, w2, t, delta, x, ind, dist, part=NULL) {
                  alpha = eta
		    gamma = digamma(alpha+1)-digamma(1)
                P1 = - w1[ind] * Lambda0 / gamma - delta * log(gamma)
		    P2 =  log(alpha) + alpha * w2
                -(sum(P1)+sum(P2))
            }	
            observed.llike.ge.Q2 <- function(eta, beta, Lambda0,
                w1, w2, t, delta, x, ind, dist, part=NULL) {
                  alpha = eta
		    gamma = digamma(alpha+1)-digamma(1)
                P1 = - w1[ind] * Lambda0 * exp(x %*% beta) / gamma - delta*log(gamma)
		    P2 = log(alpha) + alpha * w2
                -(sum(P1)+sum(P2))
            }
            m = length(t)
		alpha.last=2
            theta.last = vari.ge(alpha.last)
            w1.last = rep(1, m)
            w2.last = rep(1, m)
            r = fail.cluster(delta, cluster)
            dif = 10
            i = 1
            if (ncol(x) == 0) {
                while (i <= max.iter & dif > prec) {
                  cox.aux = coxph(Surv(t, delta) ~ offset(log(w1.last[cluster]/(digamma(alpha.last+1)-digamma(1)))))
                  cox.aux$lp.full = log(w1.last[cluster]/(digamma(alpha.last+1)-digamma(1)))
                  ## ECME: CM-steps on the observed (profile) log-likelihood: scale of
                  ## the Breslow estimator, then frailty parameter(s)
                  .ecme.np.env(observed.llike.0.ge, beta = FALSE, frail = c("alpha.last"),
                    lower = c(1e-03), upper = c(1e+06), env = environment(),
                    post = quote(theta.last <- vari.ge(alpha.last)), t = t, delta = delta, ind = cluster)
                  Lambda0.new = cumhazard.basal(t, cox.aux)
                  H0 = fail.cluster(Lambda0.new, cluster)
			   bi = 1+H0/(digamma(alpha.last+1)-digamma(1)) 
			C0=C.k(0, r, bi, alpha.last)
                  C1=C.k(1, r, bi, alpha.last)
                  C2=C.k2(r, bi, alpha.last)
                  w1.new = exp(C1 - C0)
			w2.new = C2
			alpha.new = .brent.log(observed.llike.ge.Q2.0, 1e-03, 1e+06, w1 = w1.new, w2 = w2.new,
			  Lambda0=Lambda0.new, t=t, delta=delta, ind=ind, dist=dist)
			theta.new=vari.ge(alpha.new)
                  ## the frailty parameter(s) of this iteration are the ECME ones
                  alpha.new = alpha.last
                  theta.new = vari.ge(alpha.new)
                  dif = abs(theta.last - theta.new)
                  dif = max(dif, .ecme.dif)
                  theta.last = theta.new
			alpha.last = alpha.new
                  w1.last = w1.new
                  w2.last = w2.new
                  i = i + 1
                }
                aux.se = .np.profile.hess(observed.llike.0.ge, x0 = c(alpha.last), nb = 0, env = environment(), 
                  t = t, delta = delta, ind = cluster)
                llike.obs = -observed.llike.0.ge(c(alpha.last), 
                  t = t, delta = delta, ind = cluster, cox.aux = cox.aux) + 
                  .breslow.jump.ll(t, delta, cox.aux$lp.full)
                se = sqrt(diag(.solve.sc(aux.se)))
			se[length(se)] = se[length(se)] * abs(dg(alpha.last))
			para = c(theta.new)
                names(para) = names(se) = "theta"
            }
            if (ncol(x) > 0) {
                cox.aux = coxph(Surv(t, delta) ~ x)
                beta.last = coef(cox.aux)
                while (i <= max.iter & dif > prec) {
                  cox.aux = coxph(Surv(t, delta) ~ x + offset(log(w1.last[cluster]/(digamma(alpha.last+1)-digamma(1)))))
                  cox.aux$lp.full = c(x %*% coef(cox.aux)) + log(w1.last[cluster]/(digamma(alpha.last+1)-digamma(1)))
                  beta.new = coef(cox.aux)
                  ## ECME: CM-steps on the observed (profile) log-likelihood: scale of
                  ## the Breslow estimator, then frailty parameter(s)
                  .ecme.np.env(observed.llike.ge, beta = TRUE, frail = c("alpha.last"),
                    lower = c(1e-03), upper = c(1e+06), env = environment(),
                    post = quote(theta.last <- vari.ge(alpha.last)), t = t, delta = delta, x = x, ind = cluster)
                  Lambda0.new = cumhazard.basal(t, cox.aux)
                  H0 = fail.cluster(Lambda0.new*exp(x%*%beta.new), cluster)
			   bi = 1+H0/(digamma(alpha.last+1)-digamma(1)) 
			C0=C.k(0, r, bi, alpha.last)
                  C1=C.k(1, r, bi, alpha.last)
                  C2=C.k2(r, bi, alpha.last)
                  w1.new = exp(C1 - C0)
			w2.new = C2
			alpha.new = .brent.log(observed.llike.ge.Q2, 1e-03, 1e+06, w1 = w1.new, w2 = w2.new,
			  beta=beta.new, Lambda0=Lambda0.new, t=t, delta=delta, ind=ind, dist=dist, x=x)
			theta.new=vari.ge(alpha.new)
                  ## the frailty parameter(s) of this iteration are the ECME ones
                  alpha.new = alpha.last
                  theta.new = vari.ge(alpha.new)
                  dif = max(abs(c(beta.last, theta.last) - c(beta.new, 
                    theta.new)))
                  dif = max(dif, .ecme.dif)
                  beta.last = beta.new
                  theta.last = theta.new
			alpha.last=alpha.new
                  w1.last = w1.new
                  w2.last = w2.new
                  i = i + 1
                }
                aux.se = .np.profile.hess(observed.llike.ge, x0 = c(beta.last, 
                  alpha.last), nb = ncol(x), env = environment(), t = t, delta = delta, x = x, ind = cluster)
                llike.obs = -observed.llike.ge(c(beta.last, 
                  alpha.last), t = t, delta = delta, x = x, ind = cluster, 
                  cox.aux = cox.aux) + 
                  .breslow.jump.ll(t, delta, cox.aux$lp.full)
                se = sqrt(diag(.solve.sc(aux.se)))
			se[length(se)] = se[length(se)] * abs(dg(alpha.last))
			para = c(beta.new, theta.new)
                names(para) = names(se) = c(colnames(x), "theta")
            }
            bb = list(time = sort(unique(t)))
            bb$hazard = .breslow(t, delta, cox.aux$lp.full, at = bb$time)
            Lambda0 = cbind(bb$time, bb$hazard)
            colnames(Lambda0) = c("time", "hazard")
            object.out <- list(coefficients = para, se = se, 
                z = w1.new/(digamma(alpha.new+1)-digamma(1)), 
                z1 = w1.new/(digamma(alpha.new+1)-digamma(1)))
            class(object.out) <- "extrafrail"
            object.out$t <- t
            object.out$delta <- delta
            object.out$id <- cluster
            object.out$Lambda0 <- Lambda0
            object.out$logLik <- llike.obs
            object.out$x <- x
            object.out$dist <- dist
            object.out$dist.frail <- "GE"
            object.out$tau <- .safe.num(tau.GE(theta.last))
        }
        object.out$vcov <- .vcov.ef(aux.se, function(q) vari.ge(q), 1, names(object.out$coefficients), object.out$se)
        object.out$iter <- i - 1
        object.out$converged <- (dif <= prec)
        object.out
    }
frailtyJSW <- function(formula, data, dist = "np", prec = 1e-04, 
        max.iter = 1000, part = NULL) {
	Var_U <- function(p,gamma) {gamma*(1-gamma)*(1+(1-gamma)*(3-p)/gamma)/p}
	g_U <- function(p, gamma) {
		  A <- (1 - gamma)
		  B <- gamma + A * (3 - p)
		  B_prime <- -A
		 term1 <- -B
	  	term2 <- A * (p - 2)
		  return(c(A * ((B_prime * p - B) / (p^2)),(term1 + term2) / p))
		}
        prof.JSW <- function(psi, z, w, y) {            
		p=plogis(psi[1])
		gamma=plogis(psi[2])
            ll = -0.5*(p*z/(1-gamma)+p*gamma^2*w/(1-gamma))+y*(log(p)-log(gamma))+
			(1-y)*log1p(-p)+0.5*(log(p)+2*log(gamma)-log1p(-gamma))+p*gamma/(1-gamma)
            -sum(ll)
        }
        fail.cluster <- function(delta, indice) as.vector(rowsum(as.vector(delta), 
            indice, reorder = TRUE))
        tau.JSW <- function(p, gamma) {
            aux.int <- function(x, p, gamma) {
		h<-1-p+p*(1+2*(1-gamma)*x/p)^(-1/2)
		g1<--gamma*(1+2*(1-gamma)*x/p)^(-1/2)-((1-gamma)/h)*(1+2*(1-gamma)*x/p)^(-3/2)
		g2<-(gamma*(1-gamma)/p)*(1+2*(1-gamma)*x/p)^(-3/2)+(3*(1-gamma)^2/(p*h))*(1+2*(1-gamma)*x/p)^(-5/2)-((1-gamma)/h)^2*(1+2*(1-gamma)*x/p)^(-3)
		w<-(p*gamma/(1-gamma))*(1-(1+2*(1-gamma)*x/p)^(1/2))
                L.z <- h*exp(w)
                x * L.z^2 * (g2+g1^2)
            }
            4 * integrate(aux.int, lower = 0, upper = Inf, p=p, gamma=gamma)$value - 1
        }
        if (dist == "weibull" || dist == "gompertz" || dist == "loglogistic") {
            observed.llike.0.jsw.dist <- function(eta, t, delta, 
                ind, part = NULL) {
                rho = eta[1]
                lambda = eta[2]
                p = eta[3]
			gamma = eta[4]
                Lambda0 = H.base(t, lambda, rho, dist)
                log.lambda0 = h.base(t, lambda, rho, dist)
		    r = fail.cluster(delta, ind)
		    A = fail.cluster(Lambda0, ind)
		    a=2*A+p/(1-gamma)
		    b=p*gamma^2/(1-gamma)
		    nu.1=r-1/2
		    nu.2=r+1/2
		    aux1=2*(1-p)*besselK(sqrt(a*b),nu=nu.1,expon.scaled=TRUE)*(b/a)^(nu.1/2)
		    aux2=2*(p/gamma)*besselK(sqrt(a*b),nu=nu.2,expon.scaled=TRUE)*(b/a)^(nu.2/2)
		    P1 = 0.5*(log(p)+2*log(gamma)-log(2*pi)-log1p(-gamma))+p*gamma/(1-gamma)+log(aux1+aux2)-sqrt(a*b)
                P2 = delta * log.lambda0
                -(sum(P1) + sum(P2))
            }
            observed.llike.jsw.dist <- function(eta, t, delta, 
                x, ind, part = NULL) {
                beta = eta[1:ncol(x)]
                rho = eta[ncol(x) + 1]
                lambda = eta[ncol(x) + 2]
                p = eta[ncol(x) + 3]
                gamma = eta[ncol(x) + 4]
                Lambda0 = H.base(t, lambda, rho, dist)
                log.lambda0 = h.base(t, lambda, rho, dist)
		    r = fail.cluster(delta, ind)
		    A = fail.cluster(Lambda0*exp(x %*% beta), ind)
		    a=2*A+p/(1-gamma)
		    b=p*gamma^2/(1-gamma)
		    nu.1=r-1/2
		    nu.2=r+1/2
		    aux1=2*(1-p)*besselK(sqrt(a*b),nu=nu.1,expon.scaled=TRUE)*(b/a)^(nu.1/2)
		    aux2=2*(p/gamma)*besselK(sqrt(a*b),nu=nu.2,expon.scaled=TRUE)*(b/a)^(nu.2/2)
		    P1 = 0.5*(log(p)+2*log(gamma)-log(2*pi)-log1p(-gamma))+p*gamma/(1-gamma)+log(aux1+aux2)-sqrt(a*b)
                P2 = delta * x %*% beta + delta * log.lambda0
                -(sum(P1) + sum(P2))
            }
            observed.llike.jsw.dist.Q1.0 <- function(eta, 
                z, t, delta, x, ind, dist, part = NULL) {
                rho = exp(eta[1])
                lambda = exp(eta[2])
                Lambda0 = H.base(t, lambda, rho, dist)
                log.lambda0 = h.base(t, lambda, rho, dist)
                P1 = delta * log.lambda0 - z[ind] * Lambda0
                -sum(P1)
            }
            observed.llike.jsw.dist.Q1 <- function(eta, 
                z, t, delta, x, ind, dist, part = NULL) {
                beta = eta[1:ncol(x)]
                rho = exp(eta[ncol(x) + 1])
                lambda = exp(eta[ncol(x) + 2])
                Lambda0 = H.base(t, lambda, rho, dist)
                log.lambda0 = h.base(t, lambda, rho, dist)
                P1 = delta * x %*% beta + delta * log.lambda0 - 
                  z[ind] * Lambda0 * exp(x %*% beta)
                -sum(P1)
            }
            mm = length(t)
            p.last = .jsw.start()[1]
            gamma.last = .jsw.start()[2]
            z.last = rep(1, mm)
            w.last = rep(1, mm)
            y.last = rep(0.5, mm)
            dif = 10
            i = 1
            rho.last = 1
            lambda.last = 1
            if (ncol(x) == 0) {
                ## starting values: Weibull fit without frailty
                sr.aux = survreg(Surv(t, delta) ~ 1, dist = "weibull")
                rho.last = unname(1/sr.aux$scale)
                lambda.last = unname(exp(-coef(sr.aux)[1]/sr.aux$scale))
                if (dist == "gompertz") { gs <- .gomp.start(t, delta, NULL, cluster); rho.last <- gs$rho; lambda.last <- gs$lambda }
                if (dist == "loglogistic") { gs <- .llog.start(t, delta, NULL, cluster); rho.last <- gs$rho; lambda.last <- gs$lambda }
                while (i <= max.iter & dif > prec) {
                  Lambda0.last = H.base(t, lambda.last, rho.last, 
                    dist)
			r = fail.cluster(delta, ind)
			A = fail.cluster(Lambda0.last, ind)
		      a=2*A+p.last/(1-gamma.last)
		      b=p.last*gamma.last^2/(1-gamma.last)
		      r.0=r-1/2
		      r.1=r+1/2
                  xi0.aux = (1-p.last)*besselK(sqrt(a*b), nu=r.0, expon.scaled = TRUE)*(a/b)^(-r.0/2)
                  xi1.aux = (p.last/gamma.last)*besselK(sqrt(a*b), nu=r.1, expon.scaled = TRUE)*(a/b)^(-r.1/2)
                  nu.aux = xi1.aux/(xi0.aux + xi1.aux)
                  y.new = nu.aux
                  z.new = sqrt(b/a)*((1-nu.aux)*besselK(sqrt(a*b), nu=r.0+1, expon.scaled = TRUE)/besselK(sqrt(a*b), nu=r.0, expon.scaled = TRUE)+nu.aux*besselK(sqrt(a*b), nu=r.1+1, expon.scaled = TRUE)/besselK(sqrt(a*b), nu=r.1, expon.scaled = TRUE))
                  w.new = sqrt(a/b)*((1-nu.aux)*besselK(sqrt(a*b), nu=r.0+1, expon.scaled = TRUE)/besselK(sqrt(a*b), nu=r.0, expon.scaled = TRUE)+nu.aux*besselK(sqrt(a*b), nu=r.1+1, expon.scaled = TRUE)/besselK(sqrt(a*b), nu=r.1, expon.scaled = TRUE))-(2/b)*((1-nu.aux)*r.0+nu.aux*r.1)
                  aux.1 = optim(c(log(rho.last), log(lambda.last)), 
                    observed.llike.jsw.dist.Q1.0, method = "BFGS", 
                    z = z.new, t = t, delta = delta, 
                    x = x, ind = ind, dist = dist)
                  rho.new = exp(aux.1$par[1])
                  lambda.new = exp(aux.1$par[2])
                  aux.new = optim(qlogis(c(p.last,gamma.last)),prof.JSW, 
			z = z.new, w=w.new, y = y.new, method = "BFGS")$par
			p.new=plogis(aux.new[1])
			gamma.new=plogis(aux.new[2])
                  ## ECME: CM-steps on the observed log-likelihood (scale of the
                  ## baseline hazard, then frailty parameter); monotone in the likelihood
                  .ecme.env(observed.llike.0.jsw.dist, c("rho.new", "lambda.new", "p.new", "gamma.new"), scale = "lambda.new",
                    frail = c("p.new", "gamma.new"), lower = c(0, 0, 1e-06, 1e-06), upper = c(Inf, Inf, 0.999999, 0.999999),
                    env = environment(), post = NULL, t = t, delta = delta, 
                  ind = cluster)
                  dif = max(abs(c(rho.last, lambda.last, p.last, gamma.last) - 
                    c(rho.new, lambda.new, p.new, gamma.new)))
                  dif = max(dif, abs(Var_U(p.last, gamma.last) - Var_U(p.new, gamma.new)))
                  p.last = p.new
                  gamma.last = gamma.new
                  rho.last = rho.new
                  lambda.last = lambda.new
                  y.last = y.new
			z.last = z.new
			w.last = w.new
                  i = i + 1
                }
                aux.se = .hessian.sc(observed.llike.0.jsw.dist, x0 = c(rho.last, 
                  lambda.last, p.last, gamma.last), t = t, delta = delta, 
                  ind = cluster)
                se = sqrt(diag(.solve.sc(aux.se)))
			der.var=matrix(g_U(p.new, gamma.new),ncol=1)
			se[length(se)] = sqrt(t(der.var)%*%.solve.sc(aux.se)[length(se)-1:0,length(se)-1:0]%*%der.var)
			se[length(se)-1:0]=se[length(se)-0:1]
                llike.obs = -observed.llike.0.jsw.dist(c(rho.last, 
                  lambda.last, p.last, gamma.last), t = t, delta = delta, 
                  ind = cluster)
                para = c(rho.new, lambda.new, Var_U(p.new, gamma.new), p.new)
                names(para) = names(se) = c("rho", "lambda", 
                  "theta", "p")
            }
            if (ncol(x) > 0) {
                cox.aux = survreg(Surv(t, delta) ~ x, dist = "weibull")
                beta.last = -coef(cox.aux)[-1]/cox.aux$scale
                lambda.last = exp(-coef(cox.aux)[1]/cox.aux$scale)
                rho.last = 1/cox.aux$scale
                if (dist == "gompertz") { gs <- .gomp.start(t, delta, x, cluster); beta.last <- gs$beta; rho.last <- gs$rho; lambda.last <- gs$lambda }
                if (dist == "loglogistic") { gs <- .llog.start(t, delta, x, cluster); beta.last <- gs$beta; rho.last <- gs$rho; lambda.last <- gs$lambda }
                while (i <= max.iter & dif > prec) {
                  Lambda0.last = H.base(t, lambda.last, rho.last, 
                    dist)
			r = fail.cluster(delta, ind)
			A = fail.cluster(Lambda0.last*exp(x %*% beta.last), ind)
		      a=2*A+p.last/(1-gamma.last)
		      b=p.last*gamma.last^2/(1-gamma.last)
		      r.0=r-1/2
		      r.1=r+1/2
                  xi0.aux = (1-p.last)*besselK(sqrt(a*b), nu=r.0, expon.scaled = TRUE)*(a/b)^(-r.0/2)
                  xi1.aux = (p.last/gamma.last)*besselK(sqrt(a*b), nu=r.1, expon.scaled = TRUE)*(a/b)^(-r.1/2)
                  nu.aux = xi1.aux/(xi0.aux + xi1.aux)
                  y.new = nu.aux
                  z.new = sqrt(b/a)*((1-nu.aux)*besselK(sqrt(a*b), nu=r.0+1, expon.scaled = TRUE)/besselK(sqrt(a*b), nu=r.0, expon.scaled = TRUE)+nu.aux*besselK(sqrt(a*b), nu=r.1+1, expon.scaled = TRUE)/besselK(sqrt(a*b), nu=r.1, expon.scaled = TRUE))
                  w.new = sqrt(a/b)*((1-nu.aux)*besselK(sqrt(a*b), nu=r.0+1, expon.scaled = TRUE)/besselK(sqrt(a*b), nu=r.0, expon.scaled = TRUE)+nu.aux*besselK(sqrt(a*b), nu=r.1+1, expon.scaled = TRUE)/besselK(sqrt(a*b), nu=r.1, expon.scaled = TRUE))-(2/b)*((1-nu.aux)*r.0+nu.aux*r.1)
                  aux.1 = optim(c(beta.last, log(rho.last), log(lambda.last)), 
                    observed.llike.jsw.dist.Q1, method = "BFGS",
                    z = z.new, t = t, delta = delta, 
                    x = x, ind = ind, dist = dist)
                  beta.new = aux.1$par[1:ncol(x)]
                  rho.new = exp(aux.1$par[ncol(x) + 1])
                  lambda.new = exp(aux.1$par[ncol(x) + 2])
                  aux.new = optim(qlogis(c(p.last,gamma.last)),prof.JSW, 
			z = z.new, w=w.new, y = y.new, method = "BFGS")$par
			p.new=plogis(aux.new[1])
			gamma.new=plogis(aux.new[2])
                  ## ECME: CM-steps on the observed log-likelihood (scale of the
                  ## baseline hazard, then frailty parameter); monotone in the likelihood
                  .ecme.env(observed.llike.jsw.dist, c("beta.new", "rho.new", "lambda.new", "p.new", "gamma.new"), scale = "lambda.new",
                    frail = c("p.new", "gamma.new"), lower = c(-Inf, 0, 0, 1e-06, 1e-06), upper = c(Inf, Inf, Inf, 0.999999, 0.999999),
                    env = environment(), post = NULL, t = t, 
                  x = x, delta = delta, ind = cluster)
                  dif = max(abs(c(beta.last, rho.last, lambda.last, 
                    p.last, gamma.last) - c(beta.new, rho.new, lambda.new, 
                    p.new, gamma.new)))
                  beta.last = beta.new
                  dif = max(dif, abs(Var_U(p.last, gamma.last) - Var_U(p.new, gamma.new)))
                  p.last = p.new
                  gamma.last = gamma.new
                  rho.last = rho.new
                  lambda.last = lambda.new
                  y.last = y.new
			z.last = z.new
			w.last = w.new
                  i = i + 1
                }
                aux.se = .hessian.sc(observed.llike.jsw.dist, x0 = c(beta.last, 
                  rho.last, lambda.last, p.last, gamma.last), t = t, 
                  x = x, delta = delta, ind = cluster)
                se = sqrt(diag(.solve.sc(aux.se)))
			der.var=matrix(g_U(p.new, gamma.new),ncol=1)
			se[length(se)] = sqrt(t(der.var)%*%.solve.sc(aux.se)[length(se)-1:0,length(se)-1:0]%*%der.var)
			se[length(se)-1:0]=se[length(se)-0:1]
                llike.obs = -observed.llike.jsw.dist(c(beta.last, 
                  rho.last, lambda.last, p.last, gamma.last), t = t, 
                  x = x, delta = delta, ind = cluster)
                para = c(beta.new, rho.new, lambda.new, Var_U(p.new, gamma.new),p.new)
                names(para) = names(se) = c(colnames(x), "rho", 
                  "lambda", "theta","p")
            }
            object.out <- list(coefficients = para, se = se, 
                z = z.new)
            class(object.out) <- "extrafrail"
            object.out$t <- t
            object.out$delta <- delta
            object.out$id <- cluster
            object.out$x <- x
            object.out$dist <- dist
            object.out$dist.frail <- "JSW"
            object.out$tau <- .safe.num(tau.JSW(p.last, gamma.last))
            object.out$logLik <- llike.obs
        }
        if (dist == "pe" | dist == "exponential") {
            dist.aux = "pe"
            if (dist == "exponential") {
                dist = "pe"
                part = 0
                dist.aux = "exponential"
            }
            observed.llike.0.jsw.dist <- function(eta, t, delta, 
                ind, part = NULL) {
                lambda = eta[1:length(part)]
                p = eta[length(part) + 1]
                gamma = eta[length(part) + 2]
                Lambda0 = H.base(t, lambda = lambda, dist = dist, 
                  part = part)
                log.lambda0 = h.base(t, lambda = lambda, dist = dist, 
                  part = part)
		    r = fail.cluster(delta, ind)
		    A = fail.cluster(Lambda0, ind)
		    a=2*A+p/(1-gamma)
		    b=p*gamma^2/(1-gamma)
		    nu.1=r-1/2
		    nu.2=r+1/2
		    aux1=2*(1-p)*besselK(sqrt(a*b),nu=nu.1,expon.scaled=TRUE)*(b/a)^(nu.1/2)
		    aux2=2*(p/gamma)*besselK(sqrt(a*b),nu=nu.2,expon.scaled=TRUE)*(b/a)^(nu.2/2)
		    P1 = 0.5*(log(p)+2*log(gamma)-log(2*pi)-log1p(-gamma))+p*gamma/(1-gamma)+log(aux1+aux2)-sqrt(a*b)
                P2 = delta * log.lambda0
                -(sum(P1) + sum(P2))
            }
            observed.llike.jsw.dist <- function(eta, t, delta, 
                x, ind, part = NULL) {
                beta = eta[1:ncol(x)]
                lambda = eta[ncol(x) + 1:length(part)]
                p = eta[ncol(x) + length(part) + 1]
                gamma = eta[ncol(x) + length(part) + 2]
                Lambda0 = H.base(t, lambda = lambda, dist = dist, 
                  part = part)
                log.lambda0 = h.base(t, lambda = lambda, dist = dist, 
                  part = part)
		    r = fail.cluster(delta, ind)
		    A = fail.cluster(Lambda0*exp(x %*% beta), ind)
		    a=2*A+p/(1-gamma)
		    b=p*gamma^2/(1-gamma)
		    nu.1=r-1/2
		    nu.2=r+1/2
		    aux1=2*(1-p)*besselK(sqrt(a*b),nu=nu.1,expon.scaled=TRUE)*(b/a)^(nu.1/2)
		    aux2=2*(p/gamma)*besselK(sqrt(a*b),nu=nu.2,expon.scaled=TRUE)*(b/a)^(nu.2/2)
		    P1 = 0.5*(log(p)+2*log(gamma)-log(2*pi)-log1p(-gamma))+p*gamma/(1-gamma)+log(aux1+aux2)-sqrt(a*b)
                P2 = delta * x %*% beta + delta * log.lambda0
                -(sum(P1) + sum(P2))
            }
            observed.llike.jsw.dist.Q1.0 <- function(eta, 
                z, t, delta, x, ind, dist, part = NULL) {
                lambda = exp(eta[1:length(part)])
                Lambda0 = H.base(t, lambda = lambda, dist = dist, 
                  part = part)
                log.lambda0 = h.base(t, lambda = lambda, dist = dist, 
                  part = part)
                P1 = delta * log.lambda0 - z[ind] * Lambda0
                -sum(P1)
            }
            observed.llike.jsw.dist.Q1 <- function(eta, 
                z, t, delta, x, ind, dist, part = NULL) {
                beta = eta[1:ncol(x)]
                lambda = exp(eta[ncol(x) + 1:length(part)])
                Lambda0 = H.base(t, lambda = lambda, dist = dist, 
                  part = part)
                log.lambda0 = h.base(t, lambda = lambda, dist = dist, 
                  part = part)
                P1 = delta * x %*% beta + delta * log.lambda0 - 
                  z[ind] * Lambda0 * exp(x %*% beta)
                -sum(P1)
            }
            mm = length(t)
            p.last = .jsw.start()[1]
            gamma.last = .jsw.start()[2]
            z.last = rep(1, mm)
            w.last = rep(1, mm)
            y.last = rep(0.5, mm)
            dif = 10
            i = 1
                lambda.last = rep(1/mean(t[which(delta==1)]), 
                  length(part))
            if (ncol(x) == 0) {
                ## starting values: piecewise exponential fit without frailty
                lambda.last = .pe.start(t, delta, part, 0)
                while (i <= max.iter & dif > prec) {
                  Lambda0.last = H.base(t, lambda = lambda.last, 
                    dist = dist, part = part)
			r = fail.cluster(delta, ind)
			A = fail.cluster(Lambda0.last, cluster)
		      a=2*A+p.last/(1-gamma.last)
		      b=p.last*gamma.last^2/(1-gamma.last)
		      r.0=r-1/2
		      r.1=r+1/2
                  xi0.aux = (1-p.last)*besselK(sqrt(a*b), nu=r.0, expon.scaled = TRUE)*(a/b)^(-r.0/2)
                  xi1.aux = (p.last/gamma.last)*besselK(sqrt(a*b), nu=r.1, expon.scaled = TRUE)*(a/b)^(-r.1/2)
                  nu.aux = xi1.aux/(xi0.aux + xi1.aux)
                  y.new = nu.aux
                  z.new = sqrt(b/a)*((1-nu.aux)*besselK(sqrt(a*b), nu=r.0+1, expon.scaled = TRUE)/besselK(sqrt(a*b), nu=r.0, expon.scaled = TRUE)+nu.aux*besselK(sqrt(a*b), nu=r.1+1, expon.scaled = TRUE)/besselK(sqrt(a*b), nu=r.1, expon.scaled = TRUE))
                  w.new = sqrt(a/b)*((1-nu.aux)*besselK(sqrt(a*b), nu=r.0+1, expon.scaled = TRUE)/besselK(sqrt(a*b), nu=r.0, expon.scaled = TRUE)+nu.aux*besselK(sqrt(a*b), nu=r.1+1, expon.scaled = TRUE)/besselK(sqrt(a*b), nu=r.1, expon.scaled = TRUE))-(2/b)*((1-nu.aux)*r.0+nu.aux*r.1)
                  aux.1 = optim(c(log(lambda.last)), 
                    observed.llike.jsw.dist.Q1.0, method = "BFGS", 
                    z = z.new, t = t, delta = delta, 
                    x = x, ind = ind, dist = dist, part=part)
			lambda.new = exp(aux.1$par)
                  aux.new = optim(qlogis(c(p.last,gamma.last)),prof.JSW, 
			z = z.new, w=w.new, y = y.new, method = "BFGS")$par
			p.new=plogis(aux.new[1])
			gamma.new=plogis(aux.new[2])
                  ## ECME: CM-steps on the observed log-likelihood (scale of the
                  ## baseline hazard, then frailty parameter); monotone in the likelihood
                  .ecme.env(observed.llike.0.jsw.dist, c("lambda.new", "p.new", "gamma.new"), scale = "lambda.new",
                    frail = c("p.new", "gamma.new"), lower = c(0, 1e-06, 1e-06), upper = c(Inf, 0.999999, 0.999999),
                    env = environment(), post = NULL, t = t, delta = delta, ind = cluster, 
                  part = part)
			dif = max(abs(c(lambda.last, p.last, gamma.last) - 
                    c(lambda.new, p.new, gamma.new)))
                  dif = max(dif, abs(Var_U(p.last, gamma.last) - Var_U(p.new, gamma.new)))
                  p.last = p.new
                  gamma.last = gamma.new
                  lambda.last = lambda.new
                  y.last = y.new
			z.last = z.new
			w.last = w.new
                  i = i + 1
                }
                aux.se = .hessian.sc(observed.llike.0.jsw.dist, x0 = c(lambda.last, 
                  p.last, gamma.last), t = t, delta = delta, ind = cluster, 
                  part = part)
                se = sqrt(diag(.solve.sc(aux.se)))
			der.var=matrix(g_U(p.new, gamma.new),ncol=1)
			se[length(se)] = sqrt(t(der.var)%*%.solve.sc(aux.se)[length(se)-1:0,length(se)-1:0]%*%der.var)
			se[length(se)-1:0]=se[length(se)-0:1]
                 llike.obs = -observed.llike.0.jsw.dist(c(lambda.last, 
                  p.last, gamma.last), t = t, delta = delta, ind = cluster, 
                  part = part)
                para = c(lambda.new, Var_U(p.new, gamma.new),p.new)
                names(para) = names(se) = c(paste("lambda", 1:length(part), 
                  sep = ""), "theta", "p")
               if (dist.aux == "exponential") 
                  names(para) = names(se) = c("lambda", "theta","p")
            }
            if (ncol(x) > 0) {
                cox.aux = survreg(Surv(t, delta) ~ x, dist = "weibull")
                beta.last = -coef(cox.aux)[-1]/cox.aux$scale
                lambda.last = rep(1/mean(t[which(delta==1)]), 
                  length(part))
                ## starting values: piecewise exponential fit without frailty
                lambda.last = .pe.start(t, delta, part, c(x %*% beta.last))
                while (i <= max.iter & dif > prec) {
                  Lambda0.last = H.base(t, lambda = lambda.last, 
                    dist = dist, part = part)
			r = fail.cluster(delta, ind)
			A = fail.cluster(Lambda0.last*exp(x %*% beta.last), cluster)
		      a=2*A+p.last/(1-gamma.last)
		      b=p.last*gamma.last^2/(1-gamma.last)
		      r.0=r-1/2
		      r.1=r+1/2
                  xi0.aux = (1-p.last)*besselK(sqrt(a*b), nu=r.0, expon.scaled = TRUE)*(a/b)^(-r.0/2)
                  xi1.aux = (p.last/gamma.last)*besselK(sqrt(a*b), nu=r.1, expon.scaled = TRUE)*(a/b)^(-r.1/2)
                  nu.aux = xi1.aux/(xi0.aux + xi1.aux)
                  y.new = nu.aux
                  z.new = sqrt(b/a)*((1-nu.aux)*besselK(sqrt(a*b), nu=r.0+1, expon.scaled = TRUE)/besselK(sqrt(a*b), nu=r.0, expon.scaled = TRUE)+nu.aux*besselK(sqrt(a*b), nu=r.1+1, expon.scaled = TRUE)/besselK(sqrt(a*b), nu=r.1, expon.scaled = TRUE))
                  w.new = sqrt(a/b)*((1-nu.aux)*besselK(sqrt(a*b), nu=r.0+1, expon.scaled = TRUE)/besselK(sqrt(a*b), nu=r.0, expon.scaled = TRUE)+nu.aux*besselK(sqrt(a*b), nu=r.1+1, expon.scaled = TRUE)/besselK(sqrt(a*b), nu=r.1, expon.scaled = TRUE))-(2/b)*((1-nu.aux)*r.0+nu.aux*r.1)
                  aux.1 = optim(c(beta.last, log(lambda.last)), 
                    observed.llike.jsw.dist.Q1, method = "BFGS",
                    z = z.new, t = t, delta = delta, 
                    x = x, ind = ind, dist = dist, part=part)
			beta.new = aux.1$par[1:ncol(x)]
                  lambda.new = exp(aux.1$par[ncol(x) + 1:length(part)])
                  aux.new = optim(qlogis(c(p.last,gamma.last)),prof.JSW, 
			z = z.new, w=w.new, y = y.new, method = "BFGS")$par
			p.new=plogis(aux.new[1])
			gamma.new=plogis(aux.new[2])
                  ## ECME: CM-steps on the observed log-likelihood (scale of the
                  ## baseline hazard, then frailty parameter); monotone in the likelihood
                  .ecme.env(observed.llike.jsw.dist, c("beta.new", "lambda.new", "p.new", "gamma.new"), scale = "lambda.new",
                    frail = c("p.new", "gamma.new"), lower = c(-Inf, 0, 1e-06, 1e-06), upper = c(Inf, Inf, 0.999999, 0.999999),
                    env = environment(), post = NULL, t = t, x = x, delta = delta, 
                  ind = cluster, part = part)
                  dif = max(abs(c(beta.last, lambda.last, 
                    p.last, gamma.last) - c(beta.new, lambda.new, 
                    p.new, gamma.new)))
                  beta.last = beta.new
                  dif = max(dif, abs(Var_U(p.last, gamma.last) - Var_U(p.new, gamma.new)))
                  p.last = p.new
                  gamma.last = gamma.new
                  lambda.last = lambda.new
                  y.last = y.new
			z.last = z.new
			w.last = w.new
                  i = i + 1
                }
                aux.se = .hessian.sc(observed.llike.jsw.dist, x0 = c(beta.last, 
                  lambda.last, p.last, gamma.last), t = t, x = x, delta = delta, 
                  ind = cluster, part = part)
                se = sqrt(diag(.solve.sc(aux.se)))
			der.var=matrix(g_U(p.new, gamma.new),ncol=1)
			se[length(se)] = sqrt(t(der.var)%*%.solve.sc(aux.se)[length(se)-1:0,length(se)-1:0]%*%der.var)
			se[length(se)-1:0]=se[length(se)-0:1]
                llike.obs = -observed.llike.jsw.dist(c(beta.last, 
                  lambda.last, p.last, gamma.last), t = t, x = x, delta = delta, 
                  ind = cluster, part = part)
                para = c(beta.last, lambda.last, Var_U(p.last, gamma.last), p.last)
                names(para) = names(se) = c(colnames(x), paste("lambda", 
                  1:length(part), sep = ""), "theta", "p")
                if (dist.aux == "exponential") 
                  names(para) = names(se) = c(colnames(x), "lambda", 
                    "theta", "p")
            }
            object.out <- list(coefficients = para, se = se, 
                z = z.new)
            class(object.out) <- "extrafrail"
            object.out$t <- t
            object.out$delta <- delta
            object.out$id <- cluster
            object.out$x <- x
            object.out$dist <- dist.aux
            object.out$dist.frail <- "JSW"
            object.out$tau <- .safe.num(tau.JSW(p.last, gamma.last))
            object.out$logLik <- llike.obs
            if (dist.aux == "pe") 
                object.out$part <- part
        }
        ## Nonparametric baseline. Lambda0 is estimated by the Breslow estimator
        ## (jumps at the observed failure times) with the log of the current
        ## frailty predictions as offset (M1-step via coxph). The reported
        ## log-likelihood is the profile (NPMLE) log-likelihood
        ## l(beta, theta) = sum_i log[(-1)^r_i L^(r_i)(s_i)] + sum delta*x'beta
        ##                 + sum_k d_k log(dLambda0(t_k)),
        ## obtained by replacing Lambda0 by its Breslow estimate. It can be used
        ## to compare frailty distributions fitted with the same nonparametric
        ## baseline (AIC), but it is not comparable with the log-likelihood of
        ## models with a parametric baseline. Standard errors are obtained from
        ## the Hessian of the profile log-likelihood (see .np.profile.hess). For
        ## H0: theta = 0 (boundary of the parameter space) the LRT statistic has
        ## asymptotic null distribution 0.5*chi2(0) + 0.5*chi2(1). The algorithm is
        ## an ECME: after the coxph step, the scale of the Breslow estimator and
        ## the frailty parameter(s) are updated by maximizing this profile
        ## log-likelihood (see .ecme.np.env).
        if (dist == "np") {
            observed.llike.0.jsw <- function(eta, t, delta, ind, 
                cox.aux, pc = FALSE) {
                p = eta[1]
                gamma = eta[2]
                Lambda0 = cumhazard.basal(t, cox.aux)
		    r = fail.cluster(delta, ind)
		    A = fail.cluster(Lambda0, cluster)
		    a=2*A+p/(1-gamma)
		    b=p*gamma^2/(1-gamma)
		    nu.1=r-1/2
		    nu.2=r+1/2
		    aux1=2*(1-p)*besselK(sqrt(a*b),nu=nu.1,expon.scaled=TRUE)*(b/a)^(nu.1/2)
		    aux2=2*(p/gamma)*besselK(sqrt(a*b),nu=nu.2,expon.scaled=TRUE)*(b/a)^(nu.2/2)
		    P1 = 0.5*(log(p)+2*log(gamma)-log(2*pi)-log1p(-gamma))+p*gamma/(1-gamma)+log(aux1+aux2)-sqrt(a*b)
                if (pc) return(P1)
                -sum(P1)
            }
            observed.llike.jsw <- function(eta, t, delta, x, ind, 
                cox.aux, pc = FALSE) {
                p = eta[length(eta)-1]
                gamma = eta[length(eta)]
                beta = eta[-c(length(eta)-1:0)]
                Lambda0 = cumhazard.basal(t, cox.aux)
		    r = fail.cluster(delta, ind)
		    A = fail.cluster(Lambda0*exp(x %*% beta), cluster)
		    a=2*A+p/(1-gamma)
		    b=p*gamma^2/(1-gamma)
		    nu.1=r-1/2
		    nu.2=r+1/2
		    aux1=2*(1-p)*besselK(sqrt(a*b),nu=nu.1,expon.scaled=TRUE)*(b/a)^(nu.1/2)
		    aux2=2*(p/gamma)*besselK(sqrt(a*b),nu=nu.2,expon.scaled=TRUE)*(b/a)^(nu.2/2)
		    P1 = 0.5*(log(p)+2*log(gamma)-log(2*pi)-log1p(-gamma))+p*gamma/(1-gamma)+log(aux1+aux2)-sqrt(a*b)
                P2 = delta * x %*% beta
                if (pc) return(P1)
                -(sum(P1) + sum(P2))
            }
            cumhazard.basal <- function(t, coxph.object) .breslow(t, 
                delta, coxph.object$lp.full)
            mm = length(t)
            p.last = .jsw.start()[1]
            gamma.last = .jsw.start()[2]
            z.last = rep(1, mm)
            w.last = rep(1, mm)
            y.last = rep(0.5, mm)
            dif = 10
            i = 1
            if (ncol(x) == 0) {
                while (i <= max.iter & dif > prec) {
                  cox.aux = coxph(Surv(t, delta) ~ offset(log(z.last[cluster])))
                  cox.aux$lp.full = log(z.last[cluster])
                  ## ECME: CM-steps on the observed (profile) log-likelihood: scale of
                  ## the Breslow estimator, then frailty parameter(s)
                  .ecme.np.env(observed.llike.0.jsw, beta = FALSE, frail = c("p.last", "gamma.last"),
                    lower = c(1e-06, 1e-06), upper = c(0.999999, 0.999999), env = environment(),
                    post = NULL, t = t, delta = delta, ind = cluster)
                  Lambda0.new = cumhazard.basal(t, cox.aux)
			r = fail.cluster(delta, ind)
			A = fail.cluster(Lambda0.new, cluster)
		      a=2*A+p.last/(1-gamma.last)
		      b=p.last*gamma.last^2/(1-gamma.last)
		      r.0=r-1/2
		      r.1=r+1/2
                  xi0.aux = (1-p.last)*besselK(sqrt(a*b), nu=r.0, expon.scaled = TRUE)*(a/b)^(-r.0/2)
                  xi1.aux = (p.last/gamma.last)*besselK(sqrt(a*b), nu=r.1, expon.scaled = TRUE)*(a/b)^(-r.1/2)
                  nu.aux = xi1.aux/(xi0.aux + xi1.aux)
                  y.new = nu.aux
                  z.new = sqrt(b/a)*((1-nu.aux)*besselK(sqrt(a*b), nu=r.0+1, expon.scaled = TRUE)/besselK(sqrt(a*b), nu=r.0, expon.scaled = TRUE)+nu.aux*besselK(sqrt(a*b), nu=r.1+1, expon.scaled = TRUE)/besselK(sqrt(a*b), nu=r.1, expon.scaled = TRUE))
                  w.new = sqrt(a/b)*((1-nu.aux)*besselK(sqrt(a*b), nu=r.0+1, expon.scaled = TRUE)/besselK(sqrt(a*b), nu=r.0, expon.scaled = TRUE)+nu.aux*besselK(sqrt(a*b), nu=r.1+1, expon.scaled = TRUE)/besselK(sqrt(a*b), nu=r.1, expon.scaled = TRUE))-(2/b)*((1-nu.aux)*r.0+nu.aux*r.1)
                  aux.new = optim(qlogis(c(p.last,gamma.last)),prof.JSW, 
			z = z.new, w=w.new, y = y.new, method = "BFGS")$par
			p.new=plogis(aux.new[1])
			gamma.new=plogis(aux.new[2])
                  ## the frailty parameter(s) of this iteration are the ECME ones
                  p.new = p.last
                  gamma.new = gamma.last
                  dif = max(abs(c(p.last,gamma.last) - c(p.new,gamma.new)))
                  dif = max(dif, .ecme.dif)
                  dif = max(dif, abs(Var_U(p.last, gamma.last) - Var_U(p.new, gamma.new)))
                  p.last = p.new
                  gamma.last = gamma.new
                  y.last = y.new
			z.last = z.new
			w.last = w.new
                  i = i + 1
                }
                aux.se = .np.profile.hess(observed.llike.0.jsw, x0 = c(p.last,gamma.last), nb = 0, env = environment(), 
                  t = t, delta = delta, ind = cluster)
                llike.obs = -observed.llike.0.jsw(c(p.last,gamma.last), 
                  t = t, delta = delta, ind = cluster, cox.aux = cox.aux) + 
                  .breslow.jump.ll(t, delta, cox.aux$lp.full)
                se = sqrt(diag(.solve.sc(aux.se)))
			der.var=matrix(g_U(p.new, gamma.new),ncol=1)
			se[length(se)] = sqrt(t(der.var)%*%.solve.sc(aux.se)[length(se)-1:0,length(se)-1:0]%*%der.var)
			se[length(se)-1:0]=se[length(se)-0:1]
                para = c(Var_U(p.new,gamma.new),p.new)
                names(para) = names(se) = c("theta","p")
            }
            if (ncol(x) > 0) {
                cox.aux = coxph(Surv(t, delta) ~ x)
                beta.last = coef(cox.aux)
                while (i <= max.iter & dif > prec) {
                  cox.aux = coxph(Surv(t, delta) ~ x + offset(log(z.last[cluster])))
                  cox.aux$lp.full = c(x %*% coef(cox.aux)) + log(z.last[cluster])
                  beta.new = coef(cox.aux)
                  ## ECME: CM-steps on the observed (profile) log-likelihood: scale of
                  ## the Breslow estimator, then frailty parameter(s)
                  .ecme.np.env(observed.llike.jsw, beta = TRUE, frail = c("p.last", "gamma.last"),
                    lower = c(1e-06, 1e-06), upper = c(0.999999, 0.999999), env = environment(),
                    post = NULL, t = t, delta = delta, x = x, ind = cluster)
                  Lambda0.new = cumhazard.basal(t, cox.aux)
			r = fail.cluster(delta, ind)
			A = fail.cluster(Lambda0.new*exp(x %*% beta.new), cluster)
		      a=2*A+p.last/(1-gamma.last)
		      b=p.last*gamma.last^2/(1-gamma.last)
		      r.0=r-1/2
		      r.1=r+1/2
                  xi0.aux = (1-p.last)*besselK(sqrt(a*b), nu=r.0, expon.scaled = TRUE)*(a/b)^(-r.0/2)
                  xi1.aux = (p.last/gamma.last)*besselK(sqrt(a*b), nu=r.1, expon.scaled = TRUE)*(a/b)^(-r.1/2)
                  nu.aux = xi1.aux/(xi0.aux + xi1.aux)
                  y.new = nu.aux
                  z.new = sqrt(b/a)*((1-nu.aux)*besselK(sqrt(a*b), nu=r.0+1, expon.scaled = TRUE)/besselK(sqrt(a*b), nu=r.0, expon.scaled = TRUE)+nu.aux*besselK(sqrt(a*b), nu=r.1+1, expon.scaled = TRUE)/besselK(sqrt(a*b), nu=r.1, expon.scaled = TRUE))
                  w.new = sqrt(a/b)*((1-nu.aux)*besselK(sqrt(a*b), nu=r.0+1, expon.scaled = TRUE)/besselK(sqrt(a*b), nu=r.0, expon.scaled = TRUE)+nu.aux*besselK(sqrt(a*b), nu=r.1+1, expon.scaled = TRUE)/besselK(sqrt(a*b), nu=r.1, expon.scaled = TRUE))-(2/b)*((1-nu.aux)*r.0+nu.aux*r.1)
                  aux.new = optim(qlogis(c(p.last,gamma.last)),prof.JSW, 
			z = z.new, w=w.new, y = y.new, method = "BFGS")$par
			p.new=plogis(aux.new[1])
			gamma.new=plogis(aux.new[2])
                  ## the frailty parameter(s) of this iteration are the ECME ones
                  p.new = p.last
                  gamma.new = gamma.last
                  dif = max(abs(c(beta.last, p.last, gamma.last) - c(beta.new, p.new, gamma.new)))
                  dif = max(dif, .ecme.dif)
                  beta.last = beta.new
                  dif = max(dif, abs(Var_U(p.last, gamma.last) - Var_U(p.new, gamma.new)))
                  p.last = p.new
                  gamma.last = gamma.new
                  y.last = y.new
			z.last = z.new
			w.last = w.new
                  i = i + 1
                }
                aux.se = .np.profile.hess(observed.llike.jsw, x0 = c(beta.last, 
                  p.last, gamma.last), nb = ncol(x), env = environment(), t = t, delta = delta, x = x, ind = cluster)
                llike.obs = -observed.llike.jsw(c(beta.last, 
                  p.last, gamma.last), t = t, delta = delta, x = x, ind = cluster, 
                  cox.aux = cox.aux) + 
                  .breslow.jump.ll(t, delta, cox.aux$lp.full)
                se = sqrt(diag(.solve.sc(aux.se)))
			der.var=matrix(g_U(p.new, gamma.new),ncol=1)
			se[length(se)] = sqrt(t(der.var)%*%.solve.sc(aux.se)[length(se)-1:0,length(se)-1:0]%*%der.var)
			se[length(se)-1:0]=se[length(se)-0:1]
                para = c(beta.new, Var_U(p.new, gamma.new), p.new)
                names(para) = names(se) = c(colnames(x), "theta", "p")
            }
            bb = list(time = sort(unique(t)))
            bb$hazard = .breslow(t, delta, cox.aux$lp.full, at = bb$time)
            Lambda0 = cbind(bb$time, bb$hazard)
            colnames(Lambda0) = c("time", "hazard")
            object.out <- list(coefficients = para, se = se, 
                z = z.new)
            class(object.out) <- "extrafrail"
            object.out$t <- t
            object.out$delta <- delta
            object.out$id <- cluster
            object.out$Lambda0 <- Lambda0
            object.out$logLik <- llike.obs
            object.out$x <- x
            object.out$dist <- dist
            object.out$dist.frail <- "JSW"
            object.out$tau <- .safe.num(tau.JSW(p.last, gamma.last))
        }
        object.out$vcov <- .vcov.ef(aux.se, function(q) c(Var_U(q[1], q[2]), q[1]), 2, names(object.out$coefficients), object.out$se)
        object.out$iter <- i - 1
        object.out$converged <- (dif <= prec)
        object.out
    }
frailtyWSU <- function(formula, data, dist = "np", prec = 1e-04, 
        max.iter = 1000, part = NULL) {
theta.wsu <- function(phi){(phi*(phi+1)*(phi+2))^(1/3)}
	Var_U <- function(phi) {theta=theta.wsu(phi);(phi*(phi+1)+theta^2+theta*(phi+3))/(theta^2+phi*theta+phi*(phi+1))-1}
        prof.WSU <- function(phi, y, z, logz, tau0, tau1, tau2) {
		theta=theta.wsu(phi)
		kappa=tau0*log(phi)+tau1*log(phi+1)+tau2*log(phi+2)
		D0 <- 1 + phi/theta + phi*(phi + 1)/theta^2
		pi0 <- 1/D0
		pi1 <- (phi/theta)/D0
		pi2 <- phi*(phi + 1)/(theta^2 * D0)
            ll = (phi+2)*log(theta)-lgamma(phi)-log(theta^2+phi*theta+phi*(phi+1))+phi*logz-theta*z
            -sum(ll)
        }
        fail.cluster <- function(delta, indice) as.vector(rowsum(as.vector(delta), 
            indice, reorder = TRUE))
        tau.WSU <- function(phi) {
            aux.int <- function(x, phi) {
		theta=theta.wsu(phi)
		D0 <- theta^2 + phi * theta + phi * (phi + 1)
                L.z <-  theta^(phi + 2) * ((theta + x)^2 + phi * (theta + x) + phi * (phi + 1)) /(D0 * (theta + x)^(phi + 2))
                L2.z <-  theta^(phi + 2) * phi * (phi + 1) * ((theta + x)^2 + (phi + 2) * (theta + x) + (phi + 2) * (phi + 3)) / (D0 * (theta + x)^(phi + 4))
                x * L.z * L2.z
            }
            4 * integrate(aux.int, lower = 0, upper = Inf, phi=phi)$value - 1
        }
        if (dist == "weibull" || dist == "gompertz" || dist == "loglogistic") {
            observed.llike.0.wsu.dist <- function(eta, t, delta, 
                ind, part = NULL) {
                rho = eta[1]
                lambda = eta[2]
                phi = eta[3]
       		theta=theta.wsu(phi)
                Lambda0 = H.base(t, lambda, rho, dist)
                log.lambda0 = h.base(t, lambda, rho, dist)
		    r = fail.cluster(delta, ind)
		    A = fail.cluster(Lambda0, cluster)
		    P1 = (phi + 2) * log(theta)+ lgamma(phi + r) - lgamma(phi)+log((theta + A)^2 +
       	  (phi + r) * (theta + A) + (phi + r) * (phi + r + 1)) -
	    	 log(theta^2 + phi * theta + phi * (phi + 1)) - (phi + r + 2) * log(theta + A)
                P2 = delta * log.lambda0
                -(sum(P1) + sum(P2))
            }
            observed.llike.wsu.dist <- function(eta, t, delta, 
                x, ind, part = NULL) {
                beta = eta[1:ncol(x)]
                rho = eta[ncol(x) + 1]
                lambda = eta[ncol(x) + 2]
                phi = eta[ncol(x) + 3]
		theta=theta.wsu(phi)
                Lambda0 = H.base(t, lambda, rho, dist)
                log.lambda0 = h.base(t, lambda, rho, dist)
		    r = fail.cluster(delta, ind)
		    A = fail.cluster(Lambda0*exp(x %*% beta), cluster)
		    P1 = (phi + 2) * log(theta)+ lgamma(phi + r) - lgamma(phi)+log((theta + A)^2 +
       	  (phi + r) * (theta + A) + (phi + r) * (phi + r + 1)) -
	    	 log(theta^2 + phi * theta + phi * (phi + 1)) - (phi + r + 2) * log(theta + A)
                P2 = delta * x %*% beta + delta * log.lambda0
                -(sum(P1) + sum(P2))
            }
            observed.llike.wsu.dist.Q1.0 <- function(eta, 
                z, t, delta, x, ind, dist, part = NULL) {
                rho = exp(eta[1])
                lambda = exp(eta[2])
                Lambda0 = H.base(t, lambda, rho, dist)
                log.lambda0 = h.base(t, lambda, rho, dist)
                P1 = delta * log.lambda0 - z[ind] * Lambda0
                -sum(P1)
            }
            observed.llike.wsu.dist.Q1 <- function(eta, 
                z, t, delta, x, ind, dist, part = NULL) {
                beta = eta[1:ncol(x)]
                rho = exp(eta[ncol(x) + 1])
                lambda = exp(eta[ncol(x) + 2])
                Lambda0 = H.base(t, lambda, rho, dist)
                log.lambda0 = h.base(t, lambda, rho, dist)
                P1 = delta * x %*% beta + delta * log.lambda0 - 
                  z[ind] * Lambda0 * exp(x %*% beta)
                -sum(P1)
            }
            mm = length(t)
            phi.last = 1.7
		theta.last=theta.wsu(phi.last)
            z.last = rep(1, mm)
            logz.last = rep(-0.5, mm)
            y.last = rep(0.5, mm)
            dif = 10
            i = 1
            rho.last = 1
            lambda.last = 1
            if (ncol(x) == 0) {
                ## starting values: Weibull fit without frailty
                sr.aux = survreg(Surv(t, delta) ~ 1, dist = "weibull")
                rho.last = unname(1/sr.aux$scale)
                lambda.last = unname(exp(-coef(sr.aux)[1]/sr.aux$scale))
                if (dist == "gompertz") { gs <- .gomp.start(t, delta, NULL, cluster); rho.last <- gs$rho; lambda.last <- gs$lambda }
                if (dist == "loglogistic") { gs <- .llog.start(t, delta, NULL, cluster); rho.last <- gs$rho; lambda.last <- gs$lambda }
                while (i <= max.iter & dif > prec) {
                  Lambda0.last = H.base(t, lambda.last, rho.last, 
                    dist)
			r = fail.cluster(delta, ind)
			A = fail.cluster(Lambda0.last, cluster)
			l0=lgamma(phi.last+r)-(phi.last+r)*log(theta.last+A)
			l1=l0+log(phi.last+r)-log(theta.last+A)
			l2=l1+log(phi.last+r+1)-log(theta.last+A)
			lmax=pmax(l0, l1, l2)
			den=exp(l0-lmax)+exp(l1-lmax)+exp(l2-lmax)
			tau0=exp(l0-lmax)/den
			tau1=exp(l1-lmax)/den
			tau2=exp(l2-lmax)/den
                  y.new = tau1+2*tau2
                  z.new = (phi.last+r+y.new)/(theta.last+A)
                  logz.new = tau0*digamma(phi.last+r)+tau1*digamma(phi.last+r+1)+tau2*digamma(phi.last+r+2)-log(theta.last+A)
                  aux.1 = optim(c(log(rho.last), log(lambda.last)), 
                    observed.llike.wsu.dist.Q1.0, method = "BFGS", 
                    z = z.new, t = t, delta = delta, 
                    x = x, ind = ind, dist = dist)
                  rho.new = exp(aux.1$par[1])
                  lambda.new = exp(aux.1$par[2])
                  phi.new = .brent.log(prof.WSU, 1e-04, 1e+04, 
			z = z.new, y = y.new, logz=logz.new, tau0=tau0, tau1=tau1, tau2=tau2)
		theta.new=theta.wsu(phi.new)
                  ## ECME: CM-steps on the observed log-likelihood (scale of the
                  ## baseline hazard, then frailty parameter); monotone in the likelihood
                  .ecme.env(observed.llike.0.wsu.dist, c("rho.new", "lambda.new", "phi.new"), scale = "lambda.new",
                    frail = c("phi.new"), lower = c(0, 0, 1e-04), upper = c(Inf, Inf, 1e+04),
                    env = environment(), post = quote(theta.new <- theta.wsu(phi.new)), t = t, delta = delta, 
                  ind = cluster)
                  dif = max(abs(c(rho.last, lambda.last, phi.last) - 
                    c(rho.new, lambda.new, phi.new)))
                  theta.last = theta.new
			phi.last=phi.new
                  rho.last = rho.new
                  lambda.last = lambda.new
                  y.last = y.new
			z.last = z.new
			logz.last = logz.new
                  i = i + 1
                }
                aux.se = .hessian.sc(observed.llike.0.wsu.dist, x0 = c(rho.last, 
                  lambda.last, phi.last), t = t, delta = delta, 
                  ind = cluster)
                se = sqrt(diag(.solve.sc(aux.se)))
                llike.obs = -observed.llike.0.wsu.dist(c(rho.last, 
                  lambda.last, phi.last), t = t, delta = delta, 
                  ind = cluster)
                para = c(rho.new, lambda.new, Var_U(phi.new))
			se[length(se)] = se[length(se)]*abs(grad(Var_U, phi.last))
                names(para) = names(se) = c("rho", "lambda", 
                  "theta")
            }
            if (ncol(x) > 0) {
                cox.aux = survreg(Surv(t, delta) ~ x, dist = "weibull", data=data)
                beta.last = -coef(cox.aux)[-1]/cox.aux$scale
                lambda.last = exp(-coef(cox.aux)[1]/cox.aux$scale)
                rho.last = 1/cox.aux$scale
                if (dist == "gompertz") { gs <- .gomp.start(t, delta, x, cluster); beta.last <- gs$beta; rho.last <- gs$rho; lambda.last <- gs$lambda }
                if (dist == "loglogistic") { gs <- .llog.start(t, delta, x, cluster); beta.last <- gs$beta; rho.last <- gs$rho; lambda.last <- gs$lambda }
                while (i <= max.iter & dif > prec) {
                  Lambda0.last = H.base(t, lambda.last, rho.last, 
                    dist)
			r = fail.cluster(delta, ind)
			A = fail.cluster(Lambda0.last*exp(x %*% beta.last), cluster)
			l0=lgamma(phi.last+r)-(phi.last+r)*log(theta.last+A)
			l1=l0+log(phi.last+r)-log(theta.last+A)
			l2=l1+log(phi.last+r+1)-log(theta.last+A)
			lmax=pmax(l0, l1, l2)
			den=exp(l0-lmax)+exp(l1-lmax)+exp(l2-lmax)
			tau0=exp(l0-lmax)/den
			tau1=exp(l1-lmax)/den
			tau2=exp(l2-lmax)/den
                  y.new = tau1+2*tau2
                  z.new = (phi.last+r+y.new)/(theta.last+A)
                  logz.new = tau0*digamma(phi.last+r)+tau1*digamma(phi.last+r+1)+tau2*digamma(phi.last+r+2)-log(theta.last+A)
                  aux.1 = optim(c(beta.last, log(rho.last), log(lambda.last)), 
                    observed.llike.wsu.dist.Q1, method = "BFGS", 
                    z = z.new, t = t, delta = delta, 
                    x = x, ind = ind, dist = dist)
                  beta.new = aux.1$par[1:ncol(x)]
                  rho.new = exp(aux.1$par[ncol(x) + 1])
                  lambda.new = exp(aux.1$par[ncol(x) + 2])
                  phi.new = .brent.log(prof.WSU, 1e-04, 1e+04, 
			z = z.new, y = y.new, logz=logz.new, tau0=tau0, tau1=tau1, tau2=tau2)
		theta.new=theta.wsu(phi.new)
                  ## ECME: CM-steps on the observed log-likelihood (scale of the
                  ## baseline hazard, then frailty parameter); monotone in the likelihood
                  .ecme.env(observed.llike.wsu.dist, c("beta.new", "rho.new", "lambda.new", "phi.new"), scale = "lambda.new",
                    frail = c("phi.new"), lower = c(-Inf, 0, 0, 1e-04), upper = c(Inf, Inf, Inf, 1e+04),
                    env = environment(), post = quote(theta.new <- theta.wsu(phi.new)), t = t, 
                  x = x, delta = delta, ind = cluster)
                  dif = max(abs(c(beta.last, rho.last, lambda.last, 
                    phi.last) - c(beta.new, rho.new, lambda.new, 
                    phi.new)))
                  beta.last = beta.new
                  theta.last = theta.new
			phi.last=phi.new
                  rho.last = rho.new
                  lambda.last = lambda.new
                  y.last = y.new
			z.last = z.new
			logz.last = logz.new
                  i = i + 1
                }
		aux.se = .hessian.sc(observed.llike.wsu.dist, x0 = c(beta.last, 
                  rho.last, lambda.last, phi.last), t = t, 
                  x = x, delta = delta, ind = cluster)
                se = sqrt(diag(.solve.sc(aux.se)))
			se[length(se)] = se[length(se)]*abs(grad(Var_U, phi.last))
                llike.obs = -observed.llike.wsu.dist(c(beta.last, 
                  rho.last, lambda.last, phi.last), t = t, 
                  x = x, delta = delta, ind = cluster)
                para = c(beta.new, rho.new, lambda.new, Var_U(phi.new))
                names(para) = names(se) = c(colnames(x), "rho", 
                  "lambda", "theta")
            }
            object.out <- list(coefficients = para, se = se, 
                z = z.new)
            class(object.out) <- "extrafrail"
            object.out$t <- t
            object.out$delta <- delta
            object.out$id <- cluster
            object.out$x <- x
            object.out$dist <- dist
            object.out$dist.frail <- "WSU"
            object.out$tau <- .safe.num(tau.WSU(phi.last))
            object.out$logLik <- llike.obs
        }
        if (dist == "pe" | dist == "exponential") {
            dist.aux = "pe"
            if (dist == "exponential") {
                dist = "pe"
                part = 0
                dist.aux = "exponential"
            }
            observed.llike.0.wsu.dist <- function(eta, t, delta, 
                ind, part = NULL) {
                lambda = eta[1:length(part)]
                phi = eta[length(part) + 1]
		theta=theta.wsu(phi)
                Lambda0 = H.base(t, lambda = lambda, dist = dist, 
                  part = part)
                log.lambda0 = h.base(t, lambda = lambda, dist = dist, 
                  part = part)
		    r = fail.cluster(delta, ind)
		    A = fail.cluster(Lambda0, cluster)
		    P1 = (phi + 2) * log(theta)+ lgamma(phi + r) - lgamma(phi)+log((theta + A)^2 +
       	  (phi + r) * (theta + A) + (phi + r) * (phi + r + 1)) -
	    	 log(theta^2 + phi * theta + phi * (phi + 1)) - (phi + r + 2) * log(theta + A)
                P2 = delta * log.lambda0
                -(sum(P1) + sum(P2))
            }
            observed.llike.wsu.dist <- function(eta, t, delta, 
                x, ind, part = NULL) {
                beta = eta[1:ncol(x)]
                lambda = eta[ncol(x) + 1:length(part)]
                phi = eta[ncol(x) + length(part) + 1]
		theta=theta.wsu(phi)
                Lambda0 = H.base(t, lambda = lambda, dist = dist, 
                  part = part)
                log.lambda0 = h.base(t, lambda = lambda, dist = dist, 
                  part = part)
		    r = fail.cluster(delta, ind)
		    A = fail.cluster(Lambda0*exp(x %*% beta), cluster)
		    P1 = (phi + 2) * log(theta)+ lgamma(phi + r) - lgamma(phi)+log((theta + A)^2 +
       	  (phi + r) * (theta + A) + (phi + r) * (phi + r + 1)) -
	    	 log(theta^2 + phi * theta + phi * (phi + 1)) - (phi + r + 2) * log(theta + A)
                P2 = delta * x %*% beta + delta * log.lambda0
                -(sum(P1) + sum(P2))
            }
            observed.llike.wsu.dist.Q1.0 <- function(eta, 
                z, t, delta, x, ind, dist, part = NULL) {
                lambda = exp(eta[1:length(part)])
                Lambda0 = H.base(t, lambda = lambda, dist = dist, 
                  part = part)
                log.lambda0 = h.base(t, lambda = lambda, dist = dist, 
                  part = part)
                P1 = delta * log.lambda0 - z[ind] * Lambda0
                -sum(P1)
            }
            observed.llike.wsu.dist.Q1 <- function(eta, 
                z, t, delta, x, ind, dist, part = NULL) {
                beta = eta[1:ncol(x)]
                lambda = exp(eta[ncol(x) + 1:length(part)])
                Lambda0 = H.base(t, lambda = lambda, dist = dist, 
                  part = part)
                log.lambda0 = h.base(t, lambda = lambda, dist = dist, 
                  part = part)
                P1 = delta * x %*% beta + delta * log.lambda0 - 
                  z[ind] * Lambda0 * exp(x %*% beta)
                -sum(P1)
            }
            mm = length(t)
            phi.last = 1.7
		theta.last=theta.wsu(phi.last)
            z.last = rep(1, mm)
            logz.last = rep(-0.5, mm)
            y.last = rep(0.5, mm)
            dif = 10
            i = 1
                lambda.last = rep(1/mean(t[which(delta==1)]), 
                  length(part))
            if (ncol(x) == 0) {
                ## starting values: piecewise exponential fit without frailty
                lambda.last = .pe.start(t, delta, part, 0)
                while (i <= max.iter & dif > prec) {
                  Lambda0.last = H.base(t, lambda = lambda.last, 
                    dist = dist, part = part)
			r = fail.cluster(delta, ind)
			A = fail.cluster(Lambda0.last, cluster)
			l0=lgamma(phi.last+r)-(phi.last+r)*log(theta.last+A)
			l1=l0+log(phi.last+r)-log(theta.last+A)
			l2=l1+log(phi.last+r+1)-log(theta.last+A)
			lmax=pmax(l0, l1, l2)
			den=exp(l0-lmax)+exp(l1-lmax)+exp(l2-lmax)
			tau0=exp(l0-lmax)/den
			tau1=exp(l1-lmax)/den
			tau2=exp(l2-lmax)/den
                  y.new = tau1+2*tau2
                  z.new = (phi.last+r+y.new)/(theta.last+A)
                  logz.new = tau0*digamma(phi.last+r)+tau1*digamma(phi.last+r+1)+tau2*digamma(phi.last+r+2)-log(theta.last+A)
                  aux.1 = optim(c(log(lambda.last)), 
                    observed.llike.wsu.dist.Q1.0, method = "BFGS", 
                    z = z.new, t = t, delta = delta, 
                    x = x, ind = ind, dist = dist, part=part)
			lambda.new = exp(aux.1$par)
                  phi.new = .brent.log(prof.WSU, 1e-04, 1e+04, 
			z = z.new, y = y.new, logz=logz.new, tau0=tau0, tau1=tau1, tau2=tau2)
		theta.new=theta.wsu(phi.new)
                  ## ECME: CM-steps on the observed log-likelihood (scale of the
                  ## baseline hazard, then frailty parameter); monotone in the likelihood
                  .ecme.env(observed.llike.0.wsu.dist, c("lambda.new", "phi.new"), scale = "lambda.new",
                    frail = c("phi.new"), lower = c(0, 1e-04), upper = c(Inf, 1e+04),
                    env = environment(), post = quote(theta.new <- theta.wsu(phi.new)), t = t, delta = delta, ind = cluster, 
                  part = part)
                  dif = max(abs(c(lambda.last, phi.last) - 
                    c(lambda.new, phi.new)))
                  theta.last = theta.new
			phi.last=phi.new
                  lambda.last = lambda.new
                  y.last = y.new
			z.last = z.new
			logz.last = logz.new
                  i = i + 1
                }
                aux.se = .hessian.sc(observed.llike.0.wsu.dist, x0 = c(lambda.last, 
                  phi.last), t = t, delta = delta, ind = cluster, 
                  part = part)
                se = sqrt(diag(.solve.sc(aux.se)))
			se[length(se)] = se[length(se)]*abs(grad(Var_U, phi.last))
                 llike.obs = -observed.llike.0.wsu.dist(c(lambda.last, 
                  phi.last), t = t, delta = delta, ind = cluster, 
                  part = part)
                para = c(lambda.new, Var_U(phi.new))
                names(para) = names(se) = c(paste("lambda", 1:length(part), 
                  sep = ""), "theta")
               if (dist.aux == "exponential") 
                  names(para) = names(se) = c("lambda", "theta")
            }
            if (ncol(x) > 0) {
                cox.aux = survreg(Surv(t, delta) ~ x, dist = "weibull")
                beta.last = -coef(cox.aux)[-1]/cox.aux$scale
                lambda.last = rep(1/mean(t[which(delta==1)]), 
                  length(part))
                ## starting values: piecewise exponential fit without frailty
                lambda.last = .pe.start(t, delta, part, c(x %*% beta.last))
                while (i <= max.iter & dif > prec) {
                  Lambda0.last = H.base(t, lambda = lambda.last, 
                    dist = dist, part = part)
			r = fail.cluster(delta, ind)
			A = fail.cluster(Lambda0.last*exp(x %*% beta.last), cluster)
			l0=lgamma(phi.last+r)-(phi.last+r)*log(theta.last+A)
			l1=l0+log(phi.last+r)-log(theta.last+A)
			l2=l1+log(phi.last+r+1)-log(theta.last+A)
			lmax=pmax(l0, l1, l2)
			den=exp(l0-lmax)+exp(l1-lmax)+exp(l2-lmax)
			tau0=exp(l0-lmax)/den
			tau1=exp(l1-lmax)/den
			tau2=exp(l2-lmax)/den
                  y.new = tau1+2*tau2
                  z.new = (phi.last+r+y.new)/(theta.last+A)
                  logz.new = tau0*digamma(phi.last+r)+tau1*digamma(phi.last+r+1)+tau2*digamma(phi.last+r+2)-log(theta.last+A)
                  aux.1 = optim(c(beta.last, log(lambda.last)), 
                    observed.llike.wsu.dist.Q1, method = "BFGS",
                    z = z.new, t = t, delta = delta, 
                    x = x, ind = ind, dist = dist, part=part)
			beta.new = aux.1$par[1:ncol(x)]
                  lambda.new = exp(aux.1$par[ncol(x) + 1:length(part)])
                  phi.new = .brent.log(prof.WSU, 1e-04, 1e+04, 
			z = z.new, y = y.new, logz=logz.new, tau0=tau0, tau1=tau1, tau2=tau2)
		theta.new=theta.wsu(phi.new)
                  ## ECME: CM-steps on the observed log-likelihood (scale of the
                  ## baseline hazard, then frailty parameter); monotone in the likelihood
                  .ecme.env(observed.llike.wsu.dist, c("beta.new", "lambda.new", "phi.new"), scale = "lambda.new",
                    frail = c("phi.new"), lower = c(-Inf, 0, 1e-04), upper = c(Inf, Inf, 1e+04),
                    env = environment(), post = quote(theta.new <- theta.wsu(phi.new)), t = t, x = x, delta = delta, 
                  ind = cluster, part = part)
                  dif = max(abs(c(beta.last, lambda.last, 
                    phi.last) - c(beta.new, lambda.new, 
                    phi.new)))
                  beta.last = beta.new
                  theta.last = theta.new
			phi.last=phi.new
                  lambda.last = lambda.new
                  y.last = y.new
			z.last = z.new
			logz.last = logz.new
                  i = i + 1
                }
                aux.se = .hessian.sc(observed.llike.wsu.dist, x0 = c(beta.last, 
                  lambda.last, phi.last), t = t, x = x, delta = delta, 
                  ind = cluster, part = part)
                se = sqrt(diag(.solve.sc(aux.se)))
			se[length(se)] = se[length(se)]*abs(grad(Var_U, phi.last))
                llike.obs = -observed.llike.wsu.dist(c(beta.last, 
                  lambda.last, phi.last), t = t, x = x, delta = delta, 
                  ind = cluster, part = part)
                para = c(beta.last, lambda.last, Var_U(phi.last))
                names(para) = names(se) = c(colnames(x), paste("lambda", 
                  1:length(part), sep = ""), "theta")
                if (dist.aux == "exponential") 
                  names(para) = names(se) = c(colnames(x), "lambda", 
                    "theta")
            }
            object.out <- list(coefficients = para, se = se, 
                z = z.new)
            class(object.out) <- "extrafrail"
            object.out$t <- t
            object.out$delta <- delta
            object.out$id <- cluster
            object.out$x <- x
            object.out$dist <- dist.aux
            object.out$dist.frail <- "WSU"
            object.out$tau <- .safe.num(tau.WSU(phi.last))
            object.out$logLik <- llike.obs
            if (dist.aux == "pe") 
                object.out$part <- part
        }
        ## Nonparametric baseline. Lambda0 is estimated by the Breslow estimator
        ## (jumps at the observed failure times) with the log of the current
        ## frailty predictions as offset (M1-step via coxph). The reported
        ## log-likelihood is the profile (NPMLE) log-likelihood
        ## l(beta, theta) = sum_i log[(-1)^r_i L^(r_i)(s_i)] + sum delta*x'beta
        ##                 + sum_k d_k log(dLambda0(t_k)),
        ## obtained by replacing Lambda0 by its Breslow estimate. It can be used
        ## to compare frailty distributions fitted with the same nonparametric
        ## baseline (AIC), but it is not comparable with the log-likelihood of
        ## models with a parametric baseline. Standard errors are obtained from
        ## the Hessian of the profile log-likelihood (see .np.profile.hess). For
        ## H0: theta = 0 (boundary of the parameter space) the LRT statistic has
        ## asymptotic null distribution 0.5*chi2(0) + 0.5*chi2(1). The algorithm is
        ## an ECME: after the coxph step, the scale of the Breslow estimator and
        ## the frailty parameter(s) are updated by maximizing this profile
        ## log-likelihood (see .ecme.np.env).
        if (dist == "np") {
            observed.llike.0.wsu <- function(eta, t, delta, ind, 
                cox.aux, pc = FALSE) {
                phi = eta
			theta=theta.wsu(phi) 
                Lambda0 = cumhazard.basal(t, cox.aux)
		    r = fail.cluster(delta, ind)
		    A = fail.cluster(Lambda0, cluster)
		    P1 = (phi + 2) * log(theta)+ lgamma(phi + r) - lgamma(phi)+log((theta + A)^2 +
       	  (phi + r) * (theta + A) + (phi + r) * (phi + r + 1)) -
	    	 log(theta^2 + phi * theta + phi * (phi + 1)) - (phi + r + 2) * log(theta + A)
                if (pc) return(P1)
                -sum(P1)
            }
            observed.llike.wsu <- function(eta, t, delta, x, ind, 
                cox.aux, pc = FALSE) {
                phi = eta[length(eta)]
                beta = eta[-length(eta)]
		theta=theta.wsu(phi)
                Lambda0 = cumhazard.basal(t, cox.aux)
		    r = fail.cluster(delta, ind)
		    A = fail.cluster(Lambda0*exp(x %*% beta), cluster)
		    P1 = (phi + 2) * log(theta)+ lgamma(phi + r) - lgamma(phi)+log((theta + A)^2 +
       	  (phi + r) * (theta + A) + (phi + r) * (phi + r + 1)) -
	    	 log(theta^2 + phi * theta + phi * (phi + 1)) - (phi + r + 2) * log(theta + A)
                P2 = delta * x %*% beta
                if (pc) return(P1)
                -(sum(P1) + sum(P2))
            }
            cumhazard.basal <- function(t, coxph.object) .breslow(t, 
                delta, coxph.object$lp.full)
            mm = length(t)
            phi.last = 1.7
		theta.last=theta.wsu(phi.last)
            z.last = rep(1, mm)
            logz.last = rep(-0.5, mm)
            y.last = rep(0.5, mm)
            dif = 10
            i = 1
            if (ncol(x) == 0) {
                while (i <= max.iter & dif > prec) {
                  cox.aux = coxph(Surv(t, delta) ~ offset(log(z.last[cluster])))
                  cox.aux$lp.full = log(z.last[cluster])
                  ## ECME: CM-steps on the observed (profile) log-likelihood: scale of
                  ## the Breslow estimator, then frailty parameter(s)
                  .ecme.np.env(observed.llike.0.wsu, beta = FALSE, frail = c("phi.last"),
                    lower = c(1e-04), upper = c(1e+04), env = environment(),
                    post = quote(theta.last <- theta.wsu(phi.last)), t = t, delta = delta, ind = cluster)
                  Lambda0.new = cumhazard.basal(t, cox.aux)
			r = fail.cluster(delta, ind)
			A = fail.cluster(Lambda0.new, cluster)
			l0=lgamma(phi.last+r)-(phi.last+r)*log(theta.last+A)
			l1=l0+log(phi.last+r)-log(theta.last+A)
			l2=l1+log(phi.last+r+1)-log(theta.last+A)
			lmax=pmax(l0, l1, l2)
			den=exp(l0-lmax)+exp(l1-lmax)+exp(l2-lmax)
			tau0=exp(l0-lmax)/den
			tau1=exp(l1-lmax)/den
			tau2=exp(l2-lmax)/den
                  y.new = tau1+2*tau2
                  z.new = (phi.last+r+y.new)/(theta.last+A)
                  logz.new = tau0*digamma(phi.last+r)+tau1*digamma(phi.last+r+1)+tau2*digamma(phi.last+r+2)-log(theta.last+A)
                  phi.new = .brent.log(prof.WSU, 1e-04, 1e+04, 
			z = z.new, y = y.new, logz=logz.new, tau0=tau0, tau1=tau1, tau2=tau2)
		theta.new=theta.wsu(phi.new)
                  ## the frailty parameter(s) of this iteration are the ECME ones
                  phi.new = phi.last
                  theta.new = theta.wsu(phi.new)
                  dif = max(abs(phi.last - phi.new))
                  dif = max(dif, .ecme.dif)
                  theta.last = theta.new
			phi.last=phi.new
                  y.last = y.new
			z.last = z.new
			logz.last = logz.new
                  i = i + 1
                }
                aux.se = .np.profile.hess(observed.llike.0.wsu, x0 = c(phi.last), nb = 0, env = environment(), 
                  t = t, delta = delta, ind = cluster)
                llike.obs = -observed.llike.0.wsu(c(phi.last), 
                  t = t, delta = delta, ind = cluster, cox.aux = cox.aux) + 
                  .breslow.jump.ll(t, delta, cox.aux$lp.full)
                se = sqrt(diag(.solve.sc(aux.se)))
			se[length(se)] = se[length(se)]*abs(grad(Var_U, phi.last))
                para = c(Var_U(phi.new))
                names(para) = names(se) = c("theta")
            }
            if (ncol(x) > 0) {
                cox.aux = coxph(Surv(t, delta) ~ x)
                beta.last = coef(cox.aux)
                while (i <= max.iter & dif > prec) {
                  cox.aux = coxph(Surv(t, delta) ~ x + offset(log(z.last[cluster])))
                  cox.aux$lp.full = c(x %*% coef(cox.aux)) + log(z.last[cluster])
                  beta.new = coef(cox.aux)
                  ## ECME: CM-steps on the observed (profile) log-likelihood: scale of
                  ## the Breslow estimator, then frailty parameter(s)
                  .ecme.np.env(observed.llike.wsu, beta = TRUE, frail = c("phi.last"),
                    lower = c(1e-04), upper = c(1e+04), env = environment(),
                    post = quote(theta.last <- theta.wsu(phi.last)), t = t, delta = delta, x = x, ind = cluster)
                  Lambda0.new = cumhazard.basal(t, cox.aux)
			r = fail.cluster(delta, ind)
			A = fail.cluster(Lambda0.new*exp(x %*% beta.new), cluster)
			l0=lgamma(phi.last+r)-(phi.last+r)*log(theta.last+A)
			l1=l0+log(phi.last+r)-log(theta.last+A)
			l2=l1+log(phi.last+r+1)-log(theta.last+A)
			lmax=pmax(l0, l1, l2)
			den=exp(l0-lmax)+exp(l1-lmax)+exp(l2-lmax)
			tau0=exp(l0-lmax)/den
			tau1=exp(l1-lmax)/den
			tau2=exp(l2-lmax)/den
                  y.new = tau1+2*tau2
                  z.new = (phi.last+r+y.new)/(theta.last+A)
                  logz.new = tau0*digamma(phi.last+r)+tau1*digamma(phi.last+r+1)+tau2*digamma(phi.last+r+2)-log(theta.last+A)
			phi.new = .brent.log(prof.WSU, 1e-04, 1e+04, 
			z = z.new, y = y.new, logz=logz.new, tau0=tau0, tau1=tau1, tau2=tau2)
		theta.new=theta.wsu(phi.new)
                  ## the frailty parameter(s) of this iteration are the ECME ones
                  phi.new = phi.last
                  theta.new = theta.wsu(phi.new)
                  dif = max(abs(c(beta.last, phi.last) - c(beta.new, phi.new)))
                  dif = max(dif, .ecme.dif)
                  beta.last = beta.new
                  theta.last = theta.new
			phi.last=phi.new
                  y.last = y.new
			z.last = z.new
			logz.last = logz.new
                  i = i + 1
                }
                aux.se = .np.profile.hess(observed.llike.wsu, x0 = c(beta.last, 
                  phi.last), nb = ncol(x), env = environment(), t = t, delta = delta, x = x, ind = cluster)
                llike.obs = -observed.llike.wsu(c(beta.last, 
                  phi.last), t = t, delta = delta, x = x, ind = cluster, 
                  cox.aux = cox.aux) + 
                  .breslow.jump.ll(t, delta, cox.aux$lp.full)
                se = sqrt(diag(.solve.sc(aux.se)))
			se[length(se)] = se[length(se)]*abs(grad(Var_U, phi.last))
                para = c(beta.new, Var_U(phi.new))
                names(para) = names(se) = c(colnames(x), "theta")
            }
            bb = list(time = sort(unique(t)))
            bb$hazard = .breslow(t, delta, cox.aux$lp.full, at = bb$time)
            Lambda0 = cbind(bb$time, bb$hazard)
            colnames(Lambda0) = c("time", "hazard")
            object.out <- list(coefficients = para, se = se, 
                z = z.new)
            class(object.out) <- "extrafrail"
            object.out$t <- t
            object.out$delta <- delta
            object.out$id <- cluster
            object.out$Lambda0 <- Lambda0
            object.out$logLik <- llike.obs
            object.out$x <- x
            object.out$dist <- dist
            object.out$dist.frail <- "WSU"
            object.out$tau <- .safe.num(tau.WSU(phi.last))
        }
        object.out$vcov <- .vcov.ef(aux.se, function(q) Var_U(q), 1, names(object.out$coefficients), object.out$se)
        object.out$iter <- i - 1
        object.out$converged <- (dif <= prec)
        object.out
    }
frailtyWSH <- function(formula, data, dist = "np", prec = 1e-04, 
        max.iter = 1000, part = NULL) {
##Corregido 14-08-26
	Var_U <- function(theta) {phi=0.5*(-(theta^2-theta+1)+sqrt((theta^2-theta+1)^2+4*theta^3));phi*(phi+1)*(theta^2+phi+2)/(theta^2*(theta^2+phi))-1}
        prof.WS <- function(theta, y, z, logz, nu.aux) {
		phi=0.5*(-(theta^2-theta+1)+sqrt((theta^2-theta+1)^2+4*theta^3))            
		kappa = nu.aux*lgamma(phi+1)+(1-nu.aux)*lgamma(phi)
            ll = (phi+2-y)*log(theta)-kappa+phi*logz-theta*z+y*log(phi)-log(theta^2+phi)
            -sum(ll)
        }
        fail.cluster <- function(delta, indice) as.vector(rowsum(as.vector(delta), 
            indice, reorder = TRUE))
        tau.WS <- function(theta) {
            aux.int <- function(x, theta) {
		phi=0.5*(-(theta^2-theta+1)+sqrt((theta^2-theta+1)^2+4*theta^3)) 
                L.z <- theta^(phi + 1) * (theta^2 + theta * x + phi)/((theta^2 + phi) * (theta + x)^(phi + 1))
                L2.z <-  theta^(phi + 1) * phi * (phi + 1) *(theta^2 + theta * x + phi + 2)/((theta^2 + phi) * (theta + x)^(phi + 3))
                x * L.z * L2.z
            }
            4 * integrate(aux.int, lower = 0, upper = Inf, theta=theta)$value - 1
        }
        if (dist == "weibull" || dist == "gompertz" || dist == "loglogistic") {
            observed.llike.0.ws.dist <- function(eta, t, delta, 
                ind, part = NULL) {
                rho = eta[1]
                lambda = eta[2]
                theta = eta[3]
		phi=0.5*(-(theta^2-theta+1)+sqrt((theta^2-theta+1)^2+4*theta^3)) 
                Lambda0 = H.base(t, lambda, rho, dist)
                log.lambda0 = h.base(t, lambda, rho, dist)
		    r = fail.cluster(delta, ind)
		    A = fail.cluster(Lambda0, cluster)
		    P1 = (phi+1)*log(theta)+lgamma(phi+r)-lgamma(phi)+log(theta^2+theta*A+phi+r)-log(theta^2+phi)-(phi+r+1)*log(theta+A)
                P2 = delta * log.lambda0
                -(sum(P1) + sum(P2))
            }
            observed.llike.ws.dist <- function(eta, t, delta, 
                x, ind, part = NULL) {
                beta = eta[1:ncol(x)]
                rho = eta[ncol(x) + 1]
                lambda = eta[ncol(x) + 2]
                theta = eta[ncol(x) + 3]
		phi=0.5*(-(theta^2-theta+1)+sqrt((theta^2-theta+1)^2+4*theta^3)) 
                Lambda0 = H.base(t, lambda, rho, dist)
                log.lambda0 = h.base(t, lambda, rho, dist)
		    r = fail.cluster(delta, ind)
		    A = fail.cluster(Lambda0*exp(x %*% beta), cluster)
		    P1 = (phi+1)*log(theta)+lgamma(phi+r)-lgamma(phi)+log(theta^2+theta*A+phi+r)-log(theta^2+phi)-(phi+r+1)*log(theta+A)
                P2 = delta * x %*% beta + delta * log.lambda0
                -(sum(P1) + sum(P2))
            }
            observed.llike.ws.dist.Q1.0 <- function(eta, 
                z, t, delta, x, ind, dist, part = NULL) {
                rho = exp(eta[1])
                lambda = exp(eta[2])
                Lambda0 = H.base(t, lambda, rho, dist)
                log.lambda0 = h.base(t, lambda, rho, dist)
                P1 = delta * log.lambda0 - z[ind] * Lambda0
                -sum(P1)
            }
            observed.llike.ws.dist.Q1 <- function(eta, 
                z, t, delta, x, ind, dist, part = NULL) {
                beta = eta[1:ncol(x)]
                rho = exp(eta[ncol(x) + 1])
                lambda = exp(eta[ncol(x) + 2])
                Lambda0 = H.base(t, lambda, rho, dist)
                log.lambda0 = h.base(t, lambda, rho, dist)
                P1 = delta * x %*% beta + delta * log.lambda0 - 
                  z[ind] * Lambda0 * exp(x %*% beta)
                -sum(P1)
            }
            mm = length(t)
            theta.last = 1.75
		phi.last=0.5*(-(theta.last^2-theta.last+1)+sqrt((theta.last^2-theta.last+1)^2+4*theta.last^3))
            z.last = rep(1, mm)
            logz.last = rep(-0.5, mm)
            y.last = rep(0.5, mm)
            dif = 10
            i = 1
            rho.last = 1
            lambda.last = 1
            if (ncol(x) == 0) {
                ## starting values: Weibull fit without frailty
                sr.aux = survreg(Surv(t, delta) ~ 1, dist = "weibull")
                rho.last = unname(1/sr.aux$scale)
                lambda.last = unname(exp(-coef(sr.aux)[1]/sr.aux$scale))
                if (dist == "gompertz") { gs <- .gomp.start(t, delta, NULL, cluster); rho.last <- gs$rho; lambda.last <- gs$lambda }
                if (dist == "loglogistic") { gs <- .llog.start(t, delta, NULL, cluster); rho.last <- gs$rho; lambda.last <- gs$lambda }
                while (i <= max.iter & dif > prec) {
                  Lambda0.last = H.base(t, lambda.last, rho.last, 
                    dist)
			r = fail.cluster(delta, ind)
			A = fail.cluster(Lambda0.last, cluster)
			a.0=phi.last+r
			a.1=phi.last+r+1
			b=theta.last+A
			xi0.aux=lgamma(a.0)-a.0*log(b)
			xi1.aux=lgamma(a.1)-a.1*log(b)-log(theta.last)
                  nu.aux = plogis(xi1.aux - xi0.aux)
                  y.new = nu.aux
                  z.new = (phi.last+r+y.new)/(theta.last+A)
                  logz.new = nu.aux*digamma(phi.last+r+1)+(1-nu.aux)*digamma(phi.last+r)-log(b)
                  aux.1 = optim(c(log(rho.last), log(lambda.last)), 
                    observed.llike.ws.dist.Q1.0, method = "BFGS", 
                    z = z.new, t = t, delta = delta, 
                    x = x, ind = ind, dist = dist)
                  rho.new = exp(aux.1$par[1])
                  lambda.new = exp(aux.1$par[2])
                  theta.new = .brent.log(prof.WS, 1e-04, 1e+04, 
			z = z.new, y = y.new, logz=logz.new, nu.aux=nu.aux)
		phi.new=0.5*(-(theta.new^2-theta.new+1)+sqrt((theta.new^2-theta.new+1)^2+4*theta.new^3))
                  ## ECME: CM-steps on the observed log-likelihood (scale of the
                  ## baseline hazard, then frailty parameter); monotone in the likelihood
                  .ecme.env(observed.llike.0.ws.dist, c("rho.new", "lambda.new", "theta.new"), scale = "lambda.new",
                    frail = c("theta.new"), lower = c(0, 0, 1e-04), upper = c(Inf, Inf, 1e+04),
                    env = environment(), post = quote(phi.new <- 0.5*(-(theta.new^2-theta.new+1)+sqrt((theta.new^2-theta.new+1)^2+4*theta.new^3))), t = t, delta = delta, 
                  ind = cluster)
                  dif = max(abs(c(rho.last, lambda.last, theta.last) - 
                    c(rho.new, lambda.new, theta.new)))
                  theta.last = theta.new
			phi.last=phi.new
                  rho.last = rho.new
                  lambda.last = lambda.new
                  y.last = y.new
			z.last = z.new
			logz.last = logz.new
                  i = i + 1
                }
                aux.se = .hessian.sc(observed.llike.0.ws.dist, x0 = c(rho.last, 
                  lambda.last, theta.last), t = t, delta = delta, 
                  ind = cluster)
                se = sqrt(diag(.solve.sc(aux.se)))
                llike.obs = -observed.llike.0.ws.dist(c(rho.last, 
                  lambda.last, theta.last), t = t, delta = delta, 
                  ind = cluster)
                para = c(rho.new, lambda.new, Var_U(theta.new))
			se[length(se)] = se[length(se)]*abs(grad(Var_U, theta.last))
                names(para) = names(se) = c("rho", "lambda", 
                  "theta")
            }
            if (ncol(x) > 0) {
                cox.aux = survreg(Surv(t, delta) ~ x, dist = "weibull", data=data)
                beta.last = -coef(cox.aux)[-1]/cox.aux$scale
                lambda.last = exp(-coef(cox.aux)[1]/cox.aux$scale)
                rho.last = 1/cox.aux$scale
                if (dist == "gompertz") { gs <- .gomp.start(t, delta, x, cluster); beta.last <- gs$beta; rho.last <- gs$rho; lambda.last <- gs$lambda }
                if (dist == "loglogistic") { gs <- .llog.start(t, delta, x, cluster); beta.last <- gs$beta; rho.last <- gs$rho; lambda.last <- gs$lambda }
                while (i <= max.iter & dif > prec) {
                  Lambda0.last = H.base(t, lambda.last, rho.last, 
                    dist)
			r = fail.cluster(delta, ind)
			A = fail.cluster(Lambda0.last*exp(x %*% beta.last), cluster)
			a.0=phi.last+r
			a.1=phi.last+r+1
			b=theta.last+A
			xi0.aux=lgamma(a.0)-a.0*log(b)
			xi1.aux=lgamma(a.1)-a.1*log(b)-log(theta.last)
                  nu.aux = plogis(xi1.aux - xi0.aux)
                  y.new = nu.aux
                  z.new = (phi.last+r+y.new)/(theta.last+A)
                  logz.new = nu.aux*digamma(phi.last+r+1)+(1-nu.aux)*digamma(phi.last+r)-log(b)
                  aux.1 = optim(c(beta.last, log(rho.last), log(lambda.last)), 
                    observed.llike.ws.dist.Q1, method = "BFGS", 
                    z = z.new, t = t, delta = delta, 
                    x = x, ind = ind, dist = dist)
                  beta.new = aux.1$par[1:ncol(x)]
                  rho.new = exp(aux.1$par[ncol(x) + 1])
                  lambda.new = exp(aux.1$par[ncol(x) + 2])
                  theta.new = .brent.log(prof.WS, 1e-04, 1e+04, 
			z = z.new, y = y.new, logz=logz.new, nu.aux=nu.aux)
		phi.new=0.5*(-(theta.new^2-theta.new+1)+sqrt((theta.new^2-theta.new+1)^2+4*theta.new^3))
                  ## ECME: CM-steps on the observed log-likelihood (scale of the
                  ## baseline hazard, then frailty parameter); monotone in the likelihood
                  .ecme.env(observed.llike.ws.dist, c("beta.new", "rho.new", "lambda.new", "theta.new"), scale = "lambda.new",
                    frail = c("theta.new"), lower = c(-Inf, 0, 0, 1e-04), upper = c(Inf, Inf, Inf, 1e+04),
                    env = environment(), post = quote(phi.new <- 0.5*(-(theta.new^2-theta.new+1)+sqrt((theta.new^2-theta.new+1)^2+4*theta.new^3))), t = t, 
                  x = x, delta = delta, ind = cluster)
                  dif = max(abs(c(beta.last, rho.last, lambda.last, 
                    theta.last) - c(beta.new, rho.new, lambda.new, 
                    theta.new)))
                  beta.last = beta.new
                  theta.last = theta.new
			phi.last=phi.new
                  rho.last = rho.new
                  lambda.last = lambda.new
                  y.last = y.new
			z.last = z.new
			logz.last = logz.new
                  i = i + 1
                }
		aux.se = .hessian.sc(observed.llike.ws.dist, x0 = c(beta.last, 
                  rho.last, lambda.last, theta.last), t = t, 
                  x = x, delta = delta, ind = cluster)
                se = sqrt(diag(.solve.sc(aux.se)))
			se[length(se)] = se[length(se)]*abs(grad(Var_U, theta.last))
                llike.obs = -observed.llike.ws.dist(c(beta.last, 
                  rho.last, lambda.last, theta.last), t = t, 
                  x = x, delta = delta, ind = cluster)
                para = c(beta.new, rho.new, lambda.new, Var_U(theta.new))
                names(para) = names(se) = c(colnames(x), "rho", 
                  "lambda", "theta")
            }
            object.out <- list(coefficients = para, se = se, 
                z = z.new)
            class(object.out) <- "extrafrail"
            object.out$t <- t
            object.out$delta <- delta
            object.out$id <- cluster
            object.out$x <- x
            object.out$dist <- dist
            object.out$dist.frail <- "WSH"
            object.out$tau <- .safe.num(tau.WS(theta.last))
            object.out$logLik <- llike.obs
        }
        if (dist == "pe" | dist == "exponential") {
            dist.aux = "pe"
            if (dist == "exponential") {
                dist = "pe"
                part = 0
                dist.aux = "exponential"
            }
            observed.llike.0.ws.dist <- function(eta, t, delta, 
                ind, part = NULL) {
                lambda = eta[1:length(part)]
                theta = eta[length(part) + 1]
		phi=0.5*(-(theta^2-theta+1)+sqrt((theta^2-theta+1)^2+4*theta^3)) 
                Lambda0 = H.base(t, lambda = lambda, dist = dist, 
                  part = part)
                log.lambda0 = h.base(t, lambda = lambda, dist = dist, 
                  part = part)
		    r = fail.cluster(delta, ind)
		    A = fail.cluster(Lambda0, cluster)
		    P1 = (phi+1)*log(theta)+lgamma(phi+r)-lgamma(phi)+log(theta^2+theta*A+phi+r)-log(theta^2+phi)-(phi+r+1)*log(theta+A)
                P2 = delta * log.lambda0
                -(sum(P1) + sum(P2))
            }
            observed.llike.ws.dist <- function(eta, t, delta, 
                x, ind, part = NULL) {
                beta = eta[1:ncol(x)]
                lambda = eta[ncol(x) + 1:length(part)]
                theta = eta[ncol(x) + length(part) + 1]
		phi=0.5*(-(theta^2-theta+1)+sqrt((theta^2-theta+1)^2+4*theta^3)) 
                Lambda0 = H.base(t, lambda = lambda, dist = dist, 
                  part = part)
                log.lambda0 = h.base(t, lambda = lambda, dist = dist, 
                  part = part)
		    r = fail.cluster(delta, ind)
		    A = fail.cluster(Lambda0*exp(x %*% beta), cluster)
		    P1 = (phi+1)*log(theta)+lgamma(phi+r)-lgamma(phi)+log(theta^2+theta*A+phi+r)-log(theta^2+phi)-(phi+r+1)*log(theta+A)
                P2 = delta * x %*% beta + delta * log.lambda0
                -(sum(P1) + sum(P2))
            }
            observed.llike.ws.dist.Q1.0 <- function(eta, 
                z, t, delta, x, ind, dist, part = NULL) {
                lambda = exp(eta[1:length(part)])
                Lambda0 = H.base(t, lambda = lambda, dist = dist, 
                  part = part)
                log.lambda0 = h.base(t, lambda = lambda, dist = dist, 
                  part = part)
                P1 = delta * log.lambda0 - z[ind] * Lambda0
                -sum(P1)
            }
            observed.llike.ws.dist.Q1 <- function(eta, 
                z, t, delta, x, ind, dist, part = NULL) {
                beta = eta[1:ncol(x)]
                lambda = exp(eta[ncol(x) + 1:length(part)])
                Lambda0 = H.base(t, lambda = lambda, dist = dist, 
                  part = part)
                log.lambda0 = h.base(t, lambda = lambda, dist = dist, 
                  part = part)
                P1 = delta * x %*% beta + delta * log.lambda0 - 
                  z[ind] * Lambda0 * exp(x %*% beta)
                -sum(P1)
            }
            mm = length(t)
            theta.last = 1.75
		phi.last=0.5*(-(theta.last^2-theta.last+1)+sqrt((theta.last^2-theta.last+1)^2+4*theta.last^3))
            z.last = rep(1, mm)
            logz.last = rep(-0.5, mm)
            y.last = rep(0.5, mm)
            dif = 10
            i = 1
                lambda.last = rep(1/mean(t[which(delta==1)]), 
                  length(part))
            if (ncol(x) == 0) {
                ## starting values: piecewise exponential fit without frailty
                lambda.last = .pe.start(t, delta, part, 0)
                while (i <= max.iter & dif > prec) {
                  Lambda0.last = H.base(t, lambda = lambda.last, 
                    dist = dist, part = part)
			r = fail.cluster(delta, ind)
			A = fail.cluster(Lambda0.last, cluster)
			a.0=phi.last+r
			a.1=phi.last+r+1
			b=theta.last+A
			xi0.aux=lgamma(a.0)-a.0*log(b)
			xi1.aux=lgamma(a.1)-a.1*log(b)-log(theta.last)
			nu.aux = plogis(xi1.aux - xi0.aux)
                   y.new = nu.aux
                  z.new = (phi.last+r+y.new)/(theta.last+A)
                  logz.new = nu.aux*digamma(phi.last+r+1)+(1-nu.aux)*digamma(phi.last+r)-log(b)
                  aux.1 = optim(c(log(lambda.last)), 
                    observed.llike.ws.dist.Q1.0, method = "BFGS", 
                    z = z.new, t = t, delta = delta, 
                    x = x, ind = ind, dist = dist, part=part)
			lambda.new = exp(aux.1$par)
                  theta.new = .brent.log(prof.WS, 1e-04, 1e+04, 
			z = z.new, y = y.new, logz=logz.new, nu.aux=nu.aux)
		phi.new=0.5*(-(theta.new^2-theta.new+1)+sqrt((theta.new^2-theta.new+1)^2+4*theta.new^3))
                  ## ECME: CM-steps on the observed log-likelihood (scale of the
                  ## baseline hazard, then frailty parameter); monotone in the likelihood
                  .ecme.env(observed.llike.0.ws.dist, c("lambda.new", "theta.new"), scale = "lambda.new",
                    frail = c("theta.new"), lower = c(0, 1e-04), upper = c(Inf, 1e+04),
                    env = environment(), post = quote(phi.new <- 0.5*(-(theta.new^2-theta.new+1)+sqrt((theta.new^2-theta.new+1)^2+4*theta.new^3))), t = t, delta = delta, ind = cluster, 
                  part = part)
                  dif = max(abs(c(lambda.last, theta.last) - 
                    c(lambda.new, theta.new)))
                  theta.last = theta.new
			phi.last=phi.new
                  lambda.last = lambda.new
                  y.last = y.new
			z.last = z.new
			logz.last = logz.new
                  i = i + 1
                }
                aux.se = .hessian.sc(observed.llike.0.ws.dist, x0 = c(lambda.last, 
                  theta.last), t = t, delta = delta, ind = cluster, 
                  part = part)
                se = sqrt(diag(.solve.sc(aux.se)))
			se[length(se)] = se[length(se)]*abs(grad(Var_U, theta.last))
                 llike.obs = -observed.llike.0.ws.dist(c(lambda.last, 
                  theta.last), t = t, delta = delta, ind = cluster, 
                  part = part)
                para = c(lambda.new, Var_U(theta.new))
                names(para) = names(se) = c(paste("lambda", 1:length(part), 
                  sep = ""), "theta")
               if (dist.aux == "exponential") 
                  names(para) = names(se) = c("lambda", "theta")
            }
            if (ncol(x) > 0) {
                cox.aux = survreg(Surv(t, delta) ~ x, dist = "weibull")
                beta.last = -coef(cox.aux)[-1]/cox.aux$scale
                lambda.last = rep(1/mean(t[which(delta==1)]), 
                  length(part))
                ## starting values: piecewise exponential fit without frailty
                lambda.last = .pe.start(t, delta, part, c(x %*% beta.last))
                while (i <= max.iter & dif > prec) {
                  Lambda0.last = H.base(t, lambda = lambda.last, 
                    dist = dist, part = part)
			r = fail.cluster(delta, ind)
			A = fail.cluster(Lambda0.last*exp(x %*% beta.last), cluster)
			a.0=phi.last+r
			a.1=phi.last+r+1
			b=theta.last+A
			xi0.aux=lgamma(a.0)-a.0*log(b)
			xi1.aux=lgamma(a.1)-a.1*log(b)-log(theta.last)
			nu.aux = plogis(xi1.aux - xi0.aux)
                  y.new = nu.aux
                  z.new = (phi.last+r+y.new)/(theta.last+A)
                  logz.new = nu.aux*digamma(phi.last+r+1)+(1-nu.aux)*digamma(phi.last+r)-log(b)
                  aux.1 = optim(c(beta.last, log(lambda.last)), 
                    observed.llike.ws.dist.Q1, method = "BFGS",
                    z = z.new, t = t, delta = delta, 
                    x = x, ind = ind, dist = dist, part=part)
			beta.new = aux.1$par[1:ncol(x)]
                  lambda.new = exp(aux.1$par[ncol(x) + 1:length(part)])
                  theta.new = .brent.log(prof.WS, 1e-04, 1e+04, 
			z = z.new, y = y.new, logz=logz.new, nu.aux=nu.aux)
		phi.new=0.5*(-(theta.new^2-theta.new+1)+sqrt((theta.new^2-theta.new+1)^2+4*theta.new^3))
                  ## ECME: CM-steps on the observed log-likelihood (scale of the
                  ## baseline hazard, then frailty parameter); monotone in the likelihood
                  .ecme.env(observed.llike.ws.dist, c("beta.new", "lambda.new", "theta.new"), scale = "lambda.new",
                    frail = c("theta.new"), lower = c(-Inf, 0, 1e-04), upper = c(Inf, Inf, 1e+04),
                    env = environment(), post = quote(phi.new <- 0.5*(-(theta.new^2-theta.new+1)+sqrt((theta.new^2-theta.new+1)^2+4*theta.new^3))), t = t, x = x, delta = delta, 
                  ind = cluster, part = part)
                  dif = max(abs(c(beta.last, lambda.last, 
                    theta.last) - c(beta.new, lambda.new, 
                    theta.new)))
                  beta.last = beta.new
                  theta.last = theta.new
			phi.last=phi.new
                  lambda.last = lambda.new
                  y.last = y.new
			z.last = z.new
			logz.last = logz.new
                  i = i + 1
                }
                aux.se = .hessian.sc(observed.llike.ws.dist, x0 = c(beta.last, 
                  lambda.last, theta.last), t = t, x = x, delta = delta, 
                  ind = cluster, part = part)
                se = sqrt(diag(.solve.sc(aux.se)))
			se[length(se)] = se[length(se)]*abs(grad(Var_U, theta.last))
                llike.obs = -observed.llike.ws.dist(c(beta.last, 
                  lambda.last, theta.last), t = t, x = x, delta = delta, 
                  ind = cluster, part = part)
                para = c(beta.last, lambda.last, Var_U(theta.last))
                names(para) = names(se) = c(colnames(x), paste("lambda", 
                  1:length(part), sep = ""), "theta")
                if (dist.aux == "exponential") 
                  names(para) = names(se) = c(colnames(x), "lambda", 
                    "theta")
            }
            object.out <- list(coefficients = para, se = se, 
                z = z.new)
            class(object.out) <- "extrafrail"
            object.out$t <- t
            object.out$delta <- delta
            object.out$id <- cluster
            object.out$x <- x
            object.out$dist <- dist.aux
            object.out$dist.frail <- "WSH"
            object.out$tau <- .safe.num(tau.WS(theta.last))
            object.out$logLik <- llike.obs
            if (dist.aux == "pe") 
                object.out$part <- part
        }
        ## Nonparametric baseline. Lambda0 is estimated by the Breslow estimator
        ## (jumps at the observed failure times) with the log of the current
        ## frailty predictions as offset (M1-step via coxph). The reported
        ## log-likelihood is the profile (NPMLE) log-likelihood
        ## l(beta, theta) = sum_i log[(-1)^r_i L^(r_i)(s_i)] + sum delta*x'beta
        ##                 + sum_k d_k log(dLambda0(t_k)),
        ## obtained by replacing Lambda0 by its Breslow estimate. It can be used
        ## to compare frailty distributions fitted with the same nonparametric
        ## baseline (AIC), but it is not comparable with the log-likelihood of
        ## models with a parametric baseline. Standard errors are obtained from
        ## the Hessian of the profile log-likelihood (see .np.profile.hess). For
        ## H0: theta = 0 (boundary of the parameter space) the LRT statistic has
        ## asymptotic null distribution 0.5*chi2(0) + 0.5*chi2(1). The algorithm is
        ## an ECME: after the coxph step, the scale of the Breslow estimator and
        ## the frailty parameter(s) are updated by maximizing this profile
        ## log-likelihood (see .ecme.np.env).
        if (dist == "np") {
            observed.llike.0.ws <- function(eta, t, delta, ind, 
                cox.aux, pc = FALSE) {
                theta = eta
			phi=0.5*(-(theta^2-theta+1)+sqrt((theta^2-theta+1)^2+4*theta^3)) 
                Lambda0 = cumhazard.basal(t, cox.aux)
		    r = fail.cluster(delta, ind)
		    A = fail.cluster(Lambda0, cluster)
		    P1 = (phi+1)*log(theta)+lgamma(phi+r)-lgamma(phi)+log(theta^2+theta*A+phi+r)-log(theta^2+phi)-(phi+r+1)*log(theta+A)
                if (pc) return(P1)
                -sum(P1)
            }
            observed.llike.ws <- function(eta, t, delta, x, ind, 
                cox.aux, pc = FALSE) {
                theta = eta[length(eta)]
                beta = eta[-length(eta)]
		phi=0.5*(-(theta^2-theta+1)+sqrt((theta^2-theta+1)^2+4*theta^3)) 
                Lambda0 = cumhazard.basal(t, cox.aux)
		    r = fail.cluster(delta, ind)
		    A = fail.cluster(Lambda0*exp(x %*% beta), cluster)
		    P1 = (phi+1)*log(theta)+lgamma(phi+r)-lgamma(phi)+log(theta^2+theta*A+phi+r)-log(theta^2+phi)-(phi+r+1)*log(theta+A)
                P2 = delta * x %*% beta
                if (pc) return(P1)
                -(sum(P1) + sum(P2))
            }
            cumhazard.basal <- function(t, coxph.object) .breslow(t, 
                delta, coxph.object$lp.full)
            mm = length(t)
            theta.last = 1.75
		phi.last=0.5*(-(theta.last^2-theta.last+1)+sqrt((theta.last^2-theta.last+1)^2+4*theta.last^3))
            z.last = rep(1, mm)
            logz.last = rep(-0.5, mm)
            y.last = rep(0.5, mm)
            dif = 10
            i = 1
            if (ncol(x) == 0) {
                while (i <= max.iter & dif > prec) {
                  cox.aux = coxph(Surv(t, delta) ~ offset(log(z.last[cluster])))
                  cox.aux$lp.full = log(z.last[cluster])
                  ## ECME: CM-steps on the observed (profile) log-likelihood: scale of
                  ## the Breslow estimator, then frailty parameter(s)
                  .ecme.np.env(observed.llike.0.ws, beta = FALSE, frail = c("theta.last"),
                    lower = c(1e-04), upper = c(1e+04), env = environment(),
                    post = quote(phi.last <- 0.5*(-(theta.last^2-theta.last+1)+sqrt((theta.last^2-theta.last+1)^2+4*theta.last^3))), t = t, delta = delta, ind = cluster)
                  Lambda0.new = cumhazard.basal(t, cox.aux)
			r = fail.cluster(delta, ind)
			A = fail.cluster(Lambda0.new, cluster)
			a.0=phi.last+r
			a.1=phi.last+r+1
			b=theta.last+A
			xi0.aux=lgamma(a.0)-a.0*log(b)
			xi1.aux=lgamma(a.1)-a.1*log(b)-log(theta.last)
                  nu.aux = plogis(xi1.aux - xi0.aux)
                  y.new = nu.aux
                  z.new = (phi.last+r+y.new)/(theta.last+A)
                  logz.new = nu.aux*digamma(phi.last+r+1)+(1-nu.aux)*digamma(phi.last+r)-log(b)
                  theta.new = .brent.log(prof.WS, 1e-04, 1e+04, 
			z = z.new, y = y.new, logz=logz.new, nu.aux=nu.aux)
		phi.new=0.5*(-(theta.new^2-theta.new+1)+sqrt((theta.new^2-theta.new+1)^2+4*theta.new^3))
                  ## the frailty parameter(s) of this iteration are the ECME ones
                  theta.new = theta.last
                  phi.new = 0.5*(-(theta.new^2-theta.new+1)+sqrt((theta.new^2-theta.new+1)^2+4*theta.new^3))
                  dif = max(abs(theta.last - theta.new))
                  dif = max(dif, .ecme.dif)
                  theta.last = theta.new
			phi.last=phi.new
                  y.last = y.new
			z.last = z.new
			logz.last = logz.new
                  i = i + 1
                }
                aux.se = .np.profile.hess(observed.llike.0.ws, x0 = c(theta.last), nb = 0, env = environment(), 
                  t = t, delta = delta, ind = cluster)
                llike.obs = -observed.llike.0.ws(c(theta.last), 
                  t = t, delta = delta, ind = cluster, cox.aux = cox.aux) + 
                  .breslow.jump.ll(t, delta, cox.aux$lp.full)
                se = sqrt(diag(.solve.sc(aux.se)))
			se[length(se)] = se[length(se)]*abs(grad(Var_U, theta.last))
                para = c(Var_U(theta.new))
                names(para) = names(se) = c("theta")
            }
            if (ncol(x) > 0) {
                cox.aux = coxph(Surv(t, delta) ~ x)
                beta.last = coef(cox.aux)
                while (i <= max.iter & dif > prec) {
                  cox.aux = coxph(Surv(t, delta) ~ x + offset(log(z.last[cluster])))
                  cox.aux$lp.full = c(x %*% coef(cox.aux)) + log(z.last[cluster])
                  beta.new = coef(cox.aux)
                  ## ECME: CM-steps on the observed (profile) log-likelihood: scale of
                  ## the Breslow estimator, then frailty parameter(s)
                  .ecme.np.env(observed.llike.ws, beta = TRUE, frail = c("theta.last"),
                    lower = c(1e-04), upper = c(1e+04), env = environment(),
                    post = quote(phi.last <- 0.5*(-(theta.last^2-theta.last+1)+sqrt((theta.last^2-theta.last+1)^2+4*theta.last^3))), t = t, delta = delta, x = x, ind = cluster)
                  Lambda0.new = cumhazard.basal(t, cox.aux)
			r = fail.cluster(delta, ind)
			A = fail.cluster(Lambda0.new*exp(x %*% beta.new), cluster)
			a.0=phi.last+r
			a.1=phi.last+r+1
			b=theta.last+A
			xi0.aux=lgamma(a.0)-a.0*log(b)
			xi1.aux=lgamma(a.1)-a.1*log(b)-log(theta.last)
			nu.aux = plogis(xi1.aux - xi0.aux)
                  y.new = nu.aux
                  z.new = (phi.last+r+y.new)/(theta.last+A)
                  logz.new = nu.aux*digamma(phi.last+r+1)+(1-nu.aux)*digamma(phi.last+r)-log(b)
			theta.new = .brent.log(prof.WS, 1e-04, 1e+04, 
			z = z.new, y = y.new, logz=logz.new, nu.aux=nu.aux)
		phi.new=0.5*(-(theta.new^2-theta.new+1)+sqrt((theta.new^2-theta.new+1)^2+4*theta.new^3))
                  ## the frailty parameter(s) of this iteration are the ECME ones
                  theta.new = theta.last
                  phi.new = 0.5*(-(theta.new^2-theta.new+1)+sqrt((theta.new^2-theta.new+1)^2+4*theta.new^3))
                  dif = max(abs(c(beta.last, theta.last) - c(beta.new, theta.new)))
                  dif = max(dif, .ecme.dif)
                  beta.last = beta.new
                  theta.last = theta.new
			phi.last=phi.new
                  y.last = y.new
			z.last = z.new
			logz.last = logz.new
                  i = i + 1
                }
                aux.se = .np.profile.hess(observed.llike.ws, x0 = c(beta.last, 
                  theta.last), nb = ncol(x), env = environment(), t = t, delta = delta, x = x, ind = cluster)
                llike.obs = -observed.llike.ws(c(beta.last, 
                  theta.last), t = t, delta = delta, x = x, ind = cluster, 
                  cox.aux = cox.aux) + 
                  .breslow.jump.ll(t, delta, cox.aux$lp.full)
                se = sqrt(diag(.solve.sc(aux.se)))
			se[length(se)] = se[length(se)]*abs(grad(Var_U, theta.last))
                para = c(beta.new, Var_U(theta.new))
                names(para) = names(se) = c(colnames(x), "theta")
            }
            bb = list(time = sort(unique(t)))
            bb$hazard = .breslow(t, delta, cox.aux$lp.full, at = bb$time)
            Lambda0 = cbind(bb$time, bb$hazard)
            colnames(Lambda0) = c("time", "hazard")
            object.out <- list(coefficients = para, se = se, 
                z = z.new)
            class(object.out) <- "extrafrail"
            object.out$t <- t
            object.out$delta <- delta
            object.out$id <- cluster
            object.out$Lambda0 <- Lambda0
            object.out$logLik <- llike.obs
            object.out$x <- x
            object.out$dist <- dist
            object.out$dist.frail <- "WSH"
            object.out$tau <- .safe.num(tau.WS(theta.last))
        }
        object.out$vcov <- .vcov.ef(aux.se, function(q) Var_U(q), 1, names(object.out$coefficients), object.out$se)
        object.out$iter <- i - 1
        object.out$converged <- (dif <= prec)
        object.out
    }
frailtyWAK <- function(formula, data, dist = "np", prec = 1e-04, 
        max.iter = 1000, part = NULL) {
##phi.ak corrected 14-08-26
phi.ak <- function(theta) {
    if (any(theta <= 0))
        stop("theta must be positive")
    cbrt <- function(x)
        sign(x) * abs(x)^(1/3)
    phi.one <- function(th) {
        p <- (2*th^2 + 3*th - 3) / 3
        q <- -th * (20*th^2 + 18*th + 9) / 27
        Delta <- (q/2)^2 + (p/3)^3
        if (Delta >= 0) {
            u <- cbrt(-q/2 + sqrt(Delta))
            v <- cbrt(-q/2 - sqrt(Delta))
            phi <- (th - 3)/3 + u + v
        } else {
            r <- 2 * sqrt(-p/3)
            arg <- (3*q/(2*p)) * sqrt(-3/p)
            arg <- max(-1, min(1, arg))
            u <- r * cos(acos(arg)/3)
            phi <- (th - 3)/3 + u
        }
        phi
    }
    sapply(theta, phi.one)
}
	Var_U <- function(theta) {phi=phi.ak(theta);phi*(phi + 1)*(theta^2 + (phi + 2)*(phi + 3))/(theta^2 * (theta^2 + phi*(phi + 1))) - 1}
        prof.AK <- function(theta, y, z, logz, nu.aux) {
		phi=phi.ak(theta)
            ll = (phi+2)*log(theta)-lgamma(phi)+phi*logz-theta*z-log(theta^2+phi*(phi+1))
            -sum(ll)
        }
        fail.cluster <- function(delta, indice) as.vector(rowsum(as.vector(delta), 
            indice, reorder = TRUE))
        tau.AK <- function(theta) {
            aux.int <- function(x, theta) {
		phi=phi.ak(theta)
                L.z <-  theta^(phi + 2) *((theta + x)^2 + phi*(phi + 1))/((theta^2 + phi*(phi + 1)) *(theta + x)^(phi + 2))
                L2.z <-  theta^(phi + 2)*phi*(phi + 1)*((theta + x)^2 + (phi + 2)*(phi + 3))/((theta^2 + phi*(phi + 1))*(theta + x)^(phi + 4))
                x * L.z * L2.z
            }
            4 * integrate(aux.int, lower = 0, upper = Inf, theta=theta)$value - 1
        }
        if (dist == "weibull" || dist == "gompertz" || dist == "loglogistic") {
            observed.llike.0.ak.dist <- function(eta, t, delta, 
                ind, part = NULL) {
                rho = eta[1]
                lambda = eta[2]
                theta = eta[3]
		phi=phi.ak(theta)
                Lambda0 = H.base(t, lambda, rho, dist)
                log.lambda0 = h.base(t, lambda, rho, dist)
		    r = fail.cluster(delta, ind)
		    A = fail.cluster(Lambda0, cluster)
		    P1 = (phi + 2) * log(theta)+lgamma(phi + r)-lgamma(phi) +log((theta + A)^2 + (phi + r) * (phi + r + 1))-log(theta^2 + phi * (phi + 1)) -(phi + r + 2) * log(theta + A)
                P2 = delta * log.lambda0
                -(sum(P1) + sum(P2))
            }
            observed.llike.ak.dist <- function(eta, t, delta, 
                x, ind, part = NULL) {
                beta = eta[1:ncol(x)]
                rho = eta[ncol(x) + 1]
                lambda = eta[ncol(x) + 2]
                theta = eta[ncol(x) + 3]
		phi=phi.ak(theta)
                Lambda0 = H.base(t, lambda, rho, dist)
                log.lambda0 = h.base(t, lambda, rho, dist)
		    r = fail.cluster(delta, ind)
		    A = fail.cluster(Lambda0*exp(x %*% beta), cluster)
		    P1 = (phi + 2) * log(theta)+lgamma(phi + r)-lgamma(phi) +log((theta + A)^2 + (phi + r) * (phi + r + 1))-log(theta^2 + phi * (phi + 1)) -(phi + r + 2) * log(theta + A)
                P2 = delta * x %*% beta + delta * log.lambda0
                -(sum(P1) + sum(P2))
            }
            observed.llike.ak.dist.Q1.0 <- function(eta, 
                z, t, delta, x, ind, dist, part = NULL) {
                rho = exp(eta[1])
                lambda = exp(eta[2])
                Lambda0 = H.base(t, lambda, rho, dist)
                log.lambda0 = h.base(t, lambda, rho, dist)
                P1 = delta * log.lambda0 - z[ind] * Lambda0
                -sum(P1)
            }
            observed.llike.ak.dist.Q1 <- function(eta, 
                z, t, delta, x, ind, dist, part = NULL) {
                beta = eta[1:ncol(x)]
                rho = exp(eta[ncol(x) + 1])
                lambda = exp(eta[ncol(x) + 2])
                Lambda0 = H.base(t, lambda, rho, dist)
                log.lambda0 = h.base(t, lambda, rho, dist)
                P1 = delta * x %*% beta + delta * log.lambda0 - 
                  z[ind] * Lambda0 * exp(x %*% beta)
                -sum(P1)
            }
            mm = length(t)
            theta.last = 10
		phi.last=phi.ak(theta.last)
            z.last = rep(1, mm)
            logz.last = rep(-0.5, mm)
            y.last = rep(0.5, mm)
            dif = 10
            i = 1
            rho.last = 1
            lambda.last = 1
            if (ncol(x) == 0) {
                ## starting values: Weibull fit without frailty
                sr.aux = survreg(Surv(t, delta) ~ 1, dist = "weibull")
                rho.last = unname(1/sr.aux$scale)
                lambda.last = unname(exp(-coef(sr.aux)[1]/sr.aux$scale))
                if (dist == "gompertz") { gs <- .gomp.start(t, delta, NULL, cluster); rho.last <- gs$rho; lambda.last <- gs$lambda }
                if (dist == "loglogistic") { gs <- .llog.start(t, delta, NULL, cluster); rho.last <- gs$rho; lambda.last <- gs$lambda }
                while (i <= max.iter & dif > prec) {
                  Lambda0.last = H.base(t, lambda.last, rho.last, 
                    dist)
			r = fail.cluster(delta, ind)
			A = fail.cluster(Lambda0.last, cluster)
			a.0=phi.last+r
			a.1=phi.last+r+2
			b=theta.last+A
			xi0.aux=lgamma(a.0)-a.0*log(b)
			xi1.aux=lgamma(a.1)-a.1*log(b)
                  nu.aux = plogis(xi1.aux - xi0.aux)
                  y.new = nu.aux
                  z.new = (phi.last+r+2*y.new)/(theta.last+A)
                  logz.new = nu.aux*digamma(phi.last+r+2)+(1-nu.aux)*digamma(phi.last+r)-log(b)
                  aux.1 = optim(c(log(rho.last), log(lambda.last)), 
                    observed.llike.ak.dist.Q1.0, method = "BFGS", 
                    z = z.new, t = t, delta = delta, 
                    x = x, ind = ind, dist = dist)
                  rho.new = exp(aux.1$par[1])
                  lambda.new = exp(aux.1$par[2])
                  theta.new = .brent.log(prof.AK, 1e-04, 1e+04, 
			z = z.new, y = y.new, logz=logz.new, nu.aux=nu.aux)
		phi.new=phi.ak(theta.new)
                  ## ECME: CM-steps on the observed log-likelihood (scale of the
                  ## baseline hazard, then frailty parameter); monotone in the likelihood
                  .ecme.env(observed.llike.0.ak.dist, c("rho.new", "lambda.new", "theta.new"), scale = "lambda.new",
                    frail = c("theta.new"), lower = c(0, 0, 1e-04), upper = c(Inf, Inf, 1e+04),
                    env = environment(), post = quote(phi.new <- phi.ak(theta.new)), t = t, delta = delta, 
                  ind = cluster)
                  dif = max(abs(c(rho.last, lambda.last, theta.last) - 
                    c(rho.new, lambda.new, theta.new)))
                  theta.last = theta.new
			phi.last=phi.new
                  rho.last = rho.new
                  lambda.last = lambda.new
                  y.last = y.new
			z.last = z.new
			logz.last = logz.new
                  i = i + 1
                }
                aux.se = .hessian.sc(observed.llike.0.ak.dist, x0 = c(rho.last, 
                  lambda.last, theta.last), t = t, delta = delta, 
                  ind = cluster)
                se = sqrt(diag(.solve.sc(aux.se)))
                llike.obs = -observed.llike.0.ak.dist(c(rho.last, 
                  lambda.last, theta.last), t = t, delta = delta, 
                  ind = cluster)
                para = c(rho.new, lambda.new, Var_U(theta.new))
			se[length(se)] = se[length(se)]*abs(grad(Var_U, theta.last))
                names(para) = names(se) = c("rho", "lambda", 
                  "theta")
            }
            if (ncol(x) > 0) {
                cox.aux = survreg(Surv(t, delta) ~ x, dist = "weibull", data=data)
                beta.last = -coef(cox.aux)[-1]/cox.aux$scale
                lambda.last = exp(-coef(cox.aux)[1]/cox.aux$scale)
                rho.last = 1/cox.aux$scale
                if (dist == "gompertz") { gs <- .gomp.start(t, delta, x, cluster); beta.last <- gs$beta; rho.last <- gs$rho; lambda.last <- gs$lambda }
                if (dist == "loglogistic") { gs <- .llog.start(t, delta, x, cluster); beta.last <- gs$beta; rho.last <- gs$rho; lambda.last <- gs$lambda }
                while (i <= max.iter & dif > prec) {
                  Lambda0.last = H.base(t, lambda.last, rho.last, 
                    dist)
			r = fail.cluster(delta, ind)
			A = fail.cluster(Lambda0.last*exp(x %*% beta.last), cluster)
			a.0=phi.last+r
			a.1=phi.last+r+2
			b=theta.last+A
			xi0.aux=lgamma(a.0)-a.0*log(b)
			xi1.aux=lgamma(a.1)-a.1*log(b)
                  nu.aux = plogis(xi1.aux - xi0.aux)
                  y.new = nu.aux
                  z.new = (phi.last+r+2*y.new)/(theta.last+A)
                  logz.new = nu.aux*digamma(phi.last+r+2)+(1-nu.aux)*digamma(phi.last+r)-log(b)
                  aux.1 = optim(c(beta.last, log(rho.last), log(lambda.last)), 
                    observed.llike.ak.dist.Q1, method = "BFGS", 
                    z = z.new, t = t, delta = delta, 
                    x = x, ind = ind, dist = dist)
                  beta.new = aux.1$par[1:ncol(x)]
                  rho.new = exp(aux.1$par[ncol(x) + 1])
                  lambda.new = exp(aux.1$par[ncol(x) + 2])
                  theta.new = .brent.log(prof.AK, 1e-04, 1e+04, 
			z = z.new, y = y.new, logz=logz.new, nu.aux=nu.aux)
		phi.new=phi.ak(theta.new)
                  ## ECME: CM-steps on the observed log-likelihood (scale of the
                  ## baseline hazard, then frailty parameter); monotone in the likelihood
                  .ecme.env(observed.llike.ak.dist, c("beta.new", "rho.new", "lambda.new", "theta.new"), scale = "lambda.new",
                    frail = c("theta.new"), lower = c(-Inf, 0, 0, 1e-04), upper = c(Inf, Inf, Inf, 1e+04),
                    env = environment(), post = quote(phi.new <- phi.ak(theta.new)), t = t, 
                  x = x, delta = delta, ind = cluster)
                  dif = max(abs(c(beta.last, rho.last, lambda.last, 
                    theta.last) - c(beta.new, rho.new, lambda.new, 
                    theta.new)))
                  beta.last = beta.new
                  theta.last = theta.new
			phi.last=phi.new
                  rho.last = rho.new
                  lambda.last = lambda.new
                  y.last = y.new
			z.last = z.new
			logz.last = logz.new
                  i = i + 1
                }
		aux.se = .hessian.sc(observed.llike.ak.dist, x0 = c(beta.last, 
                  rho.last, lambda.last, theta.last), t = t, 
                  x = x, delta = delta, ind = cluster)
                se = sqrt(diag(.solve.sc(aux.se)))
			se[length(se)] = se[length(se)]*abs(grad(Var_U, theta.last))
                llike.obs = -observed.llike.ak.dist(c(beta.last, 
                  rho.last, lambda.last, theta.last), t = t, 
                  x = x, delta = delta, ind = cluster)
                para = c(beta.new, rho.new, lambda.new, Var_U(theta.new))
                names(para) = names(se) = c(colnames(x), "rho", 
                  "lambda", "theta")
            }
            object.out <- list(coefficients = para, se = se, 
                z = z.new)
            class(object.out) <- "extrafrail"
            object.out$t <- t
            object.out$delta <- delta
            object.out$id <- cluster
            object.out$x <- x
            object.out$dist <- dist
            object.out$dist.frail <- "WAK"
            object.out$tau <- .safe.num(tau.AK(theta.last))
            object.out$logLik <- llike.obs
        }
        if (dist == "pe" | dist == "exponential") {
            dist.aux = "pe"
            if (dist == "exponential") {
                dist = "pe"
                part = 0
                dist.aux = "exponential"
            }
            observed.llike.0.ak.dist <- function(eta, t, delta, 
                ind, part = NULL) {
                lambda = eta[1:length(part)]
                theta = eta[length(part) + 1]
		phi=phi.ak(theta)
                Lambda0 = H.base(t, lambda = lambda, dist = dist, 
                  part = part)
                log.lambda0 = h.base(t, lambda = lambda, dist = dist, 
                  part = part)
		    r = fail.cluster(delta, ind)
		    A = fail.cluster(Lambda0, cluster)
		    P1 = (phi + 2) * log(theta)+lgamma(phi + r)-lgamma(phi) +log((theta + A)^2 + (phi + r) * (phi + r + 1))-log(theta^2 + phi * (phi + 1)) -(phi + r + 2) * log(theta + A)
                P2 = delta * log.lambda0
                -(sum(P1) + sum(P2))
            }
            observed.llike.ak.dist <- function(eta, t, delta, 
                x, ind, part = NULL) {
                beta = eta[1:ncol(x)]
                lambda = eta[ncol(x) + 1:length(part)]
                theta = eta[ncol(x) + length(part) + 1]
		phi=phi.ak(theta)
                Lambda0 = H.base(t, lambda = lambda, dist = dist, 
                  part = part)
                log.lambda0 = h.base(t, lambda = lambda, dist = dist, 
                  part = part)
		    r = fail.cluster(delta, ind)
		    A = fail.cluster(Lambda0*exp(x %*% beta), cluster)
		    P1 = (phi + 2) * log(theta)+lgamma(phi + r)-lgamma(phi) +log((theta + A)^2 + (phi + r) * (phi + r + 1))-log(theta^2 + phi * (phi + 1)) -(phi + r + 2) * log(theta + A)
                P2 = delta * x %*% beta + delta * log.lambda0
                -(sum(P1) + sum(P2))
            }
            observed.llike.ak.dist.Q1.0 <- function(eta, 
                z, t, delta, x, ind, dist, part = NULL) {
                lambda = exp(eta[1:length(part)])
                Lambda0 = H.base(t, lambda = lambda, dist = dist, 
                  part = part)
                log.lambda0 = h.base(t, lambda = lambda, dist = dist, 
                  part = part)
                P1 = delta * log.lambda0 - z[ind] * Lambda0
                -sum(P1)
            }
            observed.llike.ak.dist.Q1 <- function(eta, 
                z, t, delta, x, ind, dist, part = NULL) {
                beta = eta[1:ncol(x)]
                lambda = exp(eta[ncol(x) + 1:length(part)])
                Lambda0 = H.base(t, lambda = lambda, dist = dist, 
                  part = part)
                log.lambda0 = h.base(t, lambda = lambda, dist = dist, 
                  part = part)
                P1 = delta * x %*% beta + delta * log.lambda0 - 
                  z[ind] * Lambda0 * exp(x %*% beta)
                -sum(P1)
            }
            mm = length(t)
            theta.last = 10
		phi.last=phi.ak(theta.last)
            z.last = rep(1, mm)
            logz.last = rep(-0.5, mm)
            y.last = rep(0.5, mm)
            dif = 10
            i = 1
                lambda.last = rep(1/mean(t[which(delta==1)]), 
                  length(part))
            if (ncol(x) == 0) {
                ## starting values: piecewise exponential fit without frailty
                lambda.last = .pe.start(t, delta, part, 0)
                while (i <= max.iter & dif > prec) {
                  Lambda0.last = H.base(t, lambda = lambda.last, 
                    dist = dist, part = part)
			r = fail.cluster(delta, ind)
			A = fail.cluster(Lambda0.last, cluster)
			a.0=phi.last+r
			a.1=phi.last+r+2
			b=theta.last+A
			xi0.aux=lgamma(a.0)-a.0*log(b)
			xi1.aux=lgamma(a.1)-a.1*log(b)
                  nu.aux = plogis(xi1.aux - xi0.aux)
                  y.new = nu.aux
                  z.new = (phi.last+r+2*y.new)/(theta.last+A)
                  logz.new = nu.aux*digamma(phi.last+r+2)+(1-nu.aux)*digamma(phi.last+r)-log(b)
                  aux.1 = optim(c(log(lambda.last)), 
                    observed.llike.ak.dist.Q1.0, method = "BFGS", 
                    z = z.new, t = t, delta = delta, 
                    x = x, ind = ind, dist = dist, part=part)
			lambda.new = exp(aux.1$par)
                  theta.new = .brent.log(prof.AK, 1e-04, 1e+04, 
			z = z.new, y = y.new, logz=logz.new, nu.aux=nu.aux)
		phi.new=phi.ak(theta.new)
                  ## ECME: CM-steps on the observed log-likelihood (scale of the
                  ## baseline hazard, then frailty parameter); monotone in the likelihood
                  .ecme.env(observed.llike.0.ak.dist, c("lambda.new", "theta.new"), scale = "lambda.new",
                    frail = c("theta.new"), lower = c(0, 1e-04), upper = c(Inf, 1e+04),
                    env = environment(), post = quote(phi.new <- phi.ak(theta.new)), t = t, delta = delta, ind = cluster, 
                  part = part)
                  dif = max(abs(c(lambda.last, theta.last) - 
                    c(lambda.new, theta.new)))
                  theta.last = theta.new
			phi.last=phi.new
                  lambda.last = lambda.new
                  y.last = y.new
			z.last = z.new
			logz.last = logz.new
                  i = i + 1
                }
                aux.se = .hessian.sc(observed.llike.0.ak.dist, x0 = c(lambda.last, 
                  theta.last), t = t, delta = delta, ind = cluster, 
                  part = part)
                se = sqrt(diag(.solve.sc(aux.se)))
			se[length(se)] = se[length(se)]*abs(grad(Var_U, theta.last))
                 llike.obs = -observed.llike.0.ak.dist(c(lambda.last, 
                  theta.last), t = t, delta = delta, ind = cluster, 
                  part = part)
                para = c(lambda.new, Var_U(theta.new))
                names(para) = names(se) = c(paste("lambda", 1:length(part), 
                  sep = ""), "theta")
               if (dist.aux == "exponential") 
                  names(para) = names(se) = c("lambda", "theta")
            }
            if (ncol(x) > 0) {
                cox.aux = survreg(Surv(t, delta) ~ x, dist = "weibull")
                beta.last = -coef(cox.aux)[-1]/cox.aux$scale
                lambda.last = rep(1/mean(t[which(delta==1)]), 
                  length(part))
                ## starting values: piecewise exponential fit without frailty
                lambda.last = .pe.start(t, delta, part, c(x %*% beta.last))
                while (i <= max.iter & dif > prec) {
                  Lambda0.last = H.base(t, lambda = lambda.last, 
                    dist = dist, part = part)
			r = fail.cluster(delta, ind)
			A = fail.cluster(Lambda0.last*exp(x %*% beta.last), cluster)
			a.0=phi.last+r
			a.1=phi.last+r+2
			b=theta.last+A
			xi0.aux=lgamma(a.0)-a.0*log(b)
			xi1.aux=lgamma(a.1)-a.1*log(b)
                  nu.aux = plogis(xi1.aux - xi0.aux)
                  y.new = nu.aux
                  z.new = (phi.last+r+2*y.new)/(theta.last+A)
                  logz.new = nu.aux*digamma(phi.last+r+2)+(1-nu.aux)*digamma(phi.last+r)-log(b)
                  aux.1 = optim(c(beta.last, log(lambda.last)), 
                    observed.llike.ak.dist.Q1, method = "BFGS",
                    z = z.new, t = t, delta = delta, 
                    x = x, ind = ind, dist = dist, part=part)
			beta.new = aux.1$par[1:ncol(x)]
                  lambda.new = exp(aux.1$par[ncol(x) + 1:length(part)])
                  theta.new = .brent.log(prof.AK, 1e-04, 1e+04, 
			z = z.new, y = y.new, logz=logz.new, nu.aux=nu.aux)
		phi.new=phi.ak(theta.new)
                  ## ECME: CM-steps on the observed log-likelihood (scale of the
                  ## baseline hazard, then frailty parameter); monotone in the likelihood
                  .ecme.env(observed.llike.ak.dist, c("beta.new", "lambda.new", "theta.new"), scale = "lambda.new",
                    frail = c("theta.new"), lower = c(-Inf, 0, 1e-04), upper = c(Inf, Inf, 1e+04),
                    env = environment(), post = quote(phi.new <- phi.ak(theta.new)), t = t, x = x, delta = delta, 
                  ind = cluster, part = part)
                  dif = max(abs(c(beta.last, lambda.last, 
                    theta.last) - c(beta.new, lambda.new, 
                    theta.new)))
                  beta.last = beta.new
                  theta.last = theta.new
			phi.last=phi.new
                  lambda.last = lambda.new
                  y.last = y.new
			z.last = z.new
			logz.last = logz.new
                  i = i + 1
                }
                aux.se = .hessian.sc(observed.llike.ak.dist, x0 = c(beta.last, 
                  lambda.last, theta.last), t = t, x = x, delta = delta, 
                  ind = cluster, part = part)
                se = sqrt(diag(.solve.sc(aux.se)))
			se[length(se)] = se[length(se)]*abs(grad(Var_U, theta.last))
                llike.obs = -observed.llike.ak.dist(c(beta.last, 
                  lambda.last, theta.last), t = t, x = x, delta = delta, 
                  ind = cluster, part = part)
                para = c(beta.last, lambda.last, Var_U(theta.last))
                names(para) = names(se) = c(colnames(x), paste("lambda", 
                  1:length(part), sep = ""), "theta")
                if (dist.aux == "exponential") 
                  names(para) = names(se) = c(colnames(x), "lambda", 
                    "theta")
            }
            object.out <- list(coefficients = para, se = se, 
                z = z.new)
            class(object.out) <- "extrafrail"
            object.out$t <- t
            object.out$delta <- delta
            object.out$id <- cluster
            object.out$x <- x
            object.out$dist <- dist.aux
            object.out$dist.frail <- "WAK"
            object.out$tau <- .safe.num(tau.AK(theta.last))
            object.out$logLik <- llike.obs
            if (dist.aux == "pe") 
                object.out$part <- part
        }
        ## Nonparametric baseline. Lambda0 is estimated by the Breslow estimator
        ## (jumps at the observed failure times) with the log of the current
        ## frailty predictions as offset (M1-step via coxph). The reported
        ## log-likelihood is the profile (NPMLE) log-likelihood
        ## l(beta, theta) = sum_i log[(-1)^r_i L^(r_i)(s_i)] + sum delta*x'beta
        ##                 + sum_k d_k log(dLambda0(t_k)),
        ## obtained by replacing Lambda0 by its Breslow estimate. It can be used
        ## to compare frailty distributions fitted with the same nonparametric
        ## baseline (AIC), but it is not comparable with the log-likelihood of
        ## models with a parametric baseline. Standard errors are obtained from
        ## the Hessian of the profile log-likelihood (see .np.profile.hess). For
        ## H0: theta = 0 (boundary of the parameter space) the LRT statistic has
        ## asymptotic null distribution 0.5*chi2(0) + 0.5*chi2(1). The algorithm is
        ## an ECME: after the coxph step, the scale of the Breslow estimator and
        ## the frailty parameter(s) are updated by maximizing this profile
        ## log-likelihood (see .ecme.np.env).
        if (dist == "np") {
            observed.llike.0.ak <- function(eta, t, delta, ind, 
                cox.aux, pc = FALSE) {
                theta = eta
			phi=phi.ak(theta) 
                Lambda0 = cumhazard.basal(t, cox.aux)
		    r = fail.cluster(delta, ind)
		    A = fail.cluster(Lambda0, cluster)
		    P1 = (phi + 2) * log(theta)+lgamma(phi + r)-lgamma(phi) +log((theta + A)^2 + (phi + r) * (phi + r + 1))-log(theta^2 + phi * (phi + 1)) -(phi + r + 2) * log(theta + A)
                if (pc) return(P1)
                -sum(P1)
            }
            observed.llike.ak <- function(eta, t, delta, x, ind, 
                cox.aux, pc = FALSE) {
                theta = eta[length(eta)]
                beta = eta[-length(eta)]
		phi=phi.ak(theta)
                Lambda0 = cumhazard.basal(t, cox.aux)
		    r = fail.cluster(delta, ind)
		    A = fail.cluster(Lambda0*exp(x %*% beta), cluster)
		    P1 = (phi + 2) * log(theta)+lgamma(phi + r)-lgamma(phi) +log((theta + A)^2 + (phi + r) * (phi + r + 1))-log(theta^2 + phi * (phi + 1)) -(phi + r + 2) * log(theta + A)
                P2 = delta * x %*% beta
                if (pc) return(P1)
                -(sum(P1) + sum(P2))
            }
            cumhazard.basal <- function(t, coxph.object) .breslow(t, 
                delta, coxph.object$lp.full)
            mm = length(t)
            theta.last = 10
		phi.last=phi.ak(theta.last)
            z.last = rep(1, mm)
            logz.last = rep(-0.5, mm)
            y.last = rep(0.5, mm)
            dif = 10
            i = 1
            if (ncol(x) == 0) {
                while (i <= max.iter & dif > prec) {
                  cox.aux = coxph(Surv(t, delta) ~ offset(log(z.last[cluster])))
                  cox.aux$lp.full = log(z.last[cluster])
                  ## ECME: CM-steps on the observed (profile) log-likelihood: scale of
                  ## the Breslow estimator, then frailty parameter(s)
                  .ecme.np.env(observed.llike.0.ak, beta = FALSE, frail = c("theta.last"),
                    lower = c(1e-04), upper = c(1e+04), env = environment(),
                    post = quote(phi.last <- phi.ak(theta.last)), t = t, delta = delta, ind = cluster)
                  Lambda0.new = cumhazard.basal(t, cox.aux)
			r = fail.cluster(delta, ind)
			A = fail.cluster(Lambda0.new, cluster)
			a.0=phi.last+r
			a.1=phi.last+r+2
			b=theta.last+A
			xi0.aux=lgamma(a.0)-a.0*log(b)
			xi1.aux=lgamma(a.1)-a.1*log(b)
                  nu.aux = plogis(xi1.aux - xi0.aux)
                  y.new = nu.aux
                  z.new = (phi.last+r+2*y.new)/(theta.last+A)
                  logz.new = nu.aux*digamma(phi.last+r+2)+(1-nu.aux)*digamma(phi.last+r)-log(b)
                  theta.new = .brent.log(prof.AK, 1e-04, 1e+04, 
			z = z.new, y = y.new, logz=logz.new, nu.aux=nu.aux)
		phi.new=phi.ak(theta.new)
                  ## the frailty parameter(s) of this iteration are the ECME ones
                  theta.new = theta.last
                  phi.new = phi.ak(theta.new)
                  dif = max(abs(theta.last - theta.new))
                  dif = max(dif, .ecme.dif)
                  theta.last = theta.new
			phi.last=phi.new
                  y.last = y.new
			z.last = z.new
			logz.last = logz.new
                  i = i + 1
                }
                aux.se = .np.profile.hess(observed.llike.0.ak, x0 = c(theta.last), nb = 0, env = environment(), 
                  t = t, delta = delta, ind = cluster)
                llike.obs = -observed.llike.0.ak(c(theta.last), 
                  t = t, delta = delta, ind = cluster, cox.aux = cox.aux) + 
                  .breslow.jump.ll(t, delta, cox.aux$lp.full)
                se = sqrt(diag(.solve.sc(aux.se)))
			se[length(se)] = se[length(se)]*abs(grad(Var_U, theta.last))
                para = c(Var_U(theta.new))
                names(para) = names(se) = c("theta")
            }
            if (ncol(x) > 0) {
                cox.aux = coxph(Surv(t, delta) ~ x)
                beta.last = coef(cox.aux)
                while (i <= max.iter & dif > prec) {
                  cox.aux = coxph(Surv(t, delta) ~ x + offset(log(z.last[cluster])))
                  cox.aux$lp.full = c(x %*% coef(cox.aux)) + log(z.last[cluster])
                  beta.new = coef(cox.aux)
                  ## ECME: CM-steps on the observed (profile) log-likelihood: scale of
                  ## the Breslow estimator, then frailty parameter(s)
                  .ecme.np.env(observed.llike.ak, beta = TRUE, frail = c("theta.last"),
                    lower = c(1e-04), upper = c(1e+04), env = environment(),
                    post = quote(phi.last <- phi.ak(theta.last)), t = t, delta = delta, x = x, ind = cluster)
                  Lambda0.new = cumhazard.basal(t, cox.aux)
			r = fail.cluster(delta, ind)
			A = fail.cluster(Lambda0.new*exp(x %*% beta.new), cluster)
			a.0=phi.last+r
			a.1=phi.last+r+2
			b=theta.last+A
			xi0.aux=lgamma(a.0)-a.0*log(b)
			xi1.aux=lgamma(a.1)-a.1*log(b)
                  nu.aux = plogis(xi1.aux - xi0.aux)
                  y.new = nu.aux
                  z.new = (phi.last+r+2*y.new)/(theta.last+A)
                  logz.new = nu.aux*digamma(phi.last+r+2)+(1-nu.aux)*digamma(phi.last+r)-log(b)
			theta.new = .brent.log(prof.AK, 1e-04, 1e+04, 
			z = z.new, y = y.new, logz=logz.new, nu.aux=nu.aux)
		phi.new=phi.ak(theta.new)
                  ## the frailty parameter(s) of this iteration are the ECME ones
                  theta.new = theta.last
                  phi.new = phi.ak(theta.new)
                  dif = max(abs(c(beta.last, theta.last) - c(beta.new, theta.new)))
                  dif = max(dif, .ecme.dif)
                  beta.last = beta.new
                  theta.last = theta.new
			phi.last=phi.new
                  y.last = y.new
			z.last = z.new
			logz.last = logz.new
                  i = i + 1
                }
                aux.se = .np.profile.hess(observed.llike.ak, x0 = c(beta.last, 
                  theta.last), nb = ncol(x), env = environment(), t = t, delta = delta, x = x, ind = cluster)
                llike.obs = -observed.llike.ak(c(beta.last, 
                  theta.last), t = t, delta = delta, x = x, ind = cluster, 
                  cox.aux = cox.aux) + 
                  .breslow.jump.ll(t, delta, cox.aux$lp.full)
                se = sqrt(diag(.solve.sc(aux.se)))
			se[length(se)] = se[length(se)]*abs(grad(Var_U, theta.last))
                para = c(beta.new, Var_U(theta.new))
                names(para) = names(se) = c(colnames(x), "theta")
            }
            bb = list(time = sort(unique(t)))
            bb$hazard = .breslow(t, delta, cox.aux$lp.full, at = bb$time)
            Lambda0 = cbind(bb$time, bb$hazard)
            colnames(Lambda0) = c("time", "hazard")
            object.out <- list(coefficients = para, se = se, 
                z = z.new)
            class(object.out) <- "extrafrail"
            object.out$t <- t
            object.out$delta <- delta
            object.out$id <- cluster
            object.out$Lambda0 <- Lambda0
            object.out$logLik <- llike.obs
            object.out$x <- x
            object.out$dist <- dist
            object.out$dist.frail <- "WAK"
            object.out$tau <- .safe.num(tau.AK(theta.last))
        }
        object.out$vcov <- .vcov.ef(aux.se, function(q) Var_U(q), 1, names(object.out$coefficients), object.out$se)
        object.out$iter <- i - 1
        object.out$converged <- (dif <= prec)
        object.out
    }
    if (dist.frail == "GA") 
        val <- frailtyGA(formula, data, dist = dist, prec = prec, 
            max.iter = max.iter, part = part)
    if (dist.frail == "IG") 
        val <- frailtyIG(formula, data, dist = dist, prec = prec, 
            max.iter = max.iter, part = part)
    if (dist.frail == "WL") 
        val <- frailtyWL(formula, data, dist = dist, prec = prec, 
            max.iter = max.iter, part = part)
    if (dist.frail == "BS") 
        val <- frailtyBS(formula, data, dist = dist, prec = prec, 
            max.iter = max.iter, part = part)
    if (dist.frail == "TN") 
        val <- frailtyTN(formula, data, dist = dist, prec = prec, 
            max.iter = max.iter, part = part)
    if (dist.frail == "MIG") 
        val <- frailtyMIG(formula, data, dist = dist, prec = prec, 
            max.iter = max.iter, part = part)
    if (dist.frail == "MBS") 
        val <- frailtyMBS(formula, data, dist = dist, prec = prec, 
            max.iter = max.iter, part = part)
    if (dist.frail == "GE") 
        val <- frailtyGE(formula, data, dist = dist, prec = prec, 
            max.iter = max.iter, part = part)
    if (dist.frail == "JSW") {
        val <- frailtyJSW(formula, data, dist = dist, prec = prec, 
            max.iter = max.iter, part = part)
        ## the JSW likelihood can have a local maximum with p on the boundary
        ## (p close to 0 or 1); in that case the algorithm is restarted from
        ## other values of (p, gamma) and the fit with the largest
        ## log-likelihood is kept. The restarts are first run without standard
        ## errors (the Hessian is the most expensive part of a fit, above all
        ## with the nonparametric baseline); only the restart that improves the
        ## likelihood, if any, is refitted with standard errors.
        p.hat <- unname(val$coefficients["p"])
        if (is.null(fixed.theta) && is.finite(p.hat) && (p.hat < 0.05 || p.hat > 0.95)) {
            on.exit({ .ef.state$jsw.start <- NULL; .ef.state$nose <- NULL }, add = TRUE)
            best <- NULL; ll.best <- val$logLik
            for (st in list(c(0.5, 0.2), c(0.8, 0.5))) {
                .ef.state$jsw.start <- st; .ef.state$nose <- TRUE
                v2 <- try(suppressWarnings(frailtyJSW(formula, data, dist = dist, prec = prec,
                    max.iter = max.iter, part = part)), silent = TRUE)
                if (!inherits(v2, "try-error") && is.finite(v2$logLik) && v2$logLik > ll.best + 1e-6) {
                    best <- st; ll.best <- v2$logLik }
            }
            .ef.state$nose <- NULL
            if (!is.null(best)) {
                .ef.state$jsw.start <- best
                v2 <- try(suppressWarnings(frailtyJSW(formula, data, dist = dist, prec = prec,
                    max.iter = max.iter, part = part)), silent = TRUE)
                if (!inherits(v2, "try-error") && is.finite(v2$logLik) && v2$logLik > val$logLik + 1e-6)
                    val <- v2
            }
            .ef.state$jsw.start <- NULL
        }
    }
    if (dist.frail == "WAK") 
        val <- frailtyWAK(formula, data, dist = dist, prec = prec, 
            max.iter = max.iter, part = part)
    if (dist.frail == "WSH") 
        val <- frailtyWSH(formula, data, dist = dist, prec = prec, 
            max.iter = max.iter, part = part)
    if (dist.frail == "WSU") 
        val <- frailtyWSU(formula, data, dist = dist, prec = prec, 
            max.iter = max.iter, part = part)
    if (!isTRUE(val$converged)) 
        warning("the EM algorithm did not converge in max.iter iterations")
    ## Kendall's tau: generic numerical computation from the Laplace transform
    ## when the closed-form or model-specific computation failed
    if (is.null(val$tau) || !is.finite(val$tau) || val$tau < 0 || val$tau > 1)
        val$tau <- .safe.num(.tau.ef(dist.frail, val$coefficients["theta"],
            if (dist.frail == "JSW") val$coefficients["p"] else 0.5))
    ## estimate on (or very close to) the boundary of the parameter space
    th.hat <- unname(val$coefficients["theta"])
    if (is.null(fixed.theta) && is.finite(th.hat)) {
        if (dist.frail == "TN" && th.hat > 0.995) {
            val$se["theta"] <- NA
            if (!is.null(val$vcov)) { val$vcov["theta", ] <- NA; val$vcov[, "theta"] <- NA }
            warning("the estimate of theta is on the boundary of the parameter space of the TN frailty ",
                "(theta < 1); its standard error is not reported. Use confint(fit, method = \"profile\").")
        }
        if (th.hat < 1e-3)
            warning("the estimate of theta is close to 0 (boundary of the parameter space); ",
                "Wald intervals for theta are not reliable. Use confint(fit, method = \"profile\").")
    }
    val$fixed.theta <- fixed.theta
    if (!is.null(fixed.theta)) { val$se[] <- NA; val$vcov <- NULL }
    ## information used by the methods (logLik, vcov, predict, ...)
    val$data <- data
    val$prec <- prec
    val$max.iter <- max.iter
    val$cluster.levels <- cluster.levels
    val$formula <- formula
    val$call <- match.call()
    if (length(val$z) == length(cluster.levels)) names(val$z) <- cluster.levels
    val
}
