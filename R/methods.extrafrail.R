## Standard methods for objects of class "extrafrail"

coef.extrafrail <- function(object, ...) object$coefficients

vcov.extrafrail <- function(object, ...)
{
    V <- object$vcov
    if (is.null(V)) {
        warning("covariance matrix not available; a diagonal matrix with the squared standard errors is returned")
        V <- diag(object$se^2, length(object$se))
        dimnames(V) <- list(names(object$coefficients), names(object$coefficients))
    }
    V
}

nobs.extrafrail <- function(object, ...) length(object$t)

logLik.extrafrail <- function(object, ...)
{
    ## for the nonparametric baseline this is the profile log-likelihood and
    ## the baseline hazard is not counted in df
    structure(object$logLik, df = length(object$coefficients), nobs = length(object$t),
        class = "logLik")
}

confint.extrafrail <- function(object, parm, level = 0.95, method = c("profile", "wald", "log"),
    ...)
{
    method <- match.arg(method)
    cf <- object$coefficients; se <- object$se
    if (missing(parm)) parm <- names(cf)
    if (is.numeric(parm)) parm <- names(cf)[parm]
    a <- (1 - level)/2
    z <- qnorm(1 - a)
    ci <- cbind(cf[parm] - z * se[parm], cf[parm] + z * se[parm])
    dimnames(ci) <- list(parm, paste(format(100 * c(a, 1 - a), trim = TRUE,
        scientific = FALSE, digits = 3), "%"))
    if ("theta" %in% parm && method != "wald") {
        th <- unname(cf["theta"]); s <- unname(se["theta"])
        if (method == "log") {
            ## Wald interval on the logit scale (TN, theta < 1) or on the log scale
            if (object$dist.frail == "TN") {
                h <- s/(th * (1 - th))
                ci["theta", ] <- plogis(qlogis(th) + c(-1, 1) * z * h)
            } else ci["theta", ] <- exp(log(th) + c(-1, 1) * z * s/th)
        } else ci["theta", ] <- .profile.ci.theta(object, level)
    }
    ci
}

## profile likelihood interval for theta: {theta: 2 [l(hat) - l_p(theta)] <= chi2_1(level)},
## with l_p(theta) obtained by refitting the model with theta fixed. Each limit is
## the root of the signed root statistic r(u) = sqrt(2 [l(hat) - l_p(u)]) - z, which
## is close to linear in u = log(theta) (logit(theta) for TN). The search starts at
## the log-Wald (logit-Wald) limit, extrapolates linearly until the root is
## bracketed and then uses the Illinois (modified regula falsi) method, so that
## each limit usually needs 3-5 refits.
.profile.ci.theta <- function(object, level = 0.95)
{
    if (is.null(object$data)) stop("the fitted object does not contain the data; refit the model")
    th <- unname(object$coefficients["theta"])
    ll0 <- object$logLik; zc <- sqrt(qchisq(level, 1))
    fr <- object$dist.frail
    tmax <- switch(fr, TN = 0.998, BS = 4.99, MBS = 5.05, WSU = 22, Inf)
    tmin <- 1e-4
    lgt <- fr == "TN"
    tr <- if (lgt) qlogis else log; itr <- if (lgt) plogis else exp
    pl <- function(t) {
        f <- try(suppressWarnings(frailty.fit(object$formula, object$data, dist.frail = fr,
            dist = object$dist, prec = object$prec, max.iter = object$max.iter,
            part = object$part, fixed.theta = t)), silent = TRUE)
        if (inherits(f, "try-error") || !is.finite(f$logLik)) NA else f$logLik
    }
    qf <- function(u) { v <- pl(itr(u)); if (is.na(v)) NA else sqrt(2 * max(ll0 - v, 0)) - zc }
    th <- min(max(th, tmin * 1.01), tmax * 0.999)
    u0 <- tr(th)
    se <- unname(object$se["theta"])
    su <- if (is.finite(se) && se > 0) se/(if (lgt) th * (1 - th) else th) else 1
    su <- min(max(su, 0.02), 5)
    ulo <- tr(tmin); uhi <- if (is.finite(tmax)) tr(tmax) else log(1e4)
    tol.q <- 2e-3; tol.u <- 1e-4
    ## one limit: s = -1 (lower) or +1 (upper), ub = boundary on the u scale.
    ## Returns the root, or NA when r(u) < 0 at the boundary (limit = boundary)
    side <- function(s, ub) {
        ua <- u0; qa <- -zc                       # last point inside the interval
        u1 <- u0 + s * zc * su
        if (s * (u1 - ub) > 0) u1 <- ub
        for (k in 1:40) {
            q1 <- qf(u1)
            if (is.na(q1)) {                      # failed refit: step back
                if (abs(u1 - ua) < tol.u) return(ua)
                u1 <- (ua + u1)/2; next
            }
            if (abs(q1) < tol.q) return(u1)
            if (q1 > 0) break                     # root bracketed in (ua, u1)
            if (u1 == ub) return(NA)
            ## linear extrapolation through the last two points
            un <- u1 - q1 * (u1 - ua)/(q1 - qa)
            if (!is.finite(un) || s * (un - u1) <= 0) un <- u1 + s * abs(u1 - u0)
            un <- u1 + s * min(abs(un - u1), 4 * abs(u1 - u0) + 1)
            if (s * (un - ub) > 0) un <- ub
            ua <- u1; qa <- q1; u1 <- un
        }
        ## Illinois method on (ua, ub2): qa < 0 < qb
        ub2 <- u1; qb <- q1; last <- 0
        for (k in 1:40) {
            if (abs(ub2 - ua) < tol.u) return((ua + ub2)/2)
            um <- ub2 - qb * (ub2 - ua)/(qb - qa)
            if (!is.finite(um) || s * (um - ua) <= 0 || s * (um - ub2) >= 0) um <- (ua + ub2)/2
            qm <- qf(um)
            if (is.na(qm)) { qm <- 1 }            # failed refit: treat as outside
            if (abs(qm) < tol.q) return(um)
            if (qm < 0) { ua <- um; qa <- qm; if (last == -1) qb <- qb/2; last <- -1 }
            else { ub2 <- um; qb <- qm; if (last == 1) qa <- qa/2; last <- 1 }
        }
        (ua + ub2)/2
    }
    lo <- side(-1, ulo); hi <- side(1, uhi)
    lower <- if (is.na(lo)) 0 else itr(lo)
    upper <- if (!is.na(hi)) itr(hi) else if (fr == "TN") 1 else if (is.finite(tmax)) tmax else Inf
    c(lower, upper)
}

## design matrix of newdata (without the cluster term)
.newX <- function(object, newdata)
{
    if (ncol(object$x) == 0) return(NULL)
    if (missing(newdata) || is.null(newdata)) return(object$x)
    tt <- delete.response(terms(object$formula))
    idx <- grep("cluster\\(", attr(tt, "term.labels"))
    if (length(idx)) tt <- drop.terms(tt, idx, keep.response = FALSE)
    X <- model.matrix(tt, newdata)
    X <- X[, colnames(X) != "(Intercept)", drop = FALSE]
    miss <- setdiff(colnames(object$x), colnames(X))
    if (length(miss)) stop("newdata does not contain: ", paste(miss, collapse = ", "))
    X[, colnames(object$x), drop = FALSE]
}

predict.extrafrail <- function(object, newdata, times, type = c("frailty", "lp",
    "cumhaz", "conditional", "marginal"), z = 1, baseline = FALSE, ...)
{
    type <- match.arg(type)
    if (type == "frailty") {
        ## E[Z_i | data], from the last E-step of the algorithm
        zz <- object$z
        if (is.null(names(zz)) && length(zz) == length(object$cluster.levels))
            names(zz) <- object$cluster.levels
        return(zz)
    }
    cf <- object$coefficients
    if (isTRUE(baseline)) {
        ## baseline functions: all the covariates equal to 0 (newdata is ignored)
        lp <- 0
    } else {
        X <- .newX(object, if (missing(newdata)) NULL else newdata)
        lp <- if (is.null(X)) {
            if (missing(newdata) || is.null(newdata)) 0 else rep(0, nrow(newdata))
        } else c(X %*% cf[colnames(object$x)])
    }
    if (type == "lp") return(lp)
    if (missing(times)) stop("times must be specified")
    H0 <- .baseCH(times, object)
    S <- outer(exp(lp), H0)    # Lambda0(t) exp(x'beta): rows = subjects, cols = times
    out <- switch(type,
        cumhaz = S,
        conditional = {
            z <- rep(z, length.out = nrow(S))
            exp(-z * S)
        },
        marginal = {
            th <- unname(cf["theta"])
            p <- if (object$dist.frail == "JSW") unname(cf["p"]) else 0.5
            matrix(.laplace.ef(object$dist.frail, th, c(S), p), nrow(S), ncol(S))
        })
    dimnames(out) <- list(NULL, paste0("t=", format(times)))
    if (isTRUE(baseline)) out <- out[1, ]
    out
}
