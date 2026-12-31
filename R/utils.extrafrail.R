## Internal numerical helpers (not exported)

## log of int_{-Inf}^{Inf} exp(g(u)) du for a vectorized log-integrand g,
## evaluated around its maximum to avoid underflow/overflow.
.logint <- function(g, lo = -35, hi = 12, n = 141)
{
    ug <- seq(lo, hi, length.out = n)
    gg <- suppressWarnings(g(ug))
    gg[!is.finite(gg)] <- -Inf
    j <- which.max(gg)
    if (!is.finite(gg[j])) return(-Inf)
    o <- optimize(function(u) -g(u), c(ug[max(1, j - 1)], ug[min(n, j + 1)]))
    g0 <- max(-o$objective, gg[j])
    keep <- which(gg > g0 - 60)
    L <- ug[max(1, min(keep) - 1)]
    U <- ug[min(n, max(keep) + 1)]
    f <- function(u) {
        v <- suppressWarnings(g(u)) - g0
        v[!is.finite(v)] <- -Inf
        exp(v)
    }
    val <- integrate(f, L, U, rel.tol = 1e-10, subdivisions = 1000L,
        stop.on.error = FALSE)$value
    g0 + log(val)
}

## log K_nu(x) computed with the exponentially scaled Bessel function
.lbK <- function(x, nu) log(besselK(x, nu, expon.scaled = TRUE)) - x

## log(exp(a) + exp(b))
.lse <- function(a, b)
{
    M <- pmax(a, b)
    M + log(exp(a - M) + exp(b - M))
}

## one-dimensional minimization of fn(par, ...) over [lower, upper] on log scale
.brent.log <- function(fn, lower, upper, ...)
{
    exp(optimize(function(u, ...) fn(exp(u), ...), c(log(lower),
        log(upper)), ...)$minimum)
}

## Breslow estimator of the cumulative baseline hazard at times t,
## given the full linear predictor lp (x'beta + log frailty)
## The structure that depends only on (t, delta) (ordering, distinct failure
## times, number of failures, positions) is computed once and cached, since
## these functions are called many times with the same data.
.bres.cache <- new.env(parent = emptyenv())
.breslow.struct <- function(t, delta)
{
    C <- .bres.cache
    if (!is.null(C$t) && identical(C$t, t) && identical(C$delta, delta)) return(C)
    o <- order(t)
    ut <- sort(unique(t[delta == 1]))
    C$t <- t; C$delta <- delta; C$o <- o; C$ut <- ut
    C$dk <- tabulate(match(t[delta == 1], ut), length(ut))
    C$pos <- findInterval(ut, t[o], left.open = TRUE) + 1
    C$idx.t <- findInterval(t, ut) + 1
    C
}
.breslow.S0 <- function(t, lp, ut, delta = NULL)
{
    ## risk-set sums S0(u) = sum_{t_j >= u} exp(lp_j)
    o <- order(t)
    rc <- rev(cumsum(rev(exp(lp[o]))))
    rc[findInterval(ut, t[o], left.open = TRUE) + 1]
}
.breslow <- function(t, delta, lp, at = t)
{
    C <- .breslow.struct(t, delta)
    S0 <- rev(cumsum(rev(exp(lp[C$o]))))[C$pos]
    L <- c(0, cumsum(C$dk/S0))
    if (identical(at, t)) L[C$idx.t] else L[findInterval(at, C$ut) + 1]
}

## log-likelihood contribution of the jumps of the Breslow estimator,
## sum_k d_k log(dLambda0(t_k))
.breslow.jump.ll <- function(t, delta, lp)
{
    C <- .breslow.struct(t, delta)
    S0 <- rev(cumsum(rev(exp(lp[C$o]))))[C$pos]
    sum(C$dk * log(C$dk/S0))
}

## log E[Z^k exp(-s Z)] for the unit-mean truncated normal frailty
## (Z ~ N(nu/g, 1/g^2) truncated at 0, g = nu + dnorm(nu)/pnorm(nu))
## ---------------------------------------------------------------------
## Truncated normal frailty: closed-form integrals (no numerical integration)
## D_m(a) = int_0^Inf u^m exp(-(u - a)^2/2) du satisfies
##   D_0 = sqrt(2 pi) Phi(a),  D_m = a D_{m-1} + (m - 1) D_{m-2}.
## It is computed through the ratios rho_m = D_m/D_{m-1}, with the forward
## recursion rho_m = a + (m - 1)/rho_{m-1} when a >= -8/sqrt(K) (K = max m;
## error amplification below exp(16)) and the backward one
## rho_{m-1} = (m - 1)/(rho_m - a) otherwise (stable direction; it is started
## far enough, J steps, for the starting error to be damped by exp(-30)),
## so that log D_m = log D_0 + sum_j log rho_j. Vectorized in (m, a).
## ---------------------------------------------------------------------
.lD.tn <- function(m, a)
{
    n <- max(length(m), length(a))
    m <- rep(m, length.out = n); a <- rep(a, length.out = n)
    K <- max(m, 1)
    rho <- matrix(1, n, K)
    fw <- a >= -8/sqrt(K)
    if (any(fw)) {
        af <- a[fw]
        r <- af + exp(dnorm(af, log = TRUE) - pnorm(af, log.p = TRUE))
        rho[fw, 1] <- r
        if (K > 1) for (j in 2:K) { r <- af + (j - 1)/r; rho[fw, j] <- r }
    }
    if (any(!fw)) {
        ab <- a[!fw]
        J <- ceiling(max(K + 30, (sqrt(K) + 15/min(abs(ab)))^2))
        r <- (ab + sqrt(ab^2 + 4 * J))/2
        for (j in J:2) {
            r <- (j - 1)/(r - ab)
            if (j - 1 <= K) rho[!fw, j - 1] <- r
        }
    }
    lr <- log(rho)
    lr[col(lr) > m] <- 0
    ## returned: log D_m(a) + a^2/2 = log(Phi(a)/phi(a)) + sum_j log rho_j,
    ## which avoids the cancellation of a^2/2 for large negative a
    .lmills(a) + rowSums(lr)
}
## log(Phi(a)/phi(a)); asymptotic series for a < -30
.lmills <- function(a)
{
    out <- pnorm(a, log.p = TRUE) - dnorm(a, log = TRUE)
    j <- a < -30
    if (any(j)) { b <- 1/a[j]^2
        out[j] <- -log(-a[j]) + log1p(-b + 3 * b^2 - 15 * b^3 + 105 * b^4) }
    out
}
## log int_0^Inf x^m exp(-b x - g^2 x^2/2) dx   (g > 0)
.lK.tn <- function(m, b, g)
{
    a <- -b/g
    -(m + 1) * log(g) + .lD.tn(m, a)
}
## log E[Z^k exp(-s Z)] for the unit-mean truncated normal frailty with
## parameter nu (Z = N(nu/g, 1/g^2) truncated at 0, g = nu + phi(nu)/Phi(nu))
.lM.tn <- function(s, nu, k)
{
    g <- nu + exp(dnorm(nu, log = TRUE) - pnorm(nu, log.p = TRUE))
    log(g) - 0.5 * log(2 * pi) - pnorm(nu, log.p = TRUE) - nu^2/2 +
        .lK.tn(k, s - g * nu, g)
}

## numerical Hessian with a step relative to the size of each parameter
## (an absolute step can leave the parameter space when a parameter is small,
## e.g. the Weibull scale lambda)
.hessian.sc <- function(f, x0, ...)
{
    ## fit with the frailty variance fixed (profile likelihood): no Hessian
    ## (also for the screening fits of the JSW restarts, .ef.state$nose)
    if (!is.null(.ef.state$fix) || isTRUE(.ef.state$nose)) {
        H <- matrix(NA_real_, length(x0), length(x0)); attr(H, "x0") <- x0
        return(H)
    }
    ## stage 1: steps relative to the size of each parameter
    sc <- abs(x0)
    sc[!is.finite(sc) | sc < 1e-300] <- 1
    Hu <- hessian(f = function(u, ...) f(u * sc, ...), x0 = x0/sc, ...)
    ## stage 2: steps of 1% of the approximate standard error of each
    ## parameter (a relative step is too small for a parameter close to zero,
    ## e.g. the TN nu or a regression coefficient, and the second differences
    ## are then dominated by rounding errors)
    se1 <- try(sqrt(diag(solve(Hu))) * sc, silent = TRUE)
    if (!inherits(se1, "try-error") && all(is.finite(se1) & se1 > 0)) {
        Hu2 <- try(suppressWarnings(hessian(f = function(u, ...) f(u * se1, ...),
            x0 = x0/se1, h = 0.01, ...)), silent = TRUE)
        ## kept only if all the evaluations were valid (a step can leave the
        ## parameter space when an estimate is on the boundary)
        if (!inherits(Hu2, "try-error") && all(is.finite(Hu2))) { Hu <- Hu2; sc <- se1 }
    }
    H <- Hu/outer(sc, sc)
    attr(H, "Hu") <- Hu
    attr(H, "sc") <- sc
    attr(H, "x0") <- x0
    H
}

## inverse of a Hessian obtained with .hessian.sc, computed on the scaled
## parameters to avoid ill-conditioning
.solve.sc <- function(H)
{
    if (any(!is.finite(H))) return(matrix(NA_real_, nrow(H), ncol(H)))
    ## a singular Hessian (e.g. a parameter on the boundary of the parameter
    ## space) gives NA standard errors instead of an error
    if (is.null(attr(H, "Hu"))) {
        V <- try(solve(H), silent = TRUE)
        return(if (inherits(V, "try-error")) matrix(NA_real_, nrow(H), ncol(H)) else V)
    }
    sc <- attr(H, "sc")
    V <- try(solve(attr(H, "Hu")), silent = TRUE)
    if (inherits(V, "try-error")) return(matrix(NA_real_, nrow(H), ncol(H)))
    outer(sc, sc) * V
}

## ---------------------------------------------------------------------
## ECME steps (Liu and Rubin, 1994). After the E-step and the M-step of the
## baseline parameters (maximisation of Q), the scale of the baseline
## cumulative hazard and the frailty parameter(s) are updated by maximising
## the OBSERVED log-likelihood, keeping everything else fixed. Each CM-step is
## accepted only if it does not decrease the observed log-likelihood, so the
## algorithm is monotone, as the EM.
## ---------------------------------------------------------------------
## 1-D maximisation of fn (a negative log-likelihood) over x in [lo, up];
## for lo > 0 the search is carried out on the log scale
.cm1 <- function(h, x0, lo, up, global = TRUE, ngrid = 25) {
    f0 <- suppressWarnings(h(x0))
    ## search scale: logit for parameters in (0, 1), log for positive ones
    type <- if (lo >= 0 && up <= 1) "logit" else if (lo > 0) "log" else "id"
    fw <- switch(type, logit = plogis, log = exp, id = identity)
    bw <- switch(type, logit = qlogis, log = log, id = identity)
    g <- function(u) { v <- suppressWarnings(h(fw(u))); if (is.finite(v)) v else 1e+100 }
    a <- bw(lo); b <- bw(up)
    hw <- (b - a)/(ngrid - 1)
    u0 <- bw(x0)
    o <- NULL
    if (!global && is.finite(u0)) {
        ## local search around the current value (two grid widths)
        br <- c(max(a, u0 - 2 * hw), min(b, u0 + 2 * hw))
        o <- optimize(g, br, tol = 1e-10)
        ## optimum on the border of the bracket: use the global search
        if (min(abs(o$minimum - br)) < 1e-3 * hw && o$minimum > a + 1e-8 && o$minimum < b - 1e-8) o <- NULL
    }
    if (is.null(o)) {
        ## coarse grid (protects against local maxima), then golden section
        ## search in the bracket of the best grid point and around x0
        ug <- seq(a, b, length = ngrid); fg <- sapply(ug, g)
        j <- which.min(fg)
        o <- optimize(g, c(ug[max(1, j - 1)], ug[min(ngrid, j + 1)]), tol = 1e-10)
        if (is.finite(u0)) {
            o2 <- optimize(g, c(max(a, u0 - hw), min(b, u0 + hw)), tol = 1e-10)
            if (o2$objective < o$objective) o <- o2
        }
    }
    x1 <- fw(o$minimum)
    if (is.finite(o$objective) && (!is.finite(f0) || o$objective < f0)) x1 else x0
}
## several frailty parameters: one CM-step for each of them
.cmk <- function(h, x0, lo, up, global = TRUE) {
    x <- x0
    for (j in seq_along(x)) {
        hj <- function(v) { y <- x; y[j] <- v; h(y) }
        x[j] <- .cm1(hj, x[j], lo[j], up[j], global)
    }
    ## joint step (the parameters can be strongly correlated, e.g. p and
    ## gamma in the JSW model); accepted only if it improves the likelihood
    tr <- function(v) qlogis((v - lo)/(up - lo))
    itr <- function(u) lo + (up - lo) * plogis(u)
    g <- function(u) { v <- suppressWarnings(h(itr(u))); if (is.finite(v)) v else 1e+100 }
    f1 <- suppressWarnings(h(x))
    u1 <- tr(pmin(pmax(x, lo + 1e-12 * (up - lo)), up - 1e-12 * (up - lo)))
    o <- try(optim(u1, g, method = "BFGS", control = list(reltol = 1e-12)), silent = TRUE)
    if (!inherits(o, "try-error") && is.finite(o$value) && is.finite(f1) && o$value < f1)
        x <- itr(o$par)
    x
}
## parametric baselines: fn(eta, ...) with eta = c(vars); 'scale' names the
## (vector of) baseline rate(s) lambda; 'frail' the frailty parameter(s)
.ecme.env <- function(fn, vars, scale, frail, lower, upper, env, post = NULL, ...)
{
    vals <- lapply(vars, get, envir = env)
    len <- sapply(vals, length)
    pos <- split(seq_len(sum(len)), rep(seq_along(vars), len))
    eta <- unlist(vals, use.names = FALSE)
    h.eta <- function(e) fn(e, ...)
    ## CM-step 1: scale of the baseline cumulative hazard
    js <- pos[[match(scale, vars)]]
    hs <- function(c) { e <- eta; e[js] <- e[js] * c; h.eta(e) }
    c1 <- .cm1(hs, 1, exp(-10), exp(10), global = get("i", envir = env) <= 1)
    eta[js] <- eta[js] * c1
    ## CM-step 2: frailty parameter(s)
    jf <- unlist(pos[match(frail, vars)])
    hf <- function(q) { e <- eta; e[jf] <- q; h.eta(e) }
    lo <- lower[match(frail, vars)]; up <- upper[match(frail, vars)]
    glob <- get("i", envir = env) <= 1
    eta[jf] <- if (!is.null(.ef.state$fix)) .cm.fixed(hf, eta[jf], glob) else
        if (length(jf) == 1) .cm1(hf, eta[jf], lo, up, glob) else .cmk(hf, eta[jf], lo, up, glob)
    for (j in seq_along(vars)) assign(vars[j], eta[pos[[j]]], envir = env)
    if (!is.null(post)) eval(post, envir = env)
    .ll.stop(suppressWarnings(h.eta(eta)), env)
    invisible(TRUE)
}
## nonparametric baseline: Lambda0 is the Breslow estimator computed from
## cox.aux$lp.full; its scale is changed by shifting lp.full (Lambda0 * exp(-s)).
## The profile term sum d_k log(dLambda0_k) is included in the objective.
.ecme.np.env <- function(fn, beta, frail, lower, upper, env, post = NULL, ...)
{
    tt <- get("t", envir = env); dd <- get("delta", envir = env)
    cox <- get("cox.aux", envir = env)
    b <- if (isTRUE(beta)) coef(cox) else NULL
    q <- unlist(lapply(frail, get, envir = env), use.names = FALSE)
    lp0 <- cox$lp.full
    obj <- function(q, s) { cx <- cox; cx$lp.full <- lp0 + s
        fn(c(b, q), cox.aux = cx, ...) - .breslow.jump.ll(tt, dd, cx$lp.full) }
    ## CM-step 1: scale of Lambda0
    glob <- get("i", envir = env) <= 1
    s1 <- .cm1(function(s) obj(q, s), 0, -10, 10, glob)
    ## CM-step 2: frailty parameter(s)
    hf <- function(qq) obj(qq, s1)
    q <- if (!is.null(.ef.state$fix)) .cm.fixed(hf, q, glob) else
        if (length(q) == 1) .cm1(hf, q, lower, upper, glob) else .cmk(hf, q, lower, upper, glob)
    cox$lp.full <- lp0 + s1
    assign("cox.aux", cox, envir = env)
    ## change produced by the CM-steps (used in the stopping rule)
    q0 <- unlist(lapply(frail, get, envir = env), use.names = FALSE)
    assign(".ecme.dif", max(abs(c(q - q0, s1))), envir = env)
    k <- 0
    for (j in seq_along(frail)) { assign(frail[j], q[k + 1], envir = env); k <- k + 1 }
    if (!is.null(post)) eval(post, envir = env)
    .ll.stop(suppressWarnings(obj(q, s1)), env)
    invisible(TRUE)
}
## starting values for the piecewise exponential baseline (no frailty):
## lambda_k = d_k / exposure_k, with exposure weighted by exp(lp)
.pe.start <- function(t, delta, part, lp = 0) {
    K <- length(part); up <- c(part[-1], Inf)
    w <- exp(lp) * rep(1, length(t))
    expo <- sapply(1:K, function(k) sum(w * pmax(0, pmin(t, up[k]) - part[k])))
    dk <- sapply(1:K, function(k) sum(delta[t > part[k] & t <= up[k]]))
    pmax(dk, 0.5)/pmax(expo, 1e-10)
}

## ---------------------------------------------------------------------
## Generalized exponential frailty: closed-form integrals
## I_m(c, a) = int_0^Inf x^m exp(-c x) (1 - exp(-x))^(a - 1) dx
##           = B(c, a) E[(-log W)^m],  W ~ Beta(c, a)   (w = exp(-x)).
## The cumulants of -log W are k_j = (-1)^j [psi^(j-1)(c) - psi^(j-1)(c + a)]
## (all positive), and the moments follow from
##   mu_m = sum_{j=1}^m choose(m - 1, j - 1) k_j mu_{m-j},
## a sum of positive terms (numerically stable). Vectorized in (m, c).
## .lI.ge returns log I_m(c, a); .dlI.ge returns d log I_m / d a, i.e. the
## conditional expectation of log(1 - exp(-x)) under the weight of I_m.
## ---------------------------------------------------------------------
.mom.ge <- function(m, c, a, deriv = FALSE)
{
    n <- max(length(m), length(c)); m <- rep(m, length.out = n); c <- rep(c, length.out = n)
    K <- max(m)
    mu <- matrix(0, n, K + 1); mu[, 1] <- 1
    dmu <- matrix(0, n, K + 1)
    if (K > 0) {
        k <- dk <- matrix(0, n, K)
        for (j in 1:K) {
            k[, j] <- (-1)^j * (psigamma(c, j - 1) - psigamma(c + a, j - 1))
            dk[, j] <- -(-1)^j * psigamma(c + a, j)
        }
        for (mm in 1:K) {
            jj <- 1:mm; w <- choose(mm - 1, jj - 1)
            mu[, mm + 1] <- (k[, jj, drop = FALSE] * mu[, mm - jj + 1, drop = FALSE]) %*% w
            if (deriv) dmu[, mm + 1] <- (dk[, jj, drop = FALSE] * mu[, mm - jj + 1, drop = FALSE] +
                k[, jj, drop = FALSE] * dmu[, mm - jj + 1, drop = FALSE]) %*% w
        }
    }
    idx <- cbind(seq_len(n), m + 1)
    list(mu = mu[idx], dmu = dmu[idx])
}
.lI.ge <- function(m, c, a) lbeta(c, a) + log(.mom.ge(m, c, a)$mu)
.dlI.ge <- function(m, c, a)
{
    M <- .mom.ge(m, c, a, deriv = TRUE)
    digamma(a) - digamma(c + a) + M$dmu/M$mu
}

## covariance matrix of the reported estimates: the inverse of the observed
## information (internal parameterization, Hessian H) transformed by the
## delta method; 'rfun' maps the last k internal (frailty) parameters to the
## reported ones (theta, and p for JSW)
.vcov.ef <- function(H, rfun, k, nms, se = NULL)
{
    V <- try(.solve.sc(H), silent = TRUE)
    x0 <- attr(H, "x0")
    if (inherits(V, "try-error") || is.null(x0)) return(NULL)
    np <- length(x0); jf <- (np - k + 1):np
    J <- diag(np)
    q <- x0[jf]
    for (j in seq_len(k)) {
        h <- 1e-6 * max(abs(q[j]), 1e-3)
        qp <- q; qm <- q; qp[j] <- q[j] + h; qm[j] <- q[j] - h
        J[jf, jf[j]] <- (rfun(qp) - rfun(qm))/(2 * h)
    }
    out <- J %*% V %*% t(J)
    ## keep the diagonal equal to the reported squared standard errors
    if (!is.null(se) && length(se) == np) {
        d <- sqrt(diag(out)); ok <- is.finite(d) & d > 0 & is.finite(se)
        D <- ifelse(ok, se/d, 1)
        out <- out * outer(D, D)
    }
    if (length(nms) == np) dimnames(out) <- list(nms, nms)
    out
}

## ---------------------------------------------------------------------
## Nonparametric baseline: observed information of (beta, frailty parameters)
## from the PROFILE log-likelihood
##   pl(beta, q) = max over Lambda0 of l(beta, q, Lambda0).
## For given (beta, q), the NPMLE of Lambda0 is the fixed point of
##   Lambda0 = Breslow estimator with offset log E[Z_i | data],
##   E[Z_i | data] = -d/ds log E[Z^r_i exp(-s Z)] at s = s_i,
## where the derivative is obtained from the per-cluster log-likelihood
## contributions returned by fn(..., pc = TRUE). Keeping Lambda0 fixed at its
## estimate (as in previous versions) underestimates the standard errors.
## ---------------------------------------------------------------------
.np.profile.hess <- function(fn, x0, nb, env, ...)
{
    tt <- get("t", envir = env); dd <- get("delta", envir = env)
    cl <- get("cluster", envir = env)
    X <- if (nb > 0) get("x", envir = env) else NULL
    cox <- get("cox.aux", envir = env)
    m <- max(cl)
    b0 <- x0[seq_len(nb)]
    xb0 <- if (nb > 0) c(X %*% b0) else 0
    lz0 <- numeric(m); lz0[cl] <- cox$lp.full - xb0
    P1 <- function(par, lp) { cx <- cox; cx$lp.full <- lp; fn(par, cox.aux = cx, pc = TRUE, ...) }
    dlt <- 1e-4
    pl <- function(par) {
        xb <- if (nb > 0) c(X %*% par[seq_len(nb)]) else rep(0, length(tt))
        lz <- lz0
        d.prev <- Inf
        for (it in 1:500) {
            lp <- xb + lz[cl]
            S <- c(rowsum(.breslow(tt, dd, lp) * exp(xb), cl, reorder = TRUE))
            z <- (P1(par, lp + dlt) - P1(par, lp - dlt))/(S * (exp(dlt) - exp(-dlt)))
            z[!is.finite(z) | S <= 0] <- 1
            lzn <- log(pmax(z, 1e-300))
            ## stop at convergence, or when the change stops decreasing (the
            ## numerical-derivative noise floor); an error e in log z changes
            ## pl only by O(e^2)
            d <- max(abs(lzn - lz))
            conv <- d < 1e-10 || (d < 1e-6 && d >= d.prev)
            d.prev <- d
            lz <- lzn
            if (conv) break
        }
        lp <- xb + lz[cl]
        cx <- cox; cx$lp.full <- lp
        fn(par, cox.aux = cx, ...) - .breslow.jump.ll(tt, dd, lp)
    }
    .hessian.sc(pl, x0)
}

## evaluates a numerical expression; NA if it fails or is not finite
.safe.num <- function(expr)
{
    v <- tryCatch(suppressWarnings(as.numeric(expr)), error = function(e) NA_real_)
    if (length(v) != 1 || !is.finite(v)) NA_real_ else v
}
## Kendall's tau of a shared frailty model from the Laplace transform L:
## tau = 4 int_0^Inf s L(s) L''(s) ds - 1 = 1 - 4 int_0^Inf s L'(s)^2 ds,
## computed on the log scale (s = exp(u)) with a numerical derivative of L
.tau.ef <- function(dist.frail, theta, p = 0.5)
{
    theta <- unname(theta); p <- unname(p)
    if (!is.finite(theta) || theta <= 0) return(0)
    L <- function(s) .laplace.ef(dist.frail, theta, s, p)
    f <- function(u) {
        s <- exp(u); h <- 1e-4
        dL <- (L(s * (1 + h)) - L(s * (1 - h)))/(2 * h * s)
        v <- s^2 * dL^2
        v[!is.finite(v)] <- 0
        v
    }
    1 - 4 * integrate(f, -30, 30, rel.tol = 1e-7, subdivisions = 2000, stop.on.error = FALSE)$value
}

## ---------------------------------------------------------------------
## Fits with the frailty variance fixed (argument fixed.theta of
## frailty.fit, used by the profile likelihood intervals of confint).
## .ef.state$fix holds the internal frailty parameter for that theta; the
## ECME frailty step then sets the parameter to that value (JSW: p is still
## estimated, with gamma determined by theta and p).
## ---------------------------------------------------------------------
.ef.state <- new.env(parent = emptyenv())
.fix.spec <- function(dist.frail, theta)
{
    q <- .frail.par(dist.frail, theta)
    switch(dist.frail,
        GA = , IG = , WL = , BS = list(type = "single", value = theta),
        TN = list(type = "single", value = q$nu),
        MIG = , MBS = list(type = "single", value = q$m),
        GE = list(type = "single", value = q$alpha),
        WSU = list(type = "single", value = q$phi),
        WSH = , WAK = list(type = "single", value = q$s),
        JSW = list(type = "jsw", gam = function(p) .frail.par("JSW", theta, p)$gamma))
}
.cm.fixed <- function(hf, q, glob)
{
    F <- .ef.state$fix
    if (F$type == "single") return(F$value)
    hp <- function(p) { g <- try(F$gam(p), silent = TRUE)
        if (inherits(g, "try-error")) Inf else hf(c(p, g)) }
    p1 <- .cm1(hp, min(max(q[1], 1e-5), 1 - 1e-5), 1e-6, 1 - 1e-6, glob)
    c(p1, F$gam(p1))
}

## starting values of (p, gamma) for the JSW frailty (see frailty.fit)
.jsw.start <- function() if (is.null(.ef.state$jsw.start)) c(0.5, 0.5) else .ef.state$jsw.start

## additional stopping rule for slow fits: after 200 iterations, the algorithm
## stops when the observed log-likelihood changes less than 1e-9 (relative)
## in 10 consecutive iterations. This happens when a parameter is on (or very
## close to) the boundary, where the parameters can keep moving with no change
## in the likelihood (e.g. theta close to 0 for WSU, WSH and WAK). The loop of
## the calling function then ends (its tolerance is set to Inf).
.ll.stop <- function(f1, env)
{
    if (!is.finite(f1)) return(invisible(FALSE))
    i <- get("i", envir = env)
    prev <- if (exists(".ll.prev", envir = env, inherits = FALSE)) get(".ll.prev", envir = env) else NA
    nst <- if (exists(".ll.nst", envir = env, inherits = FALSE)) get(".ll.nst", envir = env) else 0
    nst <- if (i > 200 && is.finite(prev) && abs(f1 - prev) < 1e-9 * (1 + abs(f1))) nst + 1 else 0
    assign(".ll.prev", f1, envir = env); assign(".ll.nst", nst, envir = env)
    if (nst >= 10) assign("prec", Inf, envir = env)
    ## fits with theta fixed (profile likelihood): they stop when the observed
    ## log-likelihood (f1 is its negative) has not improved by more than
    ## 1e-7 (relative) in 3 consecutive iterations. With theta fixed, the
    ## parameter-based criterion can fail to be met because of the tolerance of
    ## the M-steps, while the likelihood is already at its maximum.
    if (!is.null(.ef.state$fix)) {
        best <- if (exists(".ll.best", envir = env, inherits = FALSE)) get(".ll.best", envir = env) else Inf
        nim <- if (exists(".ll.nim", envir = env, inherits = FALSE)) get(".ll.nim", envir = env) else 0
        nim <- if (i >= 5 && f1 > best - 1e-7 * (1 + abs(f1))) nim + 1 else 0
        assign(".ll.best", min(best, f1), envir = env); assign(".ll.nim", nim, envir = env)
        if (nim >= 3) assign("prec", Inf, envir = env)
    }
    invisible(TRUE)
}

## starting values for the Gompertz baseline (hazard lambda exp(rho t), rho > 0).
## Step 1: Gompertz proportional hazards model without frailty (beta from the Cox
## fit; for a given rho, lambda has a closed form, so log(rho) is found by a
## one-dimensional search). Step 2: shared gamma frailty Gompertz model, whose
## marginal likelihood has a closed form, maximized from several values of rho;
## its (beta, rho, lambda) are the starting values for every frailty. Without step 2
## the start could be far from the maximum when the frailty variance is large (the
## marginal hazard is much flatter than the conditional one), and the EM algorithm
## could end at a local maximum with rho close to 0. rho is kept in
## [1e-4/mean(t), 30/max(t)] (no overflow of exp(rho t)).
.gomp.start <- function(t, delta, x = NULL, cluster = NULL)
{
    nb <- if (is.null(x)) 0 else ncol(x)
    b0 <- if (nb > 0) {
        cf <- try(suppressWarnings(coef(coxph(Surv(t, delta) ~ x))), silent = TRUE)
        if (inherits(cf, "try-error") || any(!is.finite(cf))) rep(0, nb) else unname(cf)
    } else numeric(0)
    mt <- max(mean(t), 1e-8)
    lr.lo <- log(1e-4/mt); lr.hi <- log(30/max(t))
    if (lr.hi <= lr.lo) lr.hi <- lr.lo + 1
    lam.hat <- function(b, rho) {
        eta <- if (nb > 0) c(x %*% b) else 0
        sum(delta)/sum(exp(eta) * expm1(rho * t)/rho)
    }
    nll <- function(par) {
        b <- par[seq_len(nb)]; rho <- exp(par[nb + 1]); lam <- exp(par[nb + 2])
        eta <- if (nb > 0) c(x %*% b) else 0
        v <- -sum(delta * (log(lam) + rho * t + eta) - lam * expm1(rho * t)/rho * exp(eta))
        if (is.finite(v)) v else 1e100
    }
    prof <- function(lr) nll(c(b0, lr, log(lam.hat(b0, exp(lr)))))
    lr <- optimize(prof, c(lr.lo, lr.hi))$minimum
    par <- c(b0, lr, log(lam.hat(b0, exp(lr))))
    o <- try(optim(par, nll, method = "L-BFGS-B", lower = c(rep(-Inf, nb), lr.lo, -Inf),
        upper = c(rep(Inf, nb), lr.hi, Inf)), silent = TRUE)
    if (!inherits(o, "try-error") && is.finite(o$value) && o$value <= nll(par)) par <- o$par
    ## step 2: shared gamma frailty model
    if (!is.null(cluster)) {
        cl <- as.integer(factor(cluster)); d.i <- c(rowsum(delta, cl, reorder = TRUE))
        nll.g <- function(q) {
            b <- q[seq_len(nb)]; rho <- exp(q[nb + 1]); lam <- exp(q[nb + 2]); th <- exp(q[nb + 3])
            eta <- if (nb > 0) c(x %*% b) else 0
            H.i <- c(rowsum(lam * expm1(rho * t)/rho * exp(eta), cl, reorder = TRUE))
            v <- -(sum(delta * (log(lam) + rho * t + eta)) + sum(lgamma(1/th + d.i) - lgamma(1/th) +
                d.i * log(th) - (1/th + d.i) * log1p(th * H.i)))
            if (is.finite(v)) v else 1e100
        }
        lo <- c(rep(-Inf, nb), lr.lo, -Inf, log(1e-3)); up <- c(rep(Inf, nb), lr.hi, Inf, log(20))
        best <- NULL
        for (lr1 in unique(c(par[nb + 1], log(1/mt), log(0.3/mt), log(3/mt)))) {
            lr1 <- min(max(lr1, lr.lo), lr.hi)
            b1 <- par[seq_len(nb)]
            q0 <- c(b1, lr1, log(lam.hat(b1, exp(lr1))), 0)
            og <- try(optim(q0, nll.g, method = "L-BFGS-B", lower = lo, upper = up), silent = TRUE)
            if (!inherits(og, "try-error") && is.finite(og$value) && og$value < 1e99 &&
                (is.null(best) || og$value < best$value)) best <- og
        }
        if (!is.null(best)) par <- best$par[seq_len(nb + 2)]
    }
    lr0 <- min(log(0.1/mt), lr.hi)
    if (par[nb + 1] < lr0) {
        par[nb + 1] <- lr0
        par[nb + 2] <- log(lam.hat(par[seq_len(nb)], exp(lr0)))
    }
    list(beta = par[seq_len(nb)], rho = exp(par[nb + 1]), lambda = exp(par[nb + 2]))
}

## starting values for the log-logistic baseline (Lambda0(t) = log(1 + lambda t^rho)):
## (rho, lambda) from the log-logistic fit without covariates (survreg), beta from the
## Cox fit, then the proportional hazards log-logistic model without frailty, and
## then the shared gamma frailty log-logistic model (closed-form marginal
## likelihood) from several values of rho, as for the Gompertz baseline
.llog.start <- function(t, delta, x = NULL, cluster = NULL)
{
    nb <- if (is.null(x)) 0 else ncol(x)
    b0 <- if (nb > 0) {
        cf <- try(suppressWarnings(coef(coxph(Surv(t, delta) ~ x))), silent = TRUE)
        if (inherits(cf, "try-error") || any(!is.finite(cf))) rep(0, nb) else unname(cf)
    } else numeric(0)
    sr <- try(suppressWarnings(survreg(Surv(t, delta) ~ 1, dist = "loglogistic")), silent = TRUE)
    if (!inherits(sr, "try-error") && is.finite(sr$scale)) {
        rho0 <- 1/sr$scale; lam0 <- exp(-coef(sr)[1]/sr$scale)
    } else { rho0 <- 1; lam0 <- sum(delta)/sum(t) }
    lr.lo <- log(0.05); lr.hi <- log(50)
    rho0 <- min(max(rho0, exp(lr.lo)), exp(lr.hi))
    lt <- log(t)
    nll <- function(par) {
        b <- par[seq_len(nb)]; rho <- exp(par[nb + 1]); lam <- exp(par[nb + 2])
        eta <- if (nb > 0) c(x %*% b) else 0
        H <- log1p(lam * exp(rho * lt))
        v <- -sum(delta * (log(lam) + log(rho) + (rho - 1) * lt - H + eta) - H * exp(eta))
        if (is.finite(v)) v else 1e100
    }
    par <- c(b0, log(rho0), unname(log(lam0)))
    o <- try(optim(par, nll, method = "L-BFGS-B", lower = c(rep(-Inf, nb), lr.lo, -Inf),
        upper = c(rep(Inf, nb), lr.hi, Inf)), silent = TRUE)
    if (!inherits(o, "try-error") && is.finite(o$value) && o$value <= nll(par)) par <- o$par
    if (!is.null(cluster)) {
        cl <- as.integer(factor(cluster)); d.i <- c(rowsum(delta, cl, reorder = TRUE))
        nll.g <- function(q) {
            b <- q[seq_len(nb)]; rho <- exp(q[nb + 1]); lam <- exp(q[nb + 2]); th <- exp(q[nb + 3])
            eta <- if (nb > 0) c(x %*% b) else 0
            H <- log1p(lam * exp(rho * lt))
            H.i <- c(rowsum(H * exp(eta), cl, reorder = TRUE))
            v <- -(sum(delta * (log(lam) + log(rho) + (rho - 1) * lt - H + eta)) + sum(lgamma(1/th + d.i) -
                lgamma(1/th) + d.i * log(th) - (1/th + d.i) * log1p(th * H.i)))
            if (is.finite(v)) v else 1e100
        }
        lo <- c(rep(-Inf, nb), lr.lo, -Inf, log(1e-3)); up <- c(rep(Inf, nb), lr.hi, Inf, log(20))
        best <- NULL
        for (k in c(1, 0.6, 1.6)) {
            lr1 <- min(max(par[nb + 1] + log(k), lr.lo), lr.hi)
            q0 <- c(par[seq_len(nb)], lr1, par[nb + 2], 0)
            og <- try(optim(q0, nll.g, method = "L-BFGS-B", lower = lo, upper = up), silent = TRUE)
            if (!inherits(og, "try-error") && is.finite(og$value) && og$value < 1e99 &&
                (is.null(best) || og$value < best$value)) best <- og
        }
        if (!is.null(best)) par <- best$par[seq_len(nb + 2)]
    }
    list(beta = par[seq_len(nb)], rho = exp(par[nb + 1]), lambda = exp(par[nb + 2]))
}
