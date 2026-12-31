## Simulation of clustered survival data from the shared frailty models of
## frailty.fit: hazard of subject j in cluster i
##   h_ij(t | z_i) = z_i * h0(t) * exp(x_ij' beta),  E(Z) = 1, Var(Z) = theta.

## inverse Gaussian with mean mu and shape lambda (Michael, Schucany and Haas, 1976)
.rIG <- function(n, mu, lambda)
{
    mu <- rep(mu, length.out = n); lambda <- rep(lambda, length.out = n)
    y <- rnorm(n)^2
    x <- mu + mu^2 * y/(2 * lambda) - (mu/(2 * lambda)) *
        sqrt(4 * mu * lambda * y + mu^2 * y^2)
    ifelse(runif(n) <= mu/(mu + x), x, mu^2/x)
}
## Birnbaum-Saunders with mean mu and shape parameter phi (alpha^2 = 2/phi)
.rBSm <- function(n, mu, phi)
{
    alpha <- sqrt(2/phi); beta <- mu * phi/(phi + 1)
    w <- rnorm(n) * alpha/2
    beta * (w + sqrt(w^2 + 1))^2
}
## internal parameters of each frailty as a function of theta = Var(Z)
.frail.par <- function(dist.frail, theta, p = 0.5)
{
    ratio <- function(x) exp(dnorm(x, log = TRUE) - pnorm(x, log.p = TRUE))
    inv <- function(f, lo, hi) uniroot(function(u) f(u) - theta, c(lo, hi),
        tol = 1e-12)$root
    switch(dist.frail,
        GA = , IG = , WL = list(theta = theta),
        BS = {
            if (theta >= 5) stop("theta must be < 5 for the BS frailty")
            list(phi = (1 + sqrt(3 * theta + 1) - theta)/theta)
        },
        TN = {
            if (theta >= 1) stop("theta must be < 1 for the TN frailty")
            vari <- function(nu) (nu + ratio(nu))^(-2) - ratio(nu)/(nu + ratio(nu))
            list(nu = inv(vari, -1e3, 1e3))
        },
        MIG = list(m = inv(function(m) (1 - m) * (1 + 2 * m - m^3)/m^2, 1e-8, 1 - 1e-12)),
        MBS = {
            V <- function(m) { ts <- m^2/(1 - m)
                (-m^2 + m + 1) * (2 * ts + 5)/(ts + 1)^2 + m * (1 - m) }
            if (theta >= V(1e-8)) stop("theta too large for the MBS frailty")
            list(m = inv(V, 1e-8, 1 - 1e-12))
        },
        GE = {
            V <- function(a) (trigamma(1) - trigamma(a + 1))/(digamma(a + 1) - digamma(1))^2
            list(alpha = inv(V, 1e-6, 1e6))
        },
        JSW = {
            V <- function(g) g * (1 - g) * (1 + (1 - g) * (3 - p)/g)/p
            list(gamma = inv(V, 1e-12, 1 - 1e-12), p = p)
        },
        WSU = {
            V <- function(phi) { s <- (phi * (phi + 1) * (phi + 2))^(1/3)
                D <- s^2 + phi * s + phi * (phi + 1)
                phi * (phi + 1) * (s^2 + (phi + 2) * s + (phi + 2) * (phi + 3))/(s^2 * D) - 1 }
            if (theta >= V(1e-8)) stop("theta too large for the WSU frailty")
            list(phi = inv(V, 1e-8, 1e6))
        },
        WSH = {
            ph <- function(s) 0.5 * (-(s^2 - s + 1) + sqrt((s^2 - s + 1)^2 + 4 * s^3))
            V <- function(s) { p <- ph(s); p * (p + 1) * (s^2 + p + 2)/(s^2 * (s^2 + p)) - 1 }
            s <- inv(V, 1e-4, 1e5); list(s = s, phi = ph(s))
        },
        WAK = {
            ph <- function(s) .phi.ak(s)
            V <- function(s) { p <- ph(s); p * (p + 1) * (s^2 + (p + 2) * (p + 3))/(s^2 *
                (s^2 + p * (p + 1))) - 1 }
            s <- inv(V, 1e-3, 1e4); list(s = s, phi = ph(s))
        })
}
## random generation of the unit-mean frailties
.rfrail <- function(n, dist.frail, theta, p = 0.5)
{
    if (theta <= 0) return(rep(1, n))
    q <- .frail.par(dist.frail, theta, p)
    switch(dist.frail,
        GA = rgamma(n, 1/theta, 1/theta),
        IG = .rIG(n, 1, 1/theta),
        WL = {  # mixture of gamma(b, a) and gamma(b + 1, a)
            a <- theta * (theta + 4)/(2 * (theta + 2)); b <- 4/(theta * (theta + 4))
            k <- rbinom(n, 1, a * b/(1 + a * b))
            rgamma(n, b + k, scale = a)
        },
        BS = .rBSm(n, 1, q$phi),
        TN = {  # N(nu/g, 1/g^2) truncated at 0, by inversion on the log scale
            g <- q$nu + exp(dnorm(q$nu, log = TRUE) - pnorm(q$nu, log.p = TRUE))
            w <- qnorm(log(runif(n)) + pnorm(q$nu, log.p = TRUE), lower.tail = FALSE,
                log.p = TRUE)
            (q$nu + w)/g
        },
        MIG = {
            m <- q$m; lam <- m^2/(1 - m)
            k <- rbinom(n, 1, 1 - m)
            .rIG(n, m + k, lam)
        },
        MBS = {
            m <- q$m; ts <- m^2/(1 - m)
            k <- rbinom(n, 1, 1 - m)
            .rBSm(n, m + k, ts)
        },
        GE = -log1p(-runif(n)^(1/q$alpha))/(digamma(q$alpha + 1) - digamma(1)),
        JSW = {  # (1 - p) IG(g, lam) + p length-biased IG(g, lam)
            g <- q$gamma; lam <- q$p * g^2/(1 - g)
            k <- rbinom(n, 1, q$p)
            .rIG(n, g, lam) + k * (g^2/lam) * rnorm(n)^2
        },
        WSU = {  # mixture of gamma(phi + j, s), j = 0, 1, 2
            phi <- q$phi; s <- (phi * (phi + 1) * (phi + 2))^(1/3)
            w <- c(1, phi/s, phi * (phi + 1)/s^2)
            rgamma(n, phi + sample(0:2, n, TRUE, prob = w), rate = s)
        },
        WSH = {  # mixture of gamma(phi, s) and gamma(phi + 1, s)
            w <- c(q$s, q$phi/q$s)
            rgamma(n, q$phi + sample(0:1, n, TRUE, prob = w), rate = q$s)
        },
        WAK = {  # mixture of gamma(phi, s) and gamma(phi + 2, s)
            w <- c(1, q$phi * (q$phi + 1)/q$s^2)
            rgamma(n, q$phi + 2 * sample(0:1, n, TRUE, prob = w), rate = q$s)
        })
}

simfrail <- function(m, ni = 2, dist.frail = "gamma", theta = 0.5, dist = "weibull",
    rho = 1, lambda = 1, part = NULL, beta = NULL, x = NULL, p = 0.5,
    cens.rate = 0, tau = Inf)
{
    if (dist.frail == "gamma") dist.frail <- "GA"
    if (!any(dist.frail == c("GA", "IG", "WL", "BS", "TN", "MIG", "MBS", "GE",
        "JSW", "WSH", "WSU", "WAK")))
        stop("frailty distribution is not recognized")
    if (!any(dist == c("weibull", "exponential", "pe", "gompertz", "loglogistic")))
        stop("dist must be 'weibull', 'exponential', 'gompertz', 'loglogistic' or 'pe'")
    if (length(theta) != 1 || theta < 0) stop("theta must be a non-negative number")
    m <- round(m)
    ni <- rep(round(ni), length.out = m)
    if (any(ni < 1)) stop("ni must be >= 1")
    n <- sum(ni)
    cluster <- rep(seq_len(m), ni)
    if (!is.null(beta)) {
        if (is.null(x)) {
            x <- matrix(rnorm(n * length(beta)), n, length(beta))
        } else x <- as.matrix(x)
        if (nrow(x) != n || ncol(x) != length(beta))
            stop("x must have sum(ni) rows and length(beta) columns")
        if (is.null(colnames(x))) colnames(x) <- paste0("x", seq_len(ncol(x)))
        lp <- c(x %*% beta)
    } else lp <- rep(0, n)
    z <- .rfrail(m, dist.frail, theta, p)
    H <- rexp(n)/(z[cluster] * exp(lp))   # Lambda0(T) = E/(z exp(x'beta))
    if (dist == "exponential") { rho <- 1; dist <- "weibull" }
    if (dist == "weibull") {
        T <- (H/lambda)^(1/rho)
    } else if (dist == "loglogistic") {
        ## Lambda0(t) = log(1 + lambda t^rho)
        T <- (expm1(H)/lambda)^(1/rho)
    } else if (dist == "gompertz") {
        ## Lambda0(t) = lambda (exp(rho t) - 1)/rho
        if (rho <= 0) stop("rho must be positive for the Gompertz distribution")
        T <- log1p(rho * H/lambda)/rho
    } else {
        if (is.null(part)) stop("part must be specified for the piecewise exponential distribution")
        part <- sort(unique(as.numeric(part)))
        if (part[1] != 0) part <- c(0, part)
        if (length(lambda) != length(part))
            stop("lambda must have one rate for each interval defined by part")
        cumH <- c(0, cumsum(lambda[-length(lambda)] * diff(part)))
        idx <- findInterval(H, cumH)
        T <- part[idx] + (H - cumH[idx])/lambda[idx]
    }
    C <- if (cens.rate > 0) rexp(n, cens.rate) else rep(Inf, n)
    C <- pmin(C, tau)
    out <- data.frame(time = pmin(T, C), status = as.numeric(T <= C), cluster = cluster)
    if (!is.null(beta)) out <- cbind(out, as.data.frame(x))
    attr(out, "frailty") <- z
    out
}

## phi as a function of the WAK scale parameter (copy of the internal phi.ak of frailty.fit)
.phi.ak <- function(theta) {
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

## Laplace transform E[exp(-s Z)] of the unit-mean frailties (theta = Var(Z))
.laplace.ef <- function(dist.frail, theta, s, p = 0.5)
{
    if (dist.frail == "gamma") dist.frail <- "GA"
    if (theta <= 0) return(exp(-s))
    q <- .frail.par(dist.frail, theta, p)
    LIG <- function(mu, lam, s) exp((lam/mu) * (1 - sqrt(1 + 2 * mu^2 * s/lam)))
    LBS <- function(s, phi) { u <- sqrt(1 + 4 * s/(phi + 1))
        0.5 * (1 + 1/u) * exp(0.5 * phi * (1 - u)) }
    LGm <- function(s, shape, rate, w) {
        w <- w/sum(w); out <- 0
        for (j in seq_along(w)) out <- out + w[j] * (1 + s/rate)^(-shape[j])
        out }
    switch(dist.frail,
        GA = (1 + theta * s)^(-1/theta),
        IG = exp((1 - sqrt(1 + 2 * theta * s))/theta),
        WL = { a <- theta * (theta + 4)/(2 * (theta + 2)); b <- 4/(theta * (theta + 4))
            (1 + a * s)^(-b - 1) * (1 + theta * s/2) },
        BS = LBS(s, q$phi),
        TN = exp(.lM.tn(s, q$nu, 0)),
        MIG = { m <- q$m; lam <- m^2/(1 - m)
            m * LIG(m, lam, s) + (1 - m) * LIG(m + 1, lam, s) },
        MBS = { m <- q$m; ts <- m^2/(1 - m)
            m * LBS(m * s, ts) + (1 - m) * LBS((m + 1) * s, ts) },
        GE = { y <- digamma(q$alpha + 1) - digamma(1)
            exp(log(q$alpha) + lbeta(s/y + 1, q$alpha)) },
        JSW = { g <- q$gamma; lam <- q$p * g^2/(1 - g)
            LIG(g, lam, s) * (1 - q$p + q$p/sqrt(1 + 2 * g^2 * s/lam)) },
        WSU = { phi <- q$phi; r <- (phi * (phi + 1) * (phi + 2))^(1/3)
            LGm(s, phi + 0:2, r, c(1, phi/r, phi * (phi + 1)/r^2)) },
        WSH = LGm(s, q$phi + 0:1, q$s, c(q$s, q$phi/q$s)),
        WAK = LGm(s, q$phi + c(0, 2), q$s, c(1, q$phi * (q$phi + 1)/q$s^2)))
}
