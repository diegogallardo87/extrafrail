## Fits the shared frailty model with every frailty distribution of the package
## (or a subset of them) for the same data, regression structure and baseline
## distribution, and summarizes the fits for comparison.
frailty.fit.all <- function(formula, data, dist = "np", frailties = NULL,
    prec = 1e-04, max.iter = 1000, part = NULL, sort.by = c("AIC", "BIC", "logLik", "none"),
    verbose = FALSE)
{
    all.fr <- c("GA", "IG", "WL", "BS", "TN", "MIG", "MBS", "GE", "JSW", "WSH", "WSU", "WAK")
    if (is.null(frailties)) frailties <- all.fr
    frailties[frailties == "gamma"] <- "GA"
    bad <- setdiff(frailties, all.fr)
    if (length(bad)) stop("frailty distribution(s) not recognized: ", paste(bad, collapse = ", "))
    frailties <- unique(frailties)
    sort.by <- match.arg(sort.by)
    fits <- vector("list", length(frailties)); names(fits) <- frailties
    rows <- vector("list", length(frailties))
    for (k in seq_along(frailties)) {
        fr <- frailties[k]
        if (verbose) message("fitting the ", fr, " frailty model")
        wrn <- character(0)
        t0 <- proc.time()[3]
        f <- tryCatch(withCallingHandlers(
            frailty.fit(formula, data, dist.frail = fr, dist = dist, prec = prec,
                max.iter = max.iter, part = part),
            warning = function(w) { wrn <<- c(wrn, conditionMessage(w)); invokeRestart("muffleWarning") }),
            error = function(e) e)
        tm <- unname(proc.time()[3] - t0)
        if (inherits(f, "error")) {
            fits[k] <- list(NULL)
            rows[[k]] <- data.frame(frailty = fr, logLik = NA_real_, df = NA_integer_, AIC = NA_real_,
                BIC = NA_real_, theta = NA_real_, se.theta = NA_real_, tau = NA_real_,
                converged = FALSE, time = tm, note = paste("error:", conditionMessage(f)),
                stringsAsFactors = FALSE)
            next
        }
        f$warnings <- wrn
        fits[[k]] <- f
        ll <- logLik(f); df <- attr(ll, "df")
        rows[[k]] <- data.frame(frailty = fr, logLik = as.numeric(ll), df = as.integer(df),
            AIC = -2 * as.numeric(ll) + 2 * df, BIC = -2 * as.numeric(ll) + log(attr(ll, "nobs")) * df,
            theta = unname(f$coefficients["theta"]), se.theta = unname(f$se["theta"]),
            tau = if (is.null(f$tau)) NA_real_ else unname(f$tau),
            converged = isTRUE(f$converged), time = tm,
            note = if (length(wrn)) paste(unique(wrn), collapse = "; ") else "",
            stringsAsFactors = FALSE)
    }
    tab <- do.call(rbind, rows)
    if (sort.by != "none") {
        o <- if (sort.by == "logLik") order(-tab$logLik, na.last = TRUE) else order(tab[[sort.by]], na.last = TRUE)
        tab <- tab[o, ]
    }
    rownames(tab) <- NULL
    best <- if (all(is.na(tab$AIC))) NA_character_ else tab$frailty[which.min(tab$AIC)]
    out <- list(fits = fits, table = tab, best = best, dist = dist, formula = formula,
        sort.by = sort.by, call = match.call())
    class(out) <- "extrafrail.all"
    out
}

print.extrafrail.all <- function(x, digits = 4, ...)
{
    cat("Shared frailty models fitted with the", x$dist, "baseline\n")
    cat("Formula: "); print(x$formula, showEnv = FALSE)
    tab <- x$table
    tab$note <- ifelse(nchar(tab$note) > 40, paste0(substr(tab$note, 1, 37), "..."), tab$note)
    num <- vapply(tab, is.numeric, logical(1))
    tab[num] <- lapply(tab[num], function(v) signif(v, digits))
    print(tab, row.names = FALSE, ...)
    if (!is.na(x$best)) cat("\nLowest AIC:", x$best, "\n")
    invisible(x)
}

summary.extrafrail.all <- function(object, ...) object$table

## coefficients of each fitted model (a list, one element per frailty)
coef.extrafrail.all <- function(object, ...)
{
    cf <- lapply(object$fits, function(f) if (is.null(f)) NULL else f$coefficients)
    cf[!vapply(cf, is.null, logical(1))]
}
