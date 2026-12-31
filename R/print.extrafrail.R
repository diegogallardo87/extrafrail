print.extrafrail <- function(x, digits = max(3L, getOption("digits") - 3L), ...) 
{
    uni <- all(as.numeric(names(table(table(x$id)))) == 1)
    bi <- all(as.numeric(names(table(table(x$id)))) == 2)
	type <- "Multivariate"
	if(uni) type <-"Univariate"
	if(bi) type <-"Bivariate"
    dist <- switch(x$dist,
        np = "non-parametric",
        pe = "piecewise exponential",
        x$dist)
    frail <- c(
        WL   = "weighted Lindley",
        GA   = "gamma",
        IG   = "inverse Gaussian",
        BS   = "Birnbaum-Saunders",
        TN   = "truncated normal",
        MIG  = "mixture of inverse Gaussian",
        MBS  = "mixture of Birnbaum-Saunders",
        GE   = "generalized exponential",
        JSW  = "Jorgensen-Seshadri-Whitmore",
        WSH  = "weighted Shanker",
        WSU  = "weighted Sujatha",
        WAK  = "weighted Akash"
    )[x$dist.frail]
    cat(type, " ", frail, " frailty model with\n",
        dist, " survival function\n",
        sep = "")

    cat("Coefficients:\n")
    print.default(
        format(x$coefficients, digits = digits),
        print.gap = 2L,
        quote = FALSE
    )
    invisible(x)
}
