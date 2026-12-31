## baseline cumulative hazard Lambda0(t) of a fitted model (internal; available to
## the user through predict(..., baseline = TRUE))
.baseCH <-
function(t, fit)
{
if(!inherits(fit,"extrafrail")) stop("fit must be an object of extrafrail class")
if(!is.numeric(t)) stop("t must be a numeric vector")
t<-as.vector(t)
t[which(t<0)]=0
cf<-fit$coefficients
if(fit$dist=="np")
{
Lambda0<-fit$Lambda0
## right-continuous step function, equal to 0 before the first time
ss=c(0, Lambda0[,2])[findInterval(t, Lambda0[,1])+1]
}
if(fit$dist=="weibull")
{
ss=cf["lambda"]*t^cf["rho"]
}
if(fit$dist=="gompertz")
{
ss=cf["lambda"]*expm1(cf["rho"]*t)/cf["rho"]
}
if(fit$dist=="loglogistic")
{
ss=log1p(cf["lambda"]*t^cf["rho"])
}
if(fit$dist=="exponential")
{
ss=cf["lambda"]*t
}
if(fit$dist=="pe")
{
lambda<-cf[paste("lambda", 1:length(fit$part), sep="")]
ss=-ppexp(t, rate=lambda, t=fit$part, lower.tail=FALSE, log.p=TRUE)
}
as.numeric(ss)
}
