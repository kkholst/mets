##' G-Estimator for Cox and Fine-Gray Models
##'
##' Computes the G-estimator (G-formula) for standardized survival or cumulative incidence estimates:
##' \deqn{ \hat S(t, A=a) = n^{-1} \sum_i \hat S(t, A=a, Z_i) }
##'
##' Based on a \code{phreg} or \code{cifreg} object. Provides influence functions for these risk estimates,
##' allowing for standard error computation.
##'
##' If the first covariate is a factor, contrasts between all levels are computed automatically.
##' If it is continuous, specific values must be provided via \code{Avalues}.
##'
##' @param x Object of class \code{"phreg"} or \code{"cifreg"}.
##' @param data Data frame for risk averaging. Must be part of the data used for fitting unless \code{same.data=FALSE}.
##' @param time Time point for estimation.
##' @param Avalues Values to compare for the first covariate \eqn{A}.
##' @param varname Name of the variable to be treated as the treatment/exposure variable (default is the first variable).
##' @param same.data Logical; assumes the same data is used for fitting and averaging.
##' @param First Logical; if \code{TRUE}, uses only the first record for G-averaging (useful for start-stop structures).
##'
##' @return An object of class \code{"survivalG"} containing:
##' \item{risk}{Standardized risk estimates.}
##' \item{risk.iid}{Influence functions for the risk estimates.}
##' \item{difference}{Pairwise differences in risks.}
##' \item{ratio}{Risk ratios.}
##' \item{survival.ratio}{Survival ratios (for \code{phreg}).}
##' \item{survival.difference}{Survival differences (for \code{phreg}).}
##'
##' @author Thomas Scheike
##' @aliases survivalGtime
##' @examples
##' data(bmt)
##' bmt$time <- bmt$time + runif(408) * 0.001
##' bmt$event <- (bmt$cause != 0) * 1
##' bmt$id <- 1:408
##' dfactor(bmt) <- tcell.f ~ tcell
##'
##' # Fine-Gray model
##' fg1 <- cifregFG(Event(time, cause) ~ tcell.f + platelet + age, bmt,
##'               cause = 1, cox.prep = TRUE)
##' summary(survivalG(fg1, bmt, 50))
##'
##' \donttest{ ## Reduce Ex.Timings
##' # Cox model
##' ss <- phreg(Surv(time, event) ~ tcell.f + platelet + age, bmt)
##' summary(survivalG(ss, bmt, 50))
##'
##' # Stratified Cox model
##' ss <- phreg(Surv(time, event) ~ strata(tcell.f) + platelet + age, bmt)
##' summary(survivalG(ss, bmt, 50))
##'
##' # Time-varying G-estimates
##' sst <- survivalGtime(ss, bmt, n = 50)
##' plot(sst)
##'
##' # Among treated (specify id to link influence functions)
##' ss <- phreg(Surv(time, event) ~ tcell.f + platelet + age + cluster(id), bmt)
##' summary(survivalG(ss, subset(bmt, tcell == 1), 50))
##' }
##' @aliases survivalGtime
##' @export
survivalG <- function(x,data,time=NULL,Avalues=NULL,varname=NULL,same.data=TRUE,First=FALSE)
{# {{{
if (is.null(time)) stop("Give time for estimation of survival/cumulative incidence\n")
if (inherits(x,c("cifreg","phreg","recreg")))
Aiid <- iidBaseline(x,time=time) else stop("Must be cifregFG/phreg/recreg object \n");

### dealing with first variable
if (is.null(varname))  {
   treat.name <- all.vars(update.formula(x$formula,1~.))[1]
} else treat.name <- varname
treatvar <- data[,treat.name]

Alevels <- NULL
if (is.factor(treatvar)) {
   ## treatvar, levels to look at
   if (is.null(Avalues)) Alevels <- levels(treatvar) else Alevels <- Avalues
} else {
   Alevels <- Avalues
}
if (is.null(Alevels)) stop("must either have a factor as first variable or give Avalues for risk average")

## for recreg take first record only of each subject
cid <- countID(data.frame(id=x$id))
if (inherits(x,"recreg") | First) {
    FirstId <- which(cid$Countid==1)
    data <- data[FirstId,]
}

desx <- update_design(x$design,data=data)
if (is.null(desx$cluster)) { ## data must be same as data used for x
   id <- x$id
} else {
  id <- desx$cluster-1
}
datA <- data


k <- 1; risks <- c(); DariskG <- list()
for (a in Alevels) { ## {{{
   datA[,treat.name] <- a
   pp <- predict(x,datA,time,se=0)
   Xbase <- 1*outer(pp$strata,0:(x$nstrata-1),"==")

 if (inherits(x,"cifreg")) {
    ps0 <- c(pp$cif);
    Dma  <- cbind(c(pp$RR)*c(1-ps0)*Xbase,c((1-ps0)*pp$cumhaz)*pp$X);
 } else if (inherits(x,"recreg")) {
    ps0 <- pp$cumhaz;
    Dma <-  cbind(c(pp$RR)*Xbase,c(pp$cumhaz)*pp$X)
 } else if (inherits(x,"phreg"))  {
    ps0 <- c(pp$surv);
    Dma  <- -cbind(c(pp$RR)*ps0*Xbase,c(ps0*pp$cumhaz)*pp$X);
 }
 risks <- cbind(risks,ps0)
 DariskG[[k]] <- apply(Dma,2,sum)
 k <- k+1
} ## }}}

predictAiid <- NULL
###
Grisk <- apply(risks,2,mean)
risk.iid  <- t(t(risks)-Grisk)
### order after all id in data
nid <- max(x$id)+1
ndata <- length(unique(id))

## after id.data, if sub-data then still ok sorted after id.data=0:nid
risk.iid <- apply(risk.iid,2,sumstrata,id,nid)/ndata

## sorted after x$id, so is risk.iid
coxiid <- cbind(Aiid$base.iid,Aiid$beta.iid)

if (same.data) {
   for (a in seq_along(Alevels)) risk.iid[,a] <- risk.iid[,a]+ coxiid %*% DariskG[[a]]/ndata
   vv <- crossprod(risk.iid)
} else {
   predictAiid <- matrix(0,ndata,ncol(risks))
   for (a in seq_along(Alevels))  {
###	risk.iid[,a] <- risk.iid[,a]
	predictAiid[,a] <- coxiid %*% DariskG[[a]]/ndata
   }
   risk.iid <- rbind(risk.iid,predictAiid)
   vv <- crossprod(risk.iid)
}

## differences are always defined and serve as template (dimension, rownames)
## for the NA-filled versions of undefined ratios
if (inherits(x,"cifreg") | inherits(x,"recreg")) {
  out <- estimate(coef=Grisk,vcov=vv,labels=paste("risk",Alevels,sep=""))
  ed  <- estimate(coef=Grisk,vcov=vv,f=function(p) (p[-1])-(p[1]))
  ## log(p[-1]/p[1]) needs all risks > 0
  rd  <- safe.estimate.f(Grisk,vv,function(p) log(p[-1]/p[1]),
                         check=Grisk,template=ed,what="risk ratio")
  out <- list(risk.iid=risk.iid,risk=out,difference=ed,ratio=rd,vcov=vv)
} else if (inherits(x,"phreg"))  {
  out  <- estimate(coef=1-Grisk,vcov=vv,labels=paste("risk",Alevels,sep=""))
  sout <- estimate(coef=Grisk,vcov=vv,labels=paste("risk",Alevels,sep=""))
  ed   <- estimate(coef=Grisk,vcov=vv,f=function(p) (1-p[-1])-(1-p[1]))
  ssd  <- estimate(coef=Grisk,vcov=vv,f=function(p) p[-1]-p[1])
  ## risk ratio needs risk=1-S > 0, survival ratio needs S > 0
  rd   <- safe.estimate.f(Grisk,vv,function(p) log((1-p[-1])/(1-p[1])),
                          check=1-Grisk,template=ed,what="risk ratio")
  srd  <- safe.estimate.f(Grisk,vv,function(p) log(p[-1]/p[1]),
                          check=Grisk,template=ssd,what="survival ratio")
  out <- list(risk.iid=risk.iid,survivalG=sout,risk=out,difference=ed,ratio=rd,
	    survival.ratio=srd, survival.difference=ssd,vcov=vv)
}

class(out) <- "survivalG"
attr(out,"levels") <- Alevels
return(out)
} ## }}}

safe.estimate.f <- function(Grisk,vv,f,check,template,what="ratio")
{# {{{
    eps <- 1e-10
    ok <- all(is.finite(check)) && all(check > eps) && all(is.finite(vv))
    res <- NULL
    if (ok) res <- tryCatch(estimate(coef=Grisk,vcov=vv,f=f),error=function(e) NULL)
    if (is.null(res) || !all(is.finite(res$coefmat[,1]))) {
        warning(what," not defined (risk/survival equal to 0 or 1), returning NA",call.=FALSE)
        res <- template
        res$coefmat[,] <- NA
        if (!is.null(res$coef)) res$coef[] <- NA
        if (!is.null(res$vcov)) res$vcov[] <- NA
    }
    res
} # }}}

##' @export
estimate.survivalG  <- function(x,...)
{
out <-estimate(coef=x$risk$coefmat[,1],IC=x$risk.iid*nrow(x$risk.iid),...)
return(out)
}

##' @export
print.survivalG <- function(x,...) {
  print(summary(x,...))
}

##' @export
summary.survivalG <- function(object,...) {
  res <- list(risk=object$risk,difference=object$difference,ratio=object$ratio,
	      survival.ratio=object$survival.ratio,survival.difference=object$survival.difference)
  class(res) <- "summary.survivalG"
  res
}

##' @export
print.summary.survivalG  <- function(x,...) { ## {{{ 
    cat("G-estimator :\n")
    print(x[["risk"]],...)
    cat("\n")

    cat("Average Treatment effect: difference (G-estimator) :\n")
    print(x$difference,...)
    cat("\n")

    cat("Average Treatment effect: ratio (G-estimator) :\n")
    cat("log-ratio: \n")
    print(x$ratio$coefmat,...)
    cat("ratio: \n")
    ## NA propagates through exp, drop=FALSE keeps matrix shape for one contrast
    ratio <- exp(x$ratio$coefmat[,c(1,3:4),drop=FALSE])
    print(ratio,...)
    cat("\n")

    if (!is.null(x$survival.difference)) {
    cat("Average Treatment effect:  survival-difference (G-estimator) :\n")
    print(x$survival.difference$coefmat,...)
    cat("\n")
    }

    if (!is.null(x$survival.ratio)) {
    cat("Average Treatment effect: 1-G (survival)-ratio (G-estimator) :\n")
    cat("log-ratio: \n")
    print(x$survival.ratio$coefmat,...)
    cat("ratio: \n")
    ratio <- exp(x$survival.ratio$coefmat[,c(1,3:4),drop=FALSE])
    print(ratio,...)
    cat("\n")
    }

} ## }}} 

##' @export
survivalGtime <- function(x,data,time=NULL,n=100,...)
{# {{{

if (is.null(time)) {
       rr <- range(x$cumhaz[,1])
       if (!is.null(n)) time <- seq(rr[1],rr[2],length=n) else time <- x$cumhaz[,1]
}

survivalGt <- risk <- difference <- ratio <- survival.ratio <- c()
usedtime <- c()

for (tt in time) {
  ## a failure at a single time point (e.g. iidBaseline out of range) skips that time
  Gt <- tryCatch(survivalG(x,data,time=tt,...),error=function(e) NULL)
  if (is.null(Gt)) next
  usedtime <- c(usedtime,tt)
  survivalGt <- rbind(survivalGt,cbind(tt,Gt$survivalG$coefmat))
  risk <- rbind(risk,cbind(tt,Gt$risk$coefmat))
  difference <- rbind(difference,cbind(tt,Gt$difference$coefmat))
  ratio <- rbind(ratio,cbind(tt,exp(Gt$ratio$coefmat)))
  if (!is.null(Gt$survival.ratio$coefmat))
  survival.ratio <- rbind(survival.ratio,cbind(tt,exp(Gt$survival.ratio$coefmat)))
}
  if (length(usedtime)==0) stop("survivalG failed at all time points\n")
  colnames(survivalGt)[1] <- "time"
  colnames(risk)[1] <- "time"
  colnames(difference)[1] <- "time"
  colnames(ratio)[1] <- "time"
  if (!is.null(survival.ratio))
  colnames(survival.ratio)[1] <- "time"
  strata <- strata(rownames(risk))
out <- list(time=usedtime,survivalG=survivalGt,risk=risk,difference=difference,
	    ratio=ratio,survival.ratio=survival.ratio,strata=strata)

class(out) <- "survivalGtime"
return(out)
} ## }}}

##' @export
plot.survivalGtime <- function(x,type=c("survival","risk","survival.ratio","difference","ratio"),
                               ylim=NULL,legend=NULL,...) {# {{{
  type <- type[1]

  ## to deal with fine-gray based things, that do not contain survival estimates
  if (type=="survival" && (is.null(x$survivalG) || ncol(x$survivalG)==1)) type <- "risk"

  mat <- switch(type,survival=x$survivalG,risk=x$risk,difference=x$difference,
                ratio=x$ratio,survival.ratio=x$survival.ratio)
  ylab <- switch(type,survival="Survival",risk="risk",difference="difference in risk",
                 ratio="ratio",survival.ratio="survival ratio")

  ## check that there is something to plot
  if (is.null(mat) || NROW(mat)==0 || ncol(mat)<5) {
    warning("Nothing to plot for type='",type,"'",call.=FALSE)
    return(invisible(NULL))
  }

  tt  <- mat[,1]; est <- mat[,2]; ci <- mat[,c(4,5),drop=FALSE]
  ## drop NA/NaN/Inf: separate selections for curve and confidence region
  okE <- is.finite(tt) & is.finite(est)
  okC <- is.finite(tt) & is.finite(ci[,1]) & is.finite(ci[,2])
  if (!any(okE)) {
    warning("All estimates are NA/NaN/Inf for type='",type,"', nothing to plot",call.=FALSE)
    return(invisible(NULL))
  }

  if (is.null(ylim)) ylim <- range(c(est[okE],ci[okC & okE,]),finite=TRUE)
  if (!all(is.finite(ylim)) || diff(ylim)==0) ylim <- ylim+c(-.5,.5)

  rn  <- rownames(mat); if (is.null(rn)) rn <- rep("1",nrow(mat))
  us  <- unique(rn)
  grp <- match(rn,us)
  cols <- seq_along(us); ltys <- cols

  plot(range(tt[okE]),ylim,type="n",xlab="time",ylab=ylab,...)
  for (k in seq_along(us)) {
    ie <- which(grp==k & okE)
    if (length(ie)>0) lines(tt[ie],est[ie],type="s",col=cols[k],lty=ltys[k])
    ic <- which(grp==k & okC)
    if (length(ic)>1) plotConfRegion(tt[ic],ci[ic,,drop=FALSE],col=cols[k])
  }

  if (is.null(legend)) legend("topleft",us,col=cols,lty=ltys)
  invisible(NULL)
}
# }}}

