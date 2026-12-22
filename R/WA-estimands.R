##' While-Alive Estimands for Recurrent Events
##'
##' Computes the "While-Alive" estimands for recurrent events in the presence of a 
##' terminal event (death). These estimands address the challenge of defining meaningful 
##' treatment effects when death prevents further observation of recurrent events.
##' 
##' The function estimates two primary quantities:
##' \enumerate{
##'   \item \strong{Ratio of Means}: \deqn{E(N(\min(D,t))) / E(\min(D,t))}
##'     The expected number of events up to time \eqn{t} (censored by death \eqn{D}) 
##'     divided by the expected time alive up to \eqn{t}.
##'   \item \strong{Mean of Events per Time Unit}: \deqn{E(N(\min(D,t)) / \min(D,t))}
##'     The expected rate of events per unit of time alive.
##' }
##' 
##' Estimation is based on Inverse Probability of Censoring Weighting (IPCW) to handle 
##' administrative censoring and death. The method can be augmented with covariates 
##' (double robust estimation) to improve efficiency and robustness.
##'
##' @param formula Formula with an \code{Event} object. The first covariate on the RHS 
##'   must be a factor representing the treatment group. Can include \code{cluster(id)}.
##' @param data Data frame containing all variables referenced in the formula.
##' @param time Time point \eqn{t} for estimation. If NULL, defaults to the maximum event time.
##' @param cens.code Numeric code for censoring (default 0).
##' @param cause Numeric code for the recurrent event of interest (default 1).
##' @param death.code Numeric code for the terminal event/death (default 2).
##' @param trans Power transformation for the mean of events per time-unit (default NULL, i.e., linear).
##' @param cens.formula Formula for the censoring model. Default is \code{~strata(treatment)}.
##' @param augmentR Formula for covariate augmentation in the randomization model 
##'   (e.g., \code{~age+sex}). Improves efficiency.
##' @param augmentC Formula for covariate augmentation in the censoring model. 
##'   Enables double robustness.
##' @param type Type of augmentation for the binomial regression call. Default is "I" 
##'   if \code{augmentC} is given, otherwise "II".
##' @param marks Optional marks for composite outcome situations (e.g., distinguishing 
##'   event types in a composite endpoint).
##' @param ... Additional arguments passed to \code{binregATE}.
##' @param cvfold Cross-fitting of the censoring augmentation: a number of folds (drawn
##'   over the subjects), or a vector with the fold of each row of \code{data}, constant
##'   within id. Default NULL, no cross-fitting.
##' @param min.risk No censoring augmentation when fewer than
##'   \code{min.risk} times the number of \code{augmentC} terms are at risk.
##' @return An object of class \code{"WA"} containing:
##'   \item{RAW}{List of raw estimates: RMST, mean number of events, ratio of means, 
##'     and their log-transformed versions with standard errors.}
##'   \item{ET}{List of estimated treatment effects: risk difference for the mean rate 
##'     (\code{riskDR}) and optionally the augmented version (\code{riskDRC}).}
##'   \item{time}{The time point used for estimation.}
##'   \item{cause, death.code, cens.code}{Codes used.}
##'   \item{augmentR, augmentC}{Formulas used for augmentation.}
##'   
##'   The object includes influence functions (IID) for all estimators, allowing for 
##'   further variance calculations or combination with other estimators.
##' @author Thomas Scheike
##' @references 
##' Ragni, A., Martinussen, T., & Scheike, T. H. (2023). Nonparametric estimation of the Patient Weighted While-Alive Estimand. arXiv preprint.
##' 
##' Mao, L. (2023). Nonparametric inference of general while-alive estimands for recurrent events. Biometrics, 79(3), 1749–1760.
##' 
##' Schmidli, H., Roger, J. H., & Akacha, M. (2023). Estimands for recurrent event endpoints in the presence of a terminal event. Statistics in Biopharmaceutical Research, 15(2), 238–248.
##' @examples
##' data(hfactioncpx12)
##' dtable(hfactioncpx12,~status)
##' dd <- WA_recurrent(Event(entry,time,status)~treatment+cluster(id),data=hfactioncpx12,
##'                    time=2,death.code=2)
##' summary(dd)
##' @export
WA_recurrent <- function(formula,data,time=NULL,cens.code=0,cause=1,death.code=2,
	 trans=NULL,cens.formula=NULL,augmentR=NULL,augmentC=NULL,type=NULL,marks=NULL,...,
	 cvfold=NULL,min.risk=getOption("min.risk",10))
{ ## {{{
  cl <- match.call() ## {{{
    m <- match.call(expand.dots = TRUE)[1:3]
    des <- proc_design(
        formula,
        data = data,
        specials = c("offset", "weights", "cluster","marks"),
        intercept = TRUE
    )
    Y <- des$y
    if (!inherits(Y, c("Event", "Surv"))) {
        stop("Expected a 'Surv' or 'Event'-object")
    }
    if (ncol(Y) == 2) {
        exit <- Y[, 1]
        entry <- rep(0, nrow(Y))
        status <- Y[, 2]
    } else {
        entry <- Y[, 1]
        exit <- Y[, 2]
        status <- Y[, 3]
    }
    X <- des$x
    des.weights <- des$weights
    des.offset  <- des$offset
    des.marks <- des$marks
    id      <- des$cluster
    if (ncol(X)==0) X <- matrix(nrow=0,ncol=0)

   ## sort by subject and time, so that rows of rrR, id__ and all iid's share one order
   ord <- seq_len(nrow(data))
   if (!is.null(id)) {
      ord <- order(id,exit)
      data <- data[ord,,drop=FALSE]; id <- id[ord]
      if (!is.null(marks)) marks <- marks[ord]
      if (!is.null(des.marks)) des.marks <- des.marks[ord]
   }

   call.id <- id
   conid <- construct_id(id, nrow(X), namesX = rownames(X))
   name.id <- conid$name.id; id <- conid$id; nid <- conid$nid
   orig.id <- id
   data$id__ <- id 
    if (is.null(des.offset)) {
        if (is.null(offset))
            offset <- rep(0, length(exit))
    } else offset <- des.offset
    if (is.null(des.weights)) {
        if (is.null(weights))
            weights <- rep(1, length(exit))
    } else weights <- des.weights
    if (!is.null(des.marks) & is.null(marks))  marks <- des.marks
  ## }}}

## use sorted id for all things  and here indentify last record of each subject
cid <- countID(data,"id__",sorted=TRUE)
rrR <- subset(data,cid$reverseCountid==1)

## first var on rhs of formula
vars <- all.vars(formula)
treat.name <- vars[4]
treatvar <- data[,treat.name]
if (!is.factor(treatvar)) stop(paste("treatment=",treat.name," must be coded as factor \n",sep="")); 
nlev <- nlevels(treatvar)
nlevs <- levels(treatvar)
ntreatvar <- as.numeric(treatvar) - 1
if (!is.null(augmentC) && nlev!=2) stop("augmentC requires exactly two treatment levels\n")
statusD <- rrR[, vars[3]] %in% death.code
rrR[["statusD__"]] <- statusD
treat.formula <- treat.model <- as.formula(paste(treat.name,"~+1",sep=""))
if (is.null(cens.formula)) cens.formula <- as.formula( paste("~strata(",treat.name,")",collapse=""))
formC <- as.formula( paste("Event(",vars[1],",",vars[2],",",vars[3],"%in%", cens.code,")~+cluster(id__)",collapse=""))
formD <- as.formula( paste("Event(",vars[2], ",statusD__)~-1+",treat.name,"+cluster(id__)",collapse=""))
form1 <- as.formula( paste("Event(",vars[2],",",vars[3],")~-1+",treat.name,"+cluster(id__)",collapse=""))

  ## drop id as cluster variable and use id__
formula <- drop.specials(formula,"cluster")
formula <- update(formula, .~.+cluster(id__))
## take out intercept, to get mean in treated/non-treated
formrec <- update(formula, reformulate(c(".", "-1")))

if (!is.null(augmentR)) {
   varsR <- c(attr(terms(augmentR), "term.labels"))
   form1X <- update(form1, reformulate(c(".", varsR)))
} else form1X <- form1

## ratio of means ## {{{
dd <- rmstIPCW(formD,data=rrR,cause=1,cens.code=0,cens.model=cens.formula,time=time, model="lin")
ddN <- recregIPCW(formrec,data=data,cause=cause,death.code=death.code,cens.code=cens.code, cens.model=cens.formula,times=time,model="lin",marks=marks)

treatdata <- list()
treatdata[[treat.name]] <- nlevs
treatdata <- as.data.frame(treatdata)

f <- function(p,logg=0) {
ddN$coef <- p[1:2]
dd$coef <- p[3:4]
prmst <- predict(dd,treatdata,se=0)
prec <- predict(ddN,treatdata,se=0)
out <- prec/prmst
if (logg==1) out <- log(out)
return(out)
}

cc <- c(ddN$coef,dd$coef)
cciid <- cbind(ddN$iid,dd$iid)
ratio.means  <- estimate(coef=cc,vcov=crossprod(cciid),f=f)
###			 f=function(p) (p[1:2]/p[3:4]))
ratio.means.log <- estimate(coef=cc,vcov=crossprod(cciid),f=function(p) log((p[1:2]/p[3:4])))
RAW <- list(iid=cciid,coef=cc,time=time,rmst=dd,meanN=ddN,ratio.means=ratio.means,ratio.means.log=ratio.means.log)
## }}}

data <- count_history(data,id="id__",lag=TRUE,types=cause,status=vars[3],marks=marks,multitype=TRUE)

nameCount <- paste("Count",cause[1],sep="")
formulaCount <- update.formula(formula,.~+1)
cform <- as.formula(paste("~",nameCount,"+cluster(id__)",sep=""))
formulaCount <- update.formula(formulaCount,cform)

## While-Alive mean of events per time-unit 
## with possible marks for death.codes 
if (any(cause %in% death.code)) {
	wd <- match(cause,death.code,nomatch=0)
	mark.codes <- death.code[wd]
} else mark.codes <- NULL
dataDmin <- evalTerminal(formulaCount,data=data,time=time,death.code=death.code, mark.codes=mark.codes,marks=marks)

### setting new response , Ratio of composite outcome
rrR[,"ratio__"] <- dataDmin[cid$reverseCountid==1,"ratio"]
if (!is.null(trans)) {
     rrR[,"ratio__"] <- rrR[,"ratio__"]^trans
}
Yr <- rrR[,"ratio__"]

if (is.null(type)) {
    if (is.null(augmentC)) type <- "II" else type <- "I"
}

outae <- binregATE(form1X,rrR,cause=death.code,time=time,treat.model=treat.formula,
   cens.code=cens.code,Ydirect=Yr,outcome="rmst",model="lin",cens.model=cens.formula,
   type=type[1],...) 
ET <- list(riskDR=outae)

##  Yipcw as it comes in data frame 
data[,"ratio__"] <- outae$Yipcw[match(data$id__,rrR$id__)]

if (!is.null(augmentC)) { ## {{{
nid <- nrow(rrR)

## propensity of the observed treatment, rows of rrR (= order of id__)
treat <- glm(treat.model, rrR, family="binomial")
p1 <- treat$fitted.values
wPA <- ifelse(as.numeric(rrR[,treat.name])==2, p1, 1-p1)

## folds for each row of data: given in cvfold (one label per row of the data,
## constant within id), or a number K gives K random folds over the subjects
cvf <- NULL
if (!is.null(cvfold)) {
   if (length(cvfold)==1) {
      fs <- sample(rep_len(seq_len(cvfold),nid))
      cvf <- fs[match(data$id__,rrR$id__)]
   } else {
      if (length(cvfold)!=length(ord) || anyNA(cvfold)) stop("cvfold must be a number of folds or give a fold for each row of data\n")
      cvf <- cvfold[ord]       ## same sorting as data
   }
}

augment <- numeric(2)
MGC <- matrix(0,nid,2)
for (a in 1:2) {
   inarm <- as.numeric(rrR[,treat.name])==a
   rows <- as.numeric(data[,treat.name])==a
   dc <- dynCensAug(formC,data[rows,],augmentC=augmentC,response="ratio__",
		    time=time,W=1/wPA[inarm],cvfold=cvf[rows],min.risk=min.risk)
   augment[a] <- dc$augmentW
   ## includes the contribution from estimating the censoring baseline
   MGC[inarm,a] <- dc$augmentW.iid
}

riskDRC <- outae$riskDR+augment/nid
iidDRC <- outae$riskDR.iid+MGC/nid
varDRC <- crossprod(iidDRC)
se.riskDRC <- diag(varDRC)^.5

riskDRC <- list(riskDRC=riskDRC,iid=iidDRC,var=varDRC,coef=riskDRC,se=se.riskDRC)
ET <- list(riskDRC=riskDRC,riskDR=outae)
} ## }}}

###### sort iid after name.id and put as rownames
if (!is.null(call.id)) {
	if (!is.null(ET$riskDRC)) ET$riskDRC$iid <- nameme(ET$riskDRC$iid,name.id)
	ET$riskDR$riskG.iid <- nameme(outae$riskG.iid,name.id)
	ET$riskDR$riskDR.iid <- nameme(outae$riskDR.iid,name.id)
	ET$riskDR$iid <- nameme(ET$riskDR$iid,name.id)
}

out <- list(time=time,id=id,call.id=call.id,name.id=name.id,nid=nid,
	    trans=trans,cause=cause,cens.code=cens.code,death.code=death.code,
	    RAW=RAW,ET=ET,augmentR=augmentR,augmentC=augmentC)
class(out) <- "WA"
return(out)
} ## }}}

##' While-Alive Regression for Recurrent Events
##'
##' Performs regression analysis for the "While-Alive" mean of events per time unit, 
##' defined as \eqn{Z(t) = N(\min(D,t)) / \min(D,t)}. This function models how covariates 
##' affect the rate of recurrent events per unit of time alive.
##' 
##' The estimation is based on IPCW (Inverse Probability of Censoring Weighting) and 
##' calls \code{binreg} after constructing the outcome variable. It supports double 
##' robust estimation if covariate augmentation is specified.
##'
##' @param formula Formula with regression design. The first covariate on the RHS must 
##'   be the treatment factor. Can include other covariates and \code{cluster(id)}.
##' @param data Data frame.
##' @param time Time point \eqn{t} for estimation.
##' @param cens.code Censoring code.
##' @param cause Event cause code.
##' @param death.code Death code.
##' @param marks Marks for composite outcomes.
##' @param trans Power transformation for the outcome (default 1).
##' @param ... Additional arguments passed to \code{binreg}.
##' @return An object of class \code{"binreg"} containing coefficient estimates, 
##'   standard errors, confidence intervals, and influence functions for the 
##'   regression of the event rate per time alive.
##' @author Thomas Scheike
##' @references 
##' Ragni, A., Martinussen, T., & Scheike, T. H. (2023). Nonparametric estimation of the Patient Weighted While-Alive Estimand. arXiv preprint.
##' @examples
##' data(hfactioncpx12)
##' hfactioncpx12$age <- rnorm(741)[hfactioncpx12$id] 
##' dtable(hfactioncpx12,~status)
##' ## exp-link regression 
##' dd <- WA_reg(Event(entry,time,status)~treatment+age+cluster(id),data=hfactioncpx12,
##'                     time=2,death.code=2)
##' summary(dd)
##' @export
WA_reg <- function(formula,data,time=NULL,cens.code=0,cause=1,death.code=2,marks=NULL,...,trans=1)
{ ## {{{
  cl <- match.call() ## {{{
    m <- match.call(expand.dots = TRUE)[1:3]
    des <- proc_design(
        formula,
        data = data,
        specials = c("offset", "weights", "cluster","marks"),
        intercept = TRUE
    )
    Y <- des$y
    if (!inherits(Y, c("Event", "Surv"))) {
        stop("Expected a 'Surv' or 'Event'-object")
    }
    if (ncol(Y) == 2) {
        exit <- Y[, 1]
        entry <- rep(0, nrow(Y))
        status <- Y[, 2]
    } else {
        entry <- Y[, 1]
        exit <- Y[, 2]
        status <- Y[, 3]
    }
    X <- des$x
    des.weights <- des$weights
    des.offset  <- des$offset
    des.marks <- des$marks
    id      <- des$cluster
    if (ncol(X)==0) X <- matrix(nrow=0,ncol=0)

   call.id <- id
   conid <- construct_id(id, nrow(X), namesX = rownames(X))
   name.id <- conid$name.id; id <- conid$id; nid <- conid$nid
   orig.id <- id
   data$id__ <- id 
    if (is.null(des.offset)) {
        if (is.null(offset))
            offset <- rep(0, length(exit))
    } else offset <- des.offset
    if (is.null(des.weights)) {
        if (is.null(weights))
            weights <- rep(1, length(exit))
    } else weights <- des.weights
    if (!is.null(des.marks) & is.null(marks))  marks <- des.marks
  ## }}}

    data$status__ <- status

## use sorted id for all things  and here indentify last record of each subject
cid <- countID(data,"id__",sorted=TRUE)
rrR <- subset(data,cid$reverseCountid==1)

data <- count_history(data,id="id__",lag=TRUE,types=cause,status="status__",marks=marks,multitype=TRUE)
nameCount <- paste("Count",cause[1],sep="")

formulaCount <- update.formula(formula,.~+1)
cform <- as.formula(paste("~",nameCount,"+cluster(id__)",sep=""))
formulaCount <- update.formula(formulaCount,cform)

## While-Alive mean of events per time-unit 
## with possible marks for death.codes 
if (any(cause %in% death.code)) {
	wd <- match(cause,death.code,nomatch=0)
	mark.codes <- death.code[wd]
} else mark.codes <- NULL

dataDmin <- evalTerminal(formulaCount,data=data,time=time,death.code=death.code, mark.codes=mark.codes,marks=marks)

### setting new response , Ratio of composite outcome
rrR[,"ratio__"] <- dataDmin[cid$reverseCountid==1,"ratio"]
if (!is.null(trans)) {
     rrR[,"ratio__"] <- rrR[,"ratio__"]^trans
}
Yr <- rrR[,"ratio__"]

outae <- binreg(formula,rrR,cause=death.code,time=time,cens.code=cens.code,
		Ydirect=Yr,outcome="rmst",...)

outae$outcome <- "while-alive-ratio"

return(outae)
} ## }}}

##' @export
print.WA  <- function(x,type="log",...) {# {{{
  print(summary(x),type=type,...)
}# }}}

##' @export
summary.WA <- function(object,type="p",augtype=NULL,...) {# {{{

rmst <- estimate(object$RAW$rmst)
rmst.test <- estimate(rmst,f=rbind(c(1,-1)))
rmst.log <- estimate(rmst,function(p) structure(log(p), grad=diag(1/p,nrow=length(p))))
rmst.test.log <- estimate(rmst.log,f=rbind(c(1,-1)))

meanNtD <- estimate(object$RAW$meanN)
meanNtD.test <- estimate(meanNtD,f=rbind(c(1,-1)))
meanNtD.log <- estimate(meanNtD,function(p) structure(log(p), grad=diag(1/p,nrow=length(p))))
meanNtD.test.log <- estimate(meanNtD.log,f=rbind(c(1,-1)))

eer <- estimate(object$RAW$ratio.means)
eedr <- estimate(eer,f=rbind(c(1,-1)))

if (is.null(augtype)) {
   augtype <- "riskDR"
   if (!is.null(object$ET$riskDRC)) augtype <- "riskDRC" 
}
if (augtype=="riskDR")
ee <- estimate(coef=object$ET$riskDR$riskDR,vcov=object$ET$riskDR$var.riskDR)
if (augtype=="riskDRC")
ee <- estimate(coef=object$ET$riskDRC$coef,vcov=object$ET$riskDRC$var)
eed <- estimate(ee,f=rbind(c(1,-1)))
eer.log <- object$RAW$ratio.means.log
eedr.log <- estimate(eer.log,f=rbind(c(1,-1)))
eelog <-  estimate(ee,function(p) structure(log(p), grad=diag(1/p,nrow=length(p))))
eedlog <- estimate(eelog,f=rbind(c(1,-1)))

res <- list(rmst=rmst,rmst.test=rmst.test,meanNtD=meanNtD,meanNtD.test=meanNtD.test,
            ratio=eer,test.ratio=eedr,meanpt=ee,test.meanpt=eed)
reslog <- list(rmst=rmst.log,rmst.test=rmst.test.log,
               meanNtD=meanNtD.log,meanNtD.test=meanNtD.test.log,
    ratio=eer.log,test.ratio=eedr.log,meanpt=eelog,test.meanpt=eedlog)
class(res) <- "summary.WA"
class(reslog) <- "summary.WA"
attr(res,"log") <- (type!="p")
attr(reslog,"log") <- (type!="p")

if (type=="p") return(res) else return(reslog)
}# }}}

##' @export
print.summary.WA <- function(x,...)
{# {{{

if (attr(x,"log")) 
cat(paste("While-Alive summaries, log-scale:",x$time,"\n\n"))
else
cat(paste("While-Alive summaries:",x$time,"\n\n"))

cat("RMST,  E(min(D,t)) \n")
print(x$rmst)
cat(" \n")
print(x$rmst.test)

cat("mean events, E(N(min(D,t))): \n")
print(x$meanNtD)
cat(" \n")
print(x$meanNtD.test)
cat("_______________________________________________________ \n")

cat("Ratio of means E(N(min(D,t)))/E(min(D,t)) \n")
print(x$ratio)
cat(" \n")
print(x$test.ratio)
cat("_______________________________________________________ \n")

cat("Mean of Events per time-unit E(N(min(D,t))/min(D,t)) \n")
print(x$meanpt)
cat(" \n")
print(x$test.meanpt)
} # }}}

evalTerminal <- function(formula,data=data,death.code=2,time=NULL,marks=NULL,mark.codes=NULL)
{# {{{
    cl <- match.call()# {{{
    m <- match.call(expand.dots = TRUE)[1:3]
    special <- c("strata", "cluster","offset")
    Terms <- terms(formula, special, data = data)
    m$formula <- Terms
    m[[1]] <- as.name("model.frame")
    m <- eval(m, parent.frame())
    Y <- model.extract(m, "response")
    if (!inherits(Y,"Event")) stop("Expected a 'Event'-object")
    if (ncol(Y)==2) {
        exit <- Y[,1]
        entry <- NULL ## rep(0,nrow(Y))
        status <- Y[,2]
    } else {
        entry <- Y[,1]
        exit <- Y[,2]
        status <- Y[,3]
    }
    id <- strata <- NULL
    if (!is.null(attributes(Terms)$specials$cluster)) {
        ts <- survival::untangle.specials(Terms, "cluster")
        pos.cluster <- ts$terms
        Terms  <- Terms[-ts$terms]
        id <- m[[ts$vars]]
    } else pos.cluster <- NULL
###    if (!is.null(stratapos <- attributes(Terms)$specials$strata)) {
###        ts <- survival::untangle.specials(Terms, "strata")
###        pos.strata <- ts$terms
###        Terms  <- Terms[-ts$terms]
###        strata <- m[[ts$vars]]
###        strata.name <- ts$vars
###    }  else { strata.name <- NULL; pos.strata <- NULL}
###    if (!is.null(offsetpos <- attributes(Terms)$specials$offset)) {
###        ts <- survival::untangle.specials(Terms, "offset")
###        Terms  <- Terms[-ts$terms]
###        offset <- m[[ts$vars]]
###    }
    X <- model.matrix(Terms, m)
    if (!is.null(intpos  <- attributes(Terms)$intercept))
        X <- X[,-intpos,drop=FALSE]
    if (ncol(X)==0) X <- matrix(nrow=0,ncol=0)
    ## }}}

   if (is.null(time)) time <- max(exit)+1

###   if (!is.null(id)) {
###	   call.id <- id
###        ids <- unique(id)
###        nid <- length(ids)
###        if (is.numeric(id))
###            id <-  fast.approx(ids,id)-1
###        else  {
###            id <- as.integer(factor(id,labels=seq(nid)))-1
###        }
###    } else { call.id <- id <- as.integer(seq_along(entry))-1;  nid <- nrow(X); }
###    ## orginal id coding into integers 1:...
###   id <- id+1

###   ## new id 1,2,.... and so on, referring to rows of data
   call.id <- id
   conid <- construct_id(id,length(exit))
   id <- conid$id+1; nid <- conid$nid; 

   call.marks <- marks
   if (is.null(marks)) marks <- rep(1,length(id))

###   dd <- data.frame(id=id)
###   dd <- countID(dd,sorted=TRUE)
###   ## new id 1,2,.... and so on, referring to rows of data
###   id <- dd$indexid+1

 ###
 indexD  <- which(exit <= time & (status %in% death.code))
 indexDM  <- which(exit <= time & (status %in% mark.codes))
 idD <- id[indexD]
 idDM <- id[indexDM]
 obsid <- MarkDid <- Dmintid <- rep(0,nid)
 Dmintid[idD] <- exit[indexD]
 MarkDid[idDM] <- marks[idDM]
 ### 
 indexA<- which(entry <= time & time <= exit)
 idA <- id[indexA]
 Dmintid[idA] <- time
 obsid[idA] <- 1
 Dmint <- Dmintid[id]
 obsid[idA] <- 1
 obsid[idD] <- 1
 ###
 XminDtid <- matrix(0,nid,ncol(X))
 colnames(XminDtid) <- colnames(X)
 XminDtid[idD,] <- X[indexD,]
 XminDtid[idA,]  <- X[indexA,]
 if (length(idDM)>0) XminDtid  <- XminDtid+MarkDid
 XminDt <- XminDtid[id,,drop=FALSE]
 ratio <- rep(0,length(exit))
 obs <- obsid[id]
 ratio[obs==1] <- XminDt[obs==1]/Dmint[obs==1]

 nX <- colnames(XminDt) <- paste(colnames(X),"minDt",sep="") 
 if (ncol(X)==1) nR <- "ratio" else nR <- paste(colnames(X),"ratio",sep="") 
 dd <- data.frame(cbind(XminDt,Dmint,id,call.id,obs,ratio))
 colnames(dd) <- c(nX,"minDt","nid","call.id","uncensored",nR)

 return(dd)
} # }}}

