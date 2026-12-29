##' Regression for data frames with dutility call
##'
##' Fits one model for each combination of response, predictor and group.
##' The fits are in the list \code{reg} and their summaries in the list
##' \code{summary}, both named by model. The data is not stored in the calls of
##' the fits, so \code{update} can not be used on them.
##' Groups can be given with \code{by()}, either as a term on the right hand
##' side or after |, as in \code{y~x|by(sex)} or \code{y~x+by(sex,age>50)}. A
##' model is then fitted for each combination of the values, and other terms
##' after | keep their meaning.
##'
##' @param data data frame
##' @param y formula, or names of response variables (wildcards such as "*.width" allowed)
##' @param x names of (or one-sided formula with) predictors, overrides those in y
##' @param z names of (or one-sided formula with) the variables otherwise given after |
##' @param x.oneatatime x's one at a time
##' @param x.base.names covariates included in all models
##' @param z.arg what is Z, c("clever","base","group","condition"), clever decides based on type of Z, base means that Z is used as fixed baseline covariates for all X, group means the analyses is done based on groups of Z, and condition means that Z specifies a condition on the data
##' @param fun. function, lm is default
##' @param summary. summary to use
##' @param regex regex
##' @param convert convert
##' @param doSummary doSummary or not
##' @param special special's
##' @param equal to do pairwise stuff
##' @param test development argument
##' @param on.error "stop" (default), or "warn" to skip models that fail and continue with the rest
##' @param ... Additional arguments for fun
##' @author Klaus K. Holst, Thomas Scheike
##' @return object of class dreg with elements reg and summary
##' @examples
##' data(iris)
##' dat <- iris
##' drename(dat) <- ~.
##' set.seed(1)
##' dat$time <- runif(nrow(dat))
##' dat$status <- rbinom(nrow(dat),1,0.5)
##' dat$id <- rep(1:50,3)
##'
##' ## one lm for each combination of response and predictor
##' mm <- dreg(dat, "*.length"~"*.width")
##' mm
##' coef(mm)
##'
##' ## names of variables instead of a formula
##' mm <- dreg(dat, "*.length", x="*.width", z="species")
##'
##' ## groups: by(), a factor after |, or z.arg="group"
##' mm <- dreg(dat, sepal.length~"*.width"|by(species))
##' mm <- dreg(dat, sepal.length~"*.width"|species)
##' mm <- dreg(dat, sepal.length~"*.width"|species+status, z.arg="group")
##'
##' ## by() also takes numeric variables and expressions
##' mm <- dreg(dat, sepal.length~"*.width"+by(status,sepal.width>3))
##'
##' ## condition: use only part of the data, also combined with by()
##' mm <- dreg(dat, sepal.length~"*.width"|I(sepal.width>3))
##' mm <- dreg(dat, sepal.length~"*.width"|by(species)+I(status==1))
##'
##' ## covariates included in all models
##' mm <- dreg(dat, sepal.length~"*.width"|petal.length)
##' mm <- dreg(dat, sepal.length~"*.width", x.base.names="petal.length")
##'
##' ## all predictors in the same model
##' mm <- dreg(dat, sepal.length~"*.width", x.oneatatime=FALSE)
##'
##' ## other regression functions, extra arguments are passed on
##' mm <- dreg(dat, status~"*.width", fun.=glm, family=binomial)
##' mm <- dreg(dat, Surv(time,status)~"*.width"|cluster(id)+by(species), fun.=phreg)
##' summary(mm)
##'
##' ## use the fitted models
##' fit <- mm$reg[[1]]
##' estimate(fit)
##'
##' if (interactive()) {
##'   ff <- function(formula,data,...) {
##'     ss <- survfit(formula,data,...)
##'     kmplot(ss,...)
##'     return(ss)
##'   }
##'   par(mfrow=c(1,3))
##'   mm <- dreg(dat, Surv(time,status)~by(species)+I(sepal.width>3), fun.=ff)
##' }
##'
##' @export
dreg <- function(data,y,x=NULL,z=NULL,x.oneatatime=TRUE,
         x.base.names=NULL,z.arg=c("clever","base","group","condition"),
         fun.=lm,summary.=summary,regex=FALSE,convert=NULL,doSummary=TRUE,
         special=NULL,equal=TRUE,test=1,...,on.error=c("stop","warn")) {# {{{
### z.arg=clever,  if z is logical then condition
###                if z is factor  then group variable
###                if z is numeric then baseline covariate
### ... further arguments to fun

  z.arg <- match.arg(z.arg)
  on.error <- match.arg(on.error)
  data <- as.data.frame(data)
  rows.total <- nrow(data)
  if (is.null(summary.)) doSummary <- FALSE

  ## variables in conditions and model formulas are looked up in the data and
  ## then where the formula was written, never among the local variables here
  env <- if (inherits(y,"formula")) environment(y) else parent.frame()

  ## formulas are evaluated where they were written
  form.env <- new.env(parent=env)
  form.env$cluster <- cluster
  form.env$strata <- strata

  ## names of variables given as character vector or one-sided formula
  varnames <- function(v) {
    res <- procform(v,data=data,regex=regex)
    unique(c(res$response,res$predictor))
  }

  zz <- filter.expression <- byf <- gvars <- NULL
  if (inherits(y,"formula")) {
    ## by(...) terms define groups: take them out before the formula is parsed
    byargs <- list()
    strip.by <- function(e) {
      if (!is.call(e)) return(e)
      if (identical(e[[1]],as.name("by"))) {
        byargs <<- c(byargs,as.list(e)[-1])
        return(NULL)
      }
      if (length(e)==3 && (identical(e[[1]],as.name("+")) || identical(e[[1]],as.name("|")))) {
        a <- strip.by(e[[2]])
        b <- strip.by(e[[3]])
        if (is.null(a)) return(b)
        if (is.null(b)) return(a)
        e[[2]] <- a
        e[[3]] <- b
      }
      e
    }
    stripped <- strip.by(y[[length(y)]])
    if (length(byargs)>0) {
      if (is.null(stripped)) stop("dreg: no predictors found")
      y[[length(y)]] <- stripped
      bynames <- vapply(byargs,function(a) paste(deparse(a),collapse=""),"")
      given <- names(byargs)
      if (!is.null(given)) bynames[given!=""] <- given[given!=""]
      byf <- lapply(byargs,function(a) if (is.character(a)) data[[a]] else eval(a,data,form.env))
      bynames <- gsub("\"","",bynames)
      if (any(lengths(byf)!=nrow(data))) stop("dreg: by() variables must have one value per row of data")
      byf <- setNames(as.data.frame(byf,col.names=seq_along(byf)),bynames)
    }
    yxzf <- procform(y,data=data,do.filter=FALSE,regex=regex)
    responses <- yxzf$response
    predictors <- yxzf$predictor
    znames <- if (length(yxzf$filter)>0) yxzf$filter[[1]]
    if (identical(znames,"1")) znames <- NULL
    if (length(znames)>0) {
      zz <- model.frame(reformulate(znames,env=form.env),data=data,na.action=na.pass)
      filter.expression <- yxzf$filter.expression
      ## take the condition as written: procform strips blanks, also inside strings
      rhs <- y[[length(y)]]
      if (is.call(rhs) && identical(rhs[[1]],as.name("|")))
        filter.expression <- as.expression(list(rhs[[3]]))
    }
  } else {
    responses <- varnames(y)
    predictors <- znames <- NULL
  }
  if (!is.null(x)) predictors <- varnames(x)
  if (!is.null(z)) {
    znames <- varnames(z)
    zz <- model.frame(reformulate(znames,env=form.env),data=data,na.action=na.pass)
    filter.expression <- parse(text=paste(znames,collapse="&"))
  }
  ## remove blank, to able to use also 	+1 on right hand side
  predictors <- predictors[predictors!=""]

  if (!is.null(zz) && z.arg=="clever") {
    if (ncol(zz)==1 && is.logical(zz[[1]])) z.arg <- "condition"
    else if (ncol(zz)==1 && is.factor(zz[[1]])) z.arg <- "group"
    else z.arg <- "base"
  }
  if (is.null(zz) && z.arg!="clever") z.arg <- "clever" ## nothing to use

  basen <- x.base.names
  if (z.arg=="base") basen <- unique(c(znames,basen))
  predictors <- setdiff(predictors,x.base.names)
  if (length(predictors)==0) stop("dreg: no predictors found")

  if (z.arg=="condition") {
    keep <- eval(filter.expression[[1]],data,env)
    data <- data[which(keep), , drop=FALSE]
    if (!is.null(byf)) byf <- byf[which(keep), , drop=FALSE]
  }

  ## one data set for each group
  groups <- list(list(data=data,label=NULL))
  if (z.arg=="group" || !is.null(byf)) {
    gvars <- zz
    if (!is.null(byf)) gvars <- if (z.arg=="group") cbind(byf,zz) else byf
    group <- interaction(gvars,drop=TRUE)
    groups <- lapply(levels(group), function(g) {
      keep <- if (isTRUE(equal)) group==g else group!=g
      ## with by() the labels also name the variables, e.g. sex=f
      if (!is.null(byf)) {
        i <- which(group==g)[1]
        label <- paste(names(gvars),vapply(gvars,function(v) as.character(v[i]),""),
                       sep="=",collapse=", ")
      } else label <- g
      list(data=data[which(keep), , drop=FALSE],
           label=if (isTRUE(equal)) label else paste("not",label))
    })
  }

  xsets <- if (x.oneatatime) lapply(predictors,c,basen) else list(c(predictors,basen))

  fun.name <- substitute(fun.)
  if (!is.name(fun.name) && !(is.call(fun.name) && identical(fun.name[[1]],as.name("::"))))
    fun.name <- as.name("fun.")
  call.short <- function(form)
    as.call(list(fun.name,formula=form,data=as.name("dreg.data")))

  res <- sum <- list()
  failed <- character()
  if (test==1) {
    for (gr in groups) for (yn in responses) for (xn in xsets) {
      basel <- paste(xn,collapse="+")
      nn <- paste(yn,"~",basel)
      if (!is.null(gr$label)) nn <- paste(nn,"|",gr$label)
      fit <- tryCatch({
        form <- as.formula(paste(yn,"~",basel),env=form.env)
        if (!is.null(special)) form <- timereg::timereg.formula(form,special=special)
        val <- do.call(fun.,c(list(formula=form),list(data=gr$data),list(...)))
        ## short call without the data; must be a call for predict etc. to work
        if (is.list(val)) val$call <- call.short(form)
        sval <- if (doSummary) summary.(val)
        list(val=val,sval=sval)
      }, error=function(e) {
        msg <- paste0("dreg: model '",nn,"' failed: ",conditionMessage(e))
        if (on.error=="stop") stop(msg,call.=FALSE)
        warning(msg,call.=FALSE)
        failed <<- c(failed,nn)
        NULL
      })
      if (is.null(fit)) next
      res[nn] <- list(fit$val)
      if (doSummary) sum[nn] <- list(fit$sval)
    }
  }

  ## what was done, shown by print and summary
  info <- list(fun=paste(deparse(fun.name),collapse=""),
               responses=responses, predictors=predictors, covariates=basen,
               together=!x.oneatatime,
               condition=if (z.arg=="condition") paste(deparse(filter.expression[[1]]),collapse=""),
               rows=nrow(data), rows.total=rows.total,
               group.vars=if (!is.null(gvars)) names(gvars),
               groups=if (!is.null(gvars))
                 setNames(vapply(groups,function(g) nrow(g$data),1L),
                          vapply(groups,function(g) g$label,"")),
               models=length(res), failed=failed)

  res <- list(reg=res,summary=if (!is.null(summary.)) sum,info=info)
  class(res) <- "dreg"
  return(res)
}# }}}

##' Coefficients from all models fitted by dreg
##'
##' One row per model and coefficient, with Wald confidence limits and
##' p-values (normal approximation) based on coef and vcov of each fit.
##' @param object dreg object
##' @param level confidence level
##' @param ... not used
##' @export
coef.dreg <- function(object,level=0.95,...) {# {{{
  q <- qnorm(1-(1-level)/2)
  res <- lapply(names(object$reg), function(nn) {
    fit <- object$reg[[nn]]
    est <- stats::coef(fit)
    if (length(est)==0) return(NULL)
    if (is.matrix(est)) stop("coef.dreg: matrix-valued coefficients not supported")
    V <- as.matrix(stats::vcov(fit))
    ## coef may hold NA (aliased terms) that vcov leaves out
    se <- rep(NA_real_,length(est))
    ok <- !is.na(est)
    if (nrow(V)==length(est)) se <- sqrt(diag(V)) else se[ok] <- sqrt(diag(V))
    term <- names(est)
    if (is.null(term)) term <- rownames(V)
    if (is.null(term)) term <- paste0("b",seq_along(est))
    data.frame(model=nn,term=term,estimate=unname(est),std.error=unname(se),
               lower=unname(est-q*se),upper=unname(est+q*se),
               p.value=unname(2*pnorm(-abs(est/se))))
  })
  do.call(rbind,res)
}# }}}

## lines describing what dreg did
dreg.header <- function(x) {
  i <- x$info
  if (is.null(i)) return(invisible())
  show <- function(label,value)
    cat(strwrap(paste(value,collapse=", "),initial=formatC(label,width=-28),
                exdent=28),sep="\n")
  cat("dreg: ",i$models," model",if (i$models!=1) "s"," fitted with ",i$fun,"\n",sep="")
  show("Responses:",i$responses)
  show(if (i$together) "Predictors (all together):" else "Predictors (one at a time):",i$predictors)
  if (length(i$covariates)>0) show("In all models:",i$covariates)
  if (!is.null(i$condition)) show("Condition:",i$condition)
  show("Rows used:",paste(i$rows,"of",i$rows.total))
  if (!is.null(i$groups)) {
    show("Grouped by:",i$group.vars)
    show("Groups (rows):",paste0(names(i$groups)," (",i$groups,")"))
  }
  if (length(i$failed)>0) show("Failed:",i$failed)
  cat("\n")
}

##' @export
print.dreg <- function(x,sep="-",...) {# {{{
    dreg.header(x)
    sep <- paste(rep(sep,50,sep=""),collapse="")
    sep <-  paste(sep,"\n")
    nn <-  names(x$reg)
    for (i in seq_along(x$reg)) {
        cat(paste("Model=",nn[i],"\n"))
            print(x$reg[[i]],...)
        cat(sep)
    }

}# }}}

##' @export
summary.dreg <- function(object,sep="-",...) {# {{{
    x <- object
    dreg.header(x)
    sep <- paste(rep(sep,50,sep=""),collapse="")
    sep <-  paste(sep,"\n")
###    cat(sep)
###    if (inherits(x$lm, c("lm"))) {
###        print(x$lm)
###        if (!is.null(x$summary)) print(x$summary)
###        return(invisible(x))
###    }
    ## fall back to the fits when no summaries were computed
    out <- if (length(x$summary)>0) x$summary else x$reg
    nn <-  names(out)
    for (i in seq_along(out)) {
        cat(paste("Model=",nn[i],"\n"))
        print(out[[i]],...)
        cat(sep)
    }
    invisible(object)
}# }}}
