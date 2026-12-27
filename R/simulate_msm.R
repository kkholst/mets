#' Names of the transitions in a multistate model
#'
#' @param tmat K x K matrix with tmat[i,j]=1 if the transition i -> j is possible
#'   and 0 otherwise.
#' @return Character vector of transition names "i->j", ordered row-wise.
#' @examples
#' trans_names(rbind(c(0,1,1), c(1,0,1), c(0,0,0)))
#' @export
trans_names <- function(tmat)
{# {{{
  w <- which(t(tmat)!=0, arr.ind=TRUE)   ## row-wise order
  paste0(w[,2],"->",w[,1])
}# }}}

## baseline cumulative hazards from phreg, one stratum per transition
phreg_cumhaz <- function(x,tn)
{# {{{
  if (inherits(x,"cifreg"))
    stop("cifreg gives subdistribution hazards; use phreg (cause specific)")
  base <- basecumhaz(x,only=1)
  lab <- sub("^[^=]*=","",x$strata.level)        ## "trans=1" -> "1"
  if (setequal(lab,tn)) k <- match(tn,lab)
  else if (setequal(lab,seq_along(tn))) k <- match(seq_along(tn),lab)
  else stop("strata must be the transitions: ",paste(tn,collapse=", "),
            " or 1,...,",length(tn))
  out <- lapply(base[k],function(A) A[!duplicated(A[,1],fromLast=TRUE),,drop=FALSE])
  setNames(out,tn)
}# }}}

## add (0,0) and bring cumulative hazards to a common time range; elements after
## the first ntrans (censoring) are never given a numeric extension rate
extend_hazards <- function(cums,extend,ntrans)
{# {{{
  cums <- lapply(cums,function(x) {
    x <- as.matrix(x)
    if (x[1,1]>0) rbind(0,x) else x
  })
  if (is.null(extend) || isFALSE(extend)) return(cums)
  if (is.numeric(extend)) {
    avg <- sapply(cums,function(x) x[nrow(x),2]/x[nrow(x),1])
    avg[seq_len(ntrans)] <- rep(extend,length.out=ntrans)
    extend <- avg
  }
  extendCums(cums,NULL,extend=extend)
}# }}}

#' Simulate from a general multistate model
#'
#' Simulates event histories from a multistate model with possible transitions
#' given by \code{tmat} and baseline cumulative transition hazards
#' \code{cumhaz}. The model may be reversible and may have several absorbing
#' states. Subjects are followed until absorption, censoring or the end of the
#' cumulative hazards.
#'
#' The hazard of transition i -> j for a subject is
#' \deqn{z \cdot rr_{ij} \cdot rr.fun(i,j,s) \cdot dA_{ij}(t)}
#' where z is an optional shared gamma frailty, \eqn{rr_{ij}} a subject specific
#' relative risk, s the time of entry into state i, and \eqn{A_{ij}} the
#' baseline cumulative hazard. With \code{gap.time=FALSE} t is time since start
#' (clock forward), with \code{gap.time=TRUE} t is time since entry into state i
#' (clock reset). Cumulative hazards are interpolated linearly between the given
#' time points.
#'
#' @param n Number of subjects.
#' @param cumhaz Either a named list of cumulative hazards, one for each
#'   possible transition, with names "i->j" (see \code{\link{trans_names}}),
#'   each a two column matrix or data.frame: time and cumulative hazard. Or a
#'   \code{phreg} object stratified on transition, with strata "i->j" or the
#'   numbers 1,...,p in the order of \code{\link{trans_names}}. Its baseline
#'   hazards are used; give covariate effects through \code{rr}.
#' @param tmat K x K matrix with tmat[i,j]=1 if the transition i -> j is
#'   possible. States with only zeros in their row are absorbing.
#' @param rr Optional n x p matrix of relative risks (positive numbers such as
#'   exp(x*beta), not coefficients) with column names "i->j". Transitions that
#'   are not given have relative risk 1.
#' @param rr.fun Optional function(id, from, to, time) returning relative risks
#'   for the subjects \code{id} entering state \code{from} at \code{time}
#'   (a vector), for the transition to \code{to}. Returns one value or one per
#'   subject. Used for history dependent effects.
#' @param start Initial state, a scalar or a vector of length n.
#' @param cens Optional cumulative censoring hazard, on the same form as the
#'   elements of \code{cumhaz}, or a list of them, one per censoring stratum.
#'   Each subject gets one censoring time, on the time since start, which
#'   applies to all transitions.
#' @param rrc Optional relative risks for censoring, vector of length n.
#' @param cens.time Optional fixed censoring time(s), a scalar or one per
#'   subject. With \code{cens} the earlier of the two is used.
#' @param cens.strata Optional censoring strata (0,1,...), vector of length n.
#' @param gap.time If TRUE the clock is reset at each transition.
#' @param max.jumps Maximum number of transitions per subject.
#' @param extend How hazards shorter than the longest one are treated. TRUE:
#'   extended linearly with their average rate. Numeric: extended with this
#'   rate (a scalar or one per transition), so 0 keeps them flat; \code{cens}
#'   is then extended with its average rate. FALSE or NULL: not extended, and
#'   follow-up stops where the shortest one ends.
#' @param strata Optional n x p matrix of strata (coded 0,1,...) with column
#'   names "i->j", for transitions where \code{cumhaz[["i->j"]]} is a list with
#'   one cumulative hazard per stratum.
#' @param var.z Optional variance of a shared gamma frailty with mean 1.
#' @param frailty.trans Transitions the frailty acts on, default all.
#'
#' @return data.frame with one row per sojourn: \code{id}, \code{start},
#'   \code{stop}, \code{from}, \code{to} and \code{status} (1 for a
#'   transition, 0 if censored, in which case \code{to} equals \code{from}).
#'   Attributes: \code{tmat}, \code{cumhaz} (as used) and \code{z} (frailties).
#' @seealso \code{\link{true_pstate}}, \code{\link{true_stay}}
#' @examples
#' library(mets)
#' data(CPH_HPN_CRBSI)
#' base1 <- CPH_HPN_CRBSI$crbsi
#' dr <- CPH_HPN_CRBSI$terminal
#' tmat <- rbind(c(0,1,1), c(1,0,1), c(0,0,0))
#' cumhaz <- list("1->2"=base1, "1->3"=dr,
#'                "2->1"=cbind(c(0,5110), c(0,25)),
#'                "2->3"=scalecumhaz(dr,1.5))
#' x <- rbinom(200, 1, 0.5)
#' d <- sim_msm(200, cumhaz, tmat, rr=cbind("1->3"=exp(0.5*x)))
#' head(d)
#' @export
sim_msm <- function(n,cumhaz,tmat,rr=NULL,rr.fun=NULL,start=1,cens=NULL,rrc=NULL,
                    gap.time=FALSE,max.jumps=100,extend=TRUE,
                    var.z=NULL,frailty.trans=NULL,strata=NULL,
                    cens.time=NULL,cens.strata=NULL)
{# {{{
  K <- nrow(tmat)
  stopifnot(ncol(tmat)==K, all(diag(tmat)==0), all(tmat %in% c(0,1)))
  tn <- trans_names(tmat)
  if (inherits(cumhaz,"phreg")) cumhaz <- phreg_cumhaz(cumhaz,tn)
  if (!is.list(cumhaz)) stop("cumhaz must be a phreg object or a list of hazards")
  if (!setequal(names(cumhaz),tn))
    stop("cumhaz must be a list with names: ",paste(tn,collapse=", "))

  ## relative risks, one column per transition
  RR <- matrix(1,n,length(tn),dimnames=list(NULL,tn))
  if (!is.null(rr)) {
    stopifnot(nrow(rr)==n, !is.null(colnames(rr)), colnames(rr) %in% tn)
    RR[,colnames(rr)] <- rr
  }

  ## shared gamma frailty
  z <- rep(1,n)
  if (!is.null(var.z)) {
    stopifnot(length(var.z)==1, var.z>0)
    if (is.null(frailty.trans)) frailty.trans <- tn
    stopifnot(frailty.trans %in% tn)
    z <- rgamma(n,shape=1/var.z,scale=var.z)
    RR[,frailty.trans] <- RR[,frailty.trans]*z
  }

  ## a transition with stratified baselines is given as a list of matrices
  haz <- lapply(cumhaz[tn],function(x) if (is.list(x) && !is.data.frame(x)) x else list(x))
  nst <- lengths(haz)
  ST <- matrix(0,n,length(tn),dimnames=list(NULL,tn))   ## strata coded 0,1,...
  if (!is.null(strata)) {
    stopifnot(nrow(strata)==n, !is.null(colnames(strata)), colnames(strata) %in% tn)
    ST[,colnames(strata)] <- strata
  }
  stopifnot(ST>=0, t(ST)<nst)
  first <- setNames(cumsum(c(0,nst))[seq_along(tn)],tn)  ## position in flat list

  ## add (0,0) and bring all cumulative hazards to a common time range
  cums <- unlist(haz,recursive=FALSE,use.names=FALSE)
  ## censoring hazard, a list of matrices if stratified
  chaz <- if (is.null(cens)) list()
          else if (is.list(cens) && !is.data.frame(cens)) cens else list(cens)
  cums <- c(cums,chaz)
  if (is.numeric(extend)) extend <- rep(rep(extend,length.out=length(tn)),nst)
  cums <- extend_hazards(cums,extend,sum(nst))
  ## follow-up ends where the shortest cumulative hazard ends
  tau <- min(sapply(cums,function(x) tail(x[,1],1)))

  ## one censoring time per subject, the same for all transitions
  ctime <- rep(tau,n)
  if (length(chaz)>0) {
    if (is.null(rrc)) rrc <- rep(1,n)
    if (is.null(cens.strata)) cens.strata <- rep(0,n)
    stopifnot(length(rrc)==n, length(cens.strata)==n, cens.strata>=0,
              cens.strata<length(chaz))
    for (k in unique(cens.strata)) {
      w <- which(cens.strata==k)
      ctime[w] <- pmin(rchaz(cums[[sum(nst)+k+1]],rrc[w])$time,tau)
    }
  }
  if (!is.null(cens.time)) {
    stopifnot(length(cens.time) %in% c(1,n), cens.time>0)
    ctime <- pmin(ctime,cens.time)
  }
  cums <- cums[seq_len(sum(nst))]

  state <- rep(start,length.out=n)
  time <- rep(0,n)
  active <- which(rowSums(tmat)[state]>0)
  res <- list()
  jump <- 0

  while (length(active)>0 && jump<max.jumps) {
    jump <- jump+1
    next.active <- integer(0)
    ## subjects in the same state and strata are simulated together
    key <- sapply(active,function(i) {
      trn <- paste0(state[i],"->",which(tmat[state[i],]!=0))
      paste(c(state[i],ST[i,trn]),collapse=" ")
    })
    for (ids in split(active,key)) {
      from <- state[ids[1]]
      to <- which(tmat[from,]!=0)
      trn <- paste0(from,"->",to)
      haz.g <- cums[first[trn]+ST[ids[1],trn]+1]
      r <- RR[ids,trn,drop=FALSE]
      if (!is.null(rr.fun))
        for (j in seq_along(to))
          r[,j] <- r[,j]*rr.fun(id=ids,from=from,to=to[j],time=time[ids])

      entry <- time[ids]
      if (gap.time) {
        sim <- rchazl(haz.g,r,causes=to)
        stop.time <- entry+sim$time
      } else {
        sim <- rchazl(haz.g,r,causes=to,entry=entry)
        stop.time <- sim$time
      }
      status <- sim$status
      late <- stop.time>=ctime[ids]
      status[late] <- 0
      stop.time[late] <- ctime[ids][late]

      res[[length(res)+1]] <- data.frame(id=ids, start=entry, stop=stop.time,
            from=from, to=ifelse(status==0,from,status), status=1*(status!=0))
      time[ids] <- stop.time
      state[ids[status!=0]] <- status[status!=0]
      ## continue if a jump happened into a non-absorbing state
      next.active <- c(next.active,ids[status!=0 & rowSums(tmat)[state[ids]]>0])
    }
    active <- next.active
  }
  if (length(active)>0)
    warning(length(active)," subjects truncated after max.jumps=",max.jumps," jumps")

  out <- do.call(rbind,res)
  out <- out[order(out$id,out$start),]
  rownames(out) <- NULL
  attr(out,"tmat") <- tmat
  attr(out,"cumhaz") <- setNames(lapply(seq_along(tn),function(k) {
    h <- cums[first[k]+seq_len(nst[k])]
    if (nst[k]==1) h[[1]] else h
  }),tn)
  attr(out,"z") <- z
  return(out)
}# }}}

#' True state occupation probabilities
#'
#' Computes P(state at t = k) by product integration of the cumulative
#' transition hazards. Valid for the Markov model (\code{gap.time=FALSE})
#' without relative risks or frailty. The cumulative hazards are extended as in
#' \code{\link{sim_msm}} with \code{extend=TRUE}.
#'
#' @inheritParams sim_msm
#' @param times Time points.
#' @param start Initial state (a single state).
#' @param ngrid Number of grid points for the product integral.
#' @return Matrix with one row per time and one column per state.
#' @export
true_pstate <- function(cumhaz,tmat,times,start=1,ngrid=20000,extend=TRUE)
{# {{{
  K <- nrow(tmat)
  grid <- sort(unique(c(seq(0,max(times),length.out=ngrid),times)))
  ## same preparation of the cumulative hazards as in sim_msm
  if (inherits(cumhaz,"phreg")) cumhaz <- phreg_cumhaz(cumhaz,trans_names(tmat))
  cums <- setNames(extend_hazards(cumhaz,extend,length(cumhaz)),names(cumhaz))
  dA <- sapply(cums,function(x) {
    diff(approx(x[,1],x[,2],grid,rule=2,ties="ordered")$y)
  })
  ft <- do.call(rbind,strsplit(names(cumhaz),"->"))
  ft <- cbind(as.numeric(ft[,1]),as.numeric(ft[,2]))
  p <- replace(numeric(K),start,1)
  out <- matrix(NA,length(times),K,dimnames=list(times,1:K))
  for (i in seq_along(grid)[-1]) {
    flow <- p[ft[,1]]*dA[i-1,]
    for (k in seq_along(flow)) {
      p[ft[k,1]] <- p[ft[k,1]]-flow[k]
      p[ft[k,2]] <- p[ft[k,2]]+flow[k]
    }
    m <- match(grid[i],times)
    if (!is.na(m)) out[m,] <- p
  }
  out
}# }}}

#' True expected time spent in each state
#'
#' Integrates the state occupation probabilities from 0 to t, giving the
#' restricted mean time spent in each state. Same assumptions as
#' \code{\link{true_pstate}}.
#'
#' @inheritParams true_pstate
#' @return Matrix with one row per time and one column per state; each row sums
#'   to its time.
#' @export
true_stay <- function(cumhaz,tmat,times,start=1,ngrid=20000,extend=TRUE)
{# {{{
  grid <- sort(unique(c(seq(0,max(times),length.out=ngrid),times)))
  p <- true_pstate(cumhaz,tmat,grid,start=start,ngrid=ngrid,extend=extend)
  p[1,] <- replace(numeric(nrow(tmat)),start,1)   ## P(0,0)
  ## trapezoidal rule
  area <- diff(grid)*(p[-1,,drop=FALSE]+p[-length(grid),,drop=FALSE])/2
  out <- rbind(0,apply(area,2,cumsum))[match(times,grid),,drop=FALSE]
  dimnames(out) <- list(times,1:nrow(tmat))
  out
}# }}}

#' Proportion of subjects in each state at given times
#'
#' Empirical state occupation probabilities for data from \code{\link{sim_msm}}
#' simulated without censoring (\code{cens=NULL}). With censored data use an
#' Aalen-Johansen estimator instead.
#'
#' @param d Output from \code{\link{sim_msm}}.
#' @param times Time points, within the follow-up range.
#' @param K Number of states.
#' @return Matrix with one row per time and one column per state.
#' @export
state_at <- function(d,times,K)
{# {{{
  last <- d[!duplicated(d$id,fromLast=TRUE),]
  out <- t(sapply(times,function(t) {
    now <- d$from[d$start<=t & d$stop>t]                    ## still in a state
    done <- last$to[last$stop<=t]                           ## path has ended
    prop.table(tabulate(c(now,done),K))
  }))
  dimnames(out) <- list(times,1:K)
  out
}# }}}

#' Simulate from a multistate model with a Cox model for each transition
#'
#' Each transition i -> j gets the baseline cumulative hazard of its
#' \code{phreg} model and the relative risk exp(Z beta) of that model;
#' \code{strata()} terms select the baseline. Histories are simulated with
#' \code{\link{sim_msm}}. The covariates can be
#' \itemize{
#'  \item drawn with replacement, as whole rows, from \code{data},
#'  \item given in \code{Z} (one row per subject, or one row used for all),
#'  \item both: drawn from \code{data}, after which the columns in \code{Z}
#'    replace the drawn values.
#' }
#'
#' @param coxs Named list of \code{phreg} models (cause specific hazards), one
#'   for each possible transition, with names "i->j". The models may use
#'   different covariates.
#' @param n Number of subjects. Can be left out if it follows from \code{Z} (more
#'   than one row) or from \code{data} with \code{draw=FALSE}.
#' @param tmat Transition matrix, see \code{\link{sim_msm}}.
#' @param data data.frame with one row per subject, holding covariates of the
#'   models.
#' @param Z Optional data.frame (or matrix with column names) of covariates,
#'   named as in \code{data}, with 1 or n rows. These are the variables of the
#'   model formulas, e.g. a factor itself and not its dummy variables.
#' @param rr Optional n x p matrix of extra relative risks with column names
#'   "i->j", multiplied onto exp(Z beta) of the models.
#' @param draw If FALSE the rows of \code{data} are used as they are.
#' @param cens Censoring: a \code{phreg} model of the censoring times (one row
#'   per subject in the fit, time since start), whose covariates are taken from
#'   \code{data} and \code{Z} like those of the transition models, or a
#'   cumulative hazard as in \code{\link{sim_msm}}.
#' @param rrc Optional extra relative risks for censoring.
#' @param extend Passed to \code{\link{sim_msm}}; the default 0 keeps estimated
#'   hazards flat after their last event.
#' @param ... Further arguments to \code{\link{sim_msm}}, e.g. \code{cens},
#'   \code{gap.time} or \code{var.z}.
#' @return As \code{\link{sim_msm}}, with the covariates used added to every
#'   row, and \code{orig.id} (row of \code{data}) when \code{data} is given.
#' @examples
#' library(mets)
#' data(CPH_HPN_CRBSI)
#' base1 <- CPH_HPN_CRBSI$crbsi
#' dr <- CPH_HPN_CRBSI$terminal
#'
#' ## 1. simulate a reversible illness-death model with known covariate effects
#' tmat <- rbind(c(0,1,1), c(1,0,1), c(0,0,0))
#' cumhaz <- list("1->2"=base1, "1->3"=dr,
#'                "2->1"=cbind(c(0,5110), c(0,25)),
#'                "2->3"=scalecumhaz(dr,1.5))
#' n <- 5000
#' x <- data.frame(id=1:n, z1=rbinom(n,1,0.5), z2=rnorm(n))
#' rr <- cbind("1->2"=exp(0.5*x$z1), "1->3"=exp(0.3*x$z2),
#'             "2->3"=exp(-0.4*x$z1+0.2*x$z2))
#' cens <- rbind(c(0,0), c(2000,0.5), c(5110,3))
#' d <- sim_msm(n, cumhaz, tmat, rr=rr, cens=cens)
#' d <- merge(d, x, by="id")
#'
#' ## 2. fit one Cox model for each transition i->j, on the sojourns in state i
#' tn <- trans_names(tmat)
#' coxs <- lapply(setNames(tn,tn), function(k) {
#'   ij <- as.numeric(strsplit(k,"->")[[1]])
#'   dk <- d[d$from==ij[1],]
#'   dk$status <- 1*(dk$status==1 & dk$to==ij[2])
#'   phreg(Event(start,stop,status)~z1+z2, data=dk)
#' })
#' ## estimates (z1,z2); true values: 1->2 (0.5,0), 1->3 (0,0.3),
#' ## 2->1 (0,0), 2->3 (-0.4,0.2)
#' lapply(coxs, coef)
#'
#' ## 3. simulate again from the fitted models, drawing covariates from x
#' d2 <- sim_msm_phreg(coxs, n, tmat, data=x[,c("z1","z2")], cens=cens)
#' head(d2)
#'
#' ## the two data sets should have similar state probabilities
#' times <- c(500,1000,3000)
#' f1 <- aalen_johansen(Event(start,stop,status)~trans(from,to)+cluster(id),
#'                      data=d, times=times)
#' f2 <- aalen_johansen(Event(start,stop,status)~trans(from,to)+cluster(id),
#'                      data=d2, times=times)
#' pstate_at(f1,times)$est
#' pstate_at(f2,times)$est
#'
#' ## Example A: covariates given in Z, no data. Everybody has z1=1, z2=0
#' dA <- sim_msm_phreg(coxs, n, tmat, Z=data.frame(z1=1, z2=0))
#' head(dA)
#' ## or one row per subject, then n follows from Z
#' Z <- data.frame(z1=rep(0:1, each=n/2), z2=rnorm(n))
#' dA2 <- sim_msm_phreg(coxs, tmat=tmat, Z=Z, cens=cens)
#' table(dA2$z1, dA2$status)
#'
#' ## Example B: z2 drawn from x, z1 set by Z, and an extra relative risk rr,
#' ## here a new treatment halving the hazard of 1->2 for the treated
#' treat <- rbinom(n, 1, 0.5)
#' rr <- cbind("1->2"=exp(log(0.5)*treat))
#' dB <- sim_msm_phreg(coxs, n, tmat, data=x[,c("z1","z2")],
#'                     Z=data.frame(z1=1), rr=rr)
#' dB$treat <- treat[dB$id]
#' ## proportion ever moving from 1 to 2, by treatment
#' ill <- tapply(dB$from==1 & dB$to==2, dB$id, any)
#' tapply(ill, treat, mean)
#'
#' ## Censoring from a Cox model, one row per subject: censored if the last
#' ## sojourn ends without a transition
#' last <- d[!duplicated(d$id,fromLast=TRUE),]
#' last$cens <- 1*(last$status==0)
#' cmod <- phreg(Event(stop,cens)~z1+z2, data=last)
#' dC <- sim_msm_phreg(coxs, n, tmat, data=x[,c("z1","z2")], cens=cmod)
#' ## and in addition everybody censored at time 2000 at the latest
#' dC2 <- sim_msm_phreg(coxs, n, tmat, data=x[,c("z1","z2")], cens=cmod,
#'                      cens.time=2000)
#' max(dC2$stop)
#' @export
sim_msm_phreg <- function(coxs,n=NULL,tmat,data=NULL,Z=NULL,rr=NULL,draw=TRUE,
                          extend=0,cens=NULL,rrc=NULL,...)
{# {{{
  tn <- trans_names(tmat)
  if (!setequal(names(coxs),tn))
    stop("coxs must be a list with names: ",paste(tn,collapse=", "))
  ## covariates used by each model (including strata variables)
  vars <- lapply(setNames(tn,tn),function(k) {
    cox <- coxs[[k]]
    if (!inherits(cox,"phreg") || inherits(cox,"cifreg"))
      stop("model ",k," must be a phreg object")
    all.vars(update(drop.specials(cox$formula,"cluster"),-1~.))
  })
  ## the censoring hazard may be given as a Cox model too
  if (inherits(cens,"phreg"))
    vars$cens <- all.vars(update(drop.specials(cens$formula,"cluster"),-1~.))
  used <- unique(unlist(vars,use.names=FALSE))

  if (!is.null(Z)) {
    Z <- as.data.frame(Z)
    unknown <- setdiff(names(Z),used)
    if (length(unknown)>0)
      stop("Z has variables that no model uses: ",paste(unknown,collapse=", "))
  }
  xid <- NULL
  if (!is.null(data)) {
    data <- as.data.frame(data)
    if (!draw) n <- nrow(data)
    if (is.null(n) && !is.null(Z) && nrow(Z)>1) n <- nrow(Z)
    if (is.null(n)) stop("give n")
    xid <- if (draw) sample(nrow(data),n,replace=TRUE) else seq_len(n)
  } else {
    if (is.null(n)) {
      if (is.null(Z)) stop("give n, Z or data")
      n <- nrow(Z)
    }
  }
  absent <- setdiff(used,c(names(data),names(Z)))
  if (length(absent)>0)
    stop("covariates missing in data and Z: ",paste(absent,collapse=", "))

  ## the covariates of the n subjects: drawn from data, then overwritten by Z
  D <- if (is.null(data)) data.frame(row.names=seq_len(n))
       else data[xid,intersect(used,names(data)),drop=FALSE]
  if (!is.null(Z)) {
    if (!(nrow(Z) %in% c(1,n))) stop("Z must have 1 or n=",n," rows")
    zid <- rep_len(seq_len(nrow(Z)),n)
    for (v in names(Z)) {
      val <- Z[[v]][zid]
      if (is.factor(data[[v]])) {                    ## keep the levels of data
        val <- factor(as.character(val),levels=levels(data[[v]]))
        if (anyNA(val)) stop("unknown level or NA in Z for ",v)
      }
      D[[v]] <- val
    }
  }
  if (anyNA(D)) stop("missing values in the covariates")
  if (!is.null(rr))
    stopifnot(is.matrix(rr), nrow(rr)==n, !is.null(colnames(rr)),
              colnames(rr) %in% tn, rr>=0)

  cumhaz <- list()
  RR <- strata <- matrix(0,n,length(tn),dimnames=list(NULL,tn))
  for (k in tn) {
    cox <- coxs[[k]]
    if (length(vars[[k]])>0) {
      des <- readPhreg(cox,D[,vars[[k]],drop=FALSE],data=FALSE)
      X <- as.matrix(des$X)
      st <- des$strata
    } else {
      X <- matrix(0,n,0)
      st <- NULL
    }
    if (nrow(X)!=n || anyNA(X))
      stop("model ",k,": covariate values not known to the model (factor level?)")
    RR[,k] <- if (ncol(X)>0) exp(X %*% cox$coef) else 1
    if (!is.null(st)) strata[,k] <- st
    base <- basecumhaz(cox,only=1)
    cumhaz[[k]] <- lapply(seq_len(max(1,cox$nstrata)),function(s) {
      A <- base[[s]]
      if (is.null(A)) return(cbind(c(0,1),c(0,0)))     ## stratum without events
      A[!duplicated(A[,1],fromLast=TRUE),,drop=FALSE]
    })
  }

  if (!is.null(rr)) RR[,colnames(rr)] <- RR[,colnames(rr)]*rr

  ## relative risk, strata and baselines of a censoring model
  cens.strata <- NULL
  if (inherits(cens,"phreg")) {
    rrx <- rep(1,n)
    if (length(vars$cens)>0) {
      des <- readPhreg(cens,D[,vars$cens,drop=FALSE],data=FALSE)
      X <- as.matrix(des$X)
      if (nrow(X)!=n || anyNA(X))
        stop("censoring model: covariate values not known to the model")
      if (ncol(X)>0) rrx <- c(exp(X %*% cens$coef))
      cens.strata <- des$strata
    }
    rrc <- if (is.null(rrc)) rrx else rrx*rrc
    base <- basecumhaz(cens,only=1)
    cens <- lapply(seq_len(max(1,cens$nstrata)),function(s) {
      A <- base[[s]]
      if (is.null(A)) return(cbind(c(0,1),c(0,0)))
      A[!duplicated(A[,1],fromLast=TRUE),,drop=FALSE]
    })
  }
  out <- sim_msm(n,cumhaz,tmat,rr=RR,strata=strata,extend=extend,
                 cens=cens,rrc=rrc,cens.strata=cens.strata,...)
  att <- attributes(out)[c("tmat","cumhaz","z")]
  if (!is.null(xid)) D$orig.id <- xid
  if (ncol(D)>0) out <- cbind(out,D[out$id,,drop=FALSE])
  rownames(out) <- NULL
  attributes(out)[names(att)] <- att
  return(out)
}# }}}
