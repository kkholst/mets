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
#' @param cumhaz Named list of cumulative hazards, one for each possible
#'   transition, with names "i->j" (see \code{\link{trans_names}}). Each is a
#'   two column matrix or data.frame: time and cumulative hazard.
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
#'   elements of \code{cumhaz}.
#' @param rrc Optional relative risks for censoring, vector of length n.
#' @param gap.time If TRUE the clock is reset at each transition.
#' @param max.jumps Maximum number of transitions per subject.
#' @param extend If TRUE shorter cumulative hazards (including \code{cens}) are
#'   extended linearly, with their average rate, to the longest time range. If
#'   FALSE follow-up stops where the shortest one ends.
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
#'                "2->1"=cbind(c(0,5110), c(0,102)),
#'                "2->3"=scalecumhaz(dr,1.5))
#' x <- rbinom(200, 1, 0.5)
#' d <- sim_msm(200, cumhaz, tmat, rr=cbind("1->3"=exp(0.5*x)))
#' head(d)
#' @export
sim_msm <- function(n,cumhaz,tmat,rr=NULL,rr.fun=NULL,start=1,cens=NULL,rrc=NULL,
                    gap.time=FALSE,max.jumps=100,extend=TRUE,
                    var.z=NULL,frailty.trans=NULL)
{# {{{
  K <- nrow(tmat)
  stopifnot(ncol(tmat)==K, all(diag(tmat)==0), all(tmat %in% c(0,1)))
  tn <- trans_names(tmat)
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

  ## add (0,0) and bring all cumulative hazards to a common time range
  cums <- cumhaz[tn]
  if (!is.null(cens)) cums <- c(cums,list(cens))
  cums <- lapply(cums,function(x) {
    x <- as.matrix(x)
    if (x[1,1]>0) rbind(0,x) else x
  })
  if (extend) cums <- extendCums(cums,NULL)
  ## follow-up ends where the shortest cumulative hazard ends
  tau <- min(sapply(cums,function(x) tail(x[,1],1)))

  ctime <- rep(tau,n)
  if (!is.null(cens)) {
    if (is.null(rrc)) rrc <- rep(1,n)
    ctime <- pmin(rchaz(cums[[length(tn)+1]],rrc)$time,tau)
  }
  cums <- setNames(cums[seq_along(tn)],tn)

  state <- rep(start,length.out=n)
  time <- rep(0,n)
  active <- which(rowSums(tmat)[state]>0)
  res <- list()
  jump <- 0

  while (length(active)>0 && jump<max.jumps) {
    jump <- jump+1
    next.active <- integer(0)
    ## all subjects currently in the same state are simulated together
    for (ids in split(active,state[active])) {
      from <- state[ids[1]]
      to <- which(tmat[from,]!=0)
      trn <- paste0(from,"->",to)
      r <- RR[ids,trn,drop=FALSE]
      if (!is.null(rr.fun))
        for (j in seq_along(to))
          r[,j] <- r[,j]*rr.fun(id=ids,from=from,to=to[j],time=time[ids])

      entry <- time[ids]
      if (gap.time) {
        sim <- rchazl(cums[trn],r,causes=to)
        stop.time <- entry+sim$time
      } else {
        sim <- rchazl(cums[trn],r,causes=to,entry=entry)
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
  attr(out,"cumhaz") <- cums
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
true_pstate <- function(cumhaz,tmat,times,start=1,ngrid=20000)
{# {{{
  K <- nrow(tmat)
  grid <- sort(unique(c(seq(0,max(times),length.out=ngrid),times)))
  ## same preparation of the cumulative hazards as in sim_msm
  cums <- lapply(cumhaz,function(x) {
    x <- as.matrix(x)
    if (x[1,1]>0) rbind(0,x) else x
  })
  cums <- setNames(extendCums(cums,NULL),names(cumhaz))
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
true_stay <- function(cumhaz,tmat,times,start=1,ngrid=20000)
{# {{{
  grid <- sort(unique(c(seq(0,max(times),length.out=ngrid),times)))
  p <- true_pstate(cumhaz,tmat,grid,start=start,ngrid=ngrid)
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
