# vim: foldmethod=marker foldlevel=0 foldlevelstart=0
# aalen-johansen.R : Aalen-Johansen estimator for multistate models with robust (clustered) variance
# C++ code is in src/aalen-johansen.cpp

# {{{ Aalen-Johansen  (zo to open one fold, zR to open all)

#' @importFrom stats qnorm terms model.frame complete.cases na.pass setNames rexp runif rgamma coef vcov
#' @importFrom graphics plot lines polygon legend par
#' @importFrom grDevices rgb col2rgb hcl.colors rainbow
#' @importFrom utils tail
NULL

#' @noRd
.aj_cols <- function(n) if (getRversion() >= "3.6.0") grDevices::hcl.colors(n, "Set 2") else grDevices::rainbow(n)

# {{{1 simulate_illness_death
#' Simulate illness-death data in counting-process form
#'
#' Three states H (healthy), I (ill), D (dead) with transitions H->I, H->D and I->D with
#' exponential hazards, independent uniform censoring, and optional cluster-shared gamma
#' frailty (which makes the process non-Markov and the subjects within a cluster dependent).
#'
#' @param n number of subjects.
#' @param csize subjects per cluster.
#' @param rates hazards (H->I, H->D, I->D).
#' @param cens range of the uniform censoring distribution.
#' @param theta variance of the gamma frailty (0 = no frailty).
#' @param seed optional random seed.
#' @return a data.frame with one row per subject-interval and columns
#'   \code{id, cluster, from, to, tstart, tstop, status} (\code{status = 1}: transition
#'   \code{from -> to} at \code{tstop}; \code{0}: censored).
#' @examples
#' d <- simulate_illness_death(200, seed = 1)
#' head(d)
#' @export
simulate_illness_death <- function(n = 400, csize = 2, rates = c(0.10, 0.05, 0.15),
                                   cens = c(5, 25), theta = 0, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  cluster <- rep(seq_len(ceiling(n / csize)), each = csize)[seq_len(n)]
  z <- if (theta > 0) rgamma(max(cluster), 1 / theta, scale = theta)[cluster] else rep(1, n)
  t1 <- rexp(n, rates[1] * z); t2 <- rexp(n, rates[2] * z); t3 <- rexp(n, rates[3] * z)
  C <- runif(n, cens[1], cens[2])
  first <- pmin(t1, t2); ill <- t1 < t2
  A <- data.frame(id = 1:n, cluster = cluster, from = "H", to = ifelse(first <= C, ifelse(ill, "I", "D"), "H"),
                  tstart = 0, tstop = pmin(first, C), status = as.integer(first <= C))
  tt <- t1 + t3; has <- ill & first <= C
  B <- data.frame(id = which(has), cluster = cluster[has], from = "I", to = ifelse(tt <= C, "D", "I")[has],
                  tstart = t1[has], tstop = pmin(tt, C)[has], status = as.integer(tt <= C)[has])
  d <- rbind(A, B)
  d$from <- factor(d$from, levels = c("H", "I", "D")); d$to <- factor(d$to, levels = c("H", "I", "D"))
  d[order(d$id, d$tstart), ]
}
# }}}1

# {{{1 MSEvent
#' Multistate event response
#'
#' Combines the counting-process data of a multistate model into one object: each row is an
#' interval \code{(start, stop]} spent in state \code{from}, ended either by a transition to
#' \code{to} (\code{status = 1}) or by censoring (\code{status = 0}).
#'
#' @param start,stop interval limits (\code{stop > start}).
#' @param status 1 = transition at \code{stop}, 0 = censored.
#' @param from state occupied during the interval.
#' @param to state entered at \code{stop} (ignored when \code{status = 0}).
#' @param states optional vector giving the state names and their order (the first state is
#'   the default initial state). For a factor \code{from} its levels are used.
#' @return an object of class \code{MSEvent}.
#' @examples
#' d <- simulate_illness_death(50, seed = 1)
#' y <- MSEvent(d$tstart, d$tstop, d$status, d$from, d$to)
#' head(y)
#' ms_events(y)
#' @export
MSEvent <- function(start, stop, status, from, to = NULL, states = NULL) {
  n <- length(stop)
  if (length(start) == 1L) start <- rep(start, n)
  stopifnot(length(start) == n, length(status) == n, length(from) == n)
  status <- as.integer(as.logical(status))
  fromv <- as.vector(from)
  tov   <- if (is.null(to)) fromv else as.vector(to)
  cens  <- status == 0L | is.na(tov)
  tov[cens] <- fromv[cens]
  if (is.null(states))
    states <- if (is.factor(from)) levels(from)
              else sort(unique(c(as.character(fromv), as.character(tov))))
  f  <- match(as.character(fromv), states)
  tt <- match(as.character(tov),   states)
  if (anyNA(f) || anyNA(tt)) stop("from/to contain values not in 'states'")
  if (any(stop <= start, na.rm = TRUE)) warning("rows with stop <= start")
  if (any(status == 1L & f == tt, na.rm = TRUE))
    warning("transitions with from == to are ignored by the estimator")
  structure(cbind(start = as.numeric(start), stop = as.numeric(stop),
                  status = status, from = f, to = tt),
            states = states, class = "MSEvent")
}
#' @export
`[.MSEvent` <- function(x, i, j, drop = FALSE) {
  st <- attr(x, "states"); y <- unclass(x); attr(y, "states") <- NULL
  if (missing(j)) structure(y[i, , drop = FALSE], states = st, class = "MSEvent")
  else y[i, j, drop = drop]
}
#' @export
length.MSEvent <- function(x) nrow(unclass(x))
#' @export
dim.MSEvent    <- function(x) dim(unclass(x))
#' @export
is.na.MSEvent  <- function(x) as.vector(rowSums(is.na(unclass(x))) > 0)
#' @export
format.MSEvent <- function(x, ...) {
  st <- attr(x, "states"); y <- unclass(x)
  ev <- ifelse(y[, "status"] == 1, paste0(st[y[, "from"]], "->", st[y[, "to"]]), paste0(st[y[, "from"]], "+"))
  paste0("(", format(y[, "start"]), ",", format(y[, "stop"]), "] ", ev)
}
#' @export
as.character.MSEvent <- function(x, ...) format(x, ...)
#' @export
print.MSEvent <- function(x, ...) { print(format(x), quote = FALSE, ...); invisible(x) }
#' @export
as.data.frame.MSEvent <- function(x, row.names = NULL, optional = FALSE, ...) {
  value <- list(x)
  if (!optional) names(value) <- paste(deparse(substitute(x)), collapse = "")
  structure(value, row.names = .set_row_names(nrow(unclass(x))), class = "data.frame")
}
#' State names of an MSEvent
#' @param x an \code{MSEvent}.
#' @export
ms_states <- function(x) attr(x, "states")
#' Observed transition counts
#' @param x an \code{MSEvent}.
#' @return matrix of counts, rows = from, columns = to.
#' @export
ms_events <- function(x) {
  y <- unclass(x); S <- length(ms_states(x)); e <- y[, "status"] == 1
  tab <- table(factor(y[e, "from"], 1:S), factor(y[e, "to"], 1:S))
  matrix(as.integer(tab), S, S, dimnames = list(from = ms_states(x), to = ms_states(x)))
}
# }}}1

# {{{1 trans
#' Transition special for formulas
#'
#' Used on the right-hand side of \code{Event(start, stop, status) ~ trans(from, to)}.
#' @param from,to state before and after the interval (\code{to} may be NA when censored).
#' @param states optional state names/order (default: levels of \code{from}, otherwise sorted).
#' @return an object of class \code{trans}.
#' @export
trans <- function(from, to, states = NULL) {
  f <- as.character(from); t <- as.character(to)
  if (is.null(states))
    states <- if (is.factor(from)) levels(from) else sort(unique(c(f, t[!is.na(t)])))
  structure(cbind(from = f, to = t), states = states, class = "trans")
}
#' @export
`[.trans` <- function(x, i, j, drop = FALSE) {
  st <- attr(x, "states"); y <- unclass(x); attr(y, "states") <- NULL
  if (missing(j)) structure(y[i, , drop = FALSE], states = st, class = "trans") else y[i, j, drop = drop]
}
#' @export
length.trans <- function(x) nrow(unclass(x))
#' @export
dim.trans    <- function(x) dim(unclass(x))
#' @export
is.na.trans  <- function(x) is.na(unclass(x)[, "from"])
#' @export
as.data.frame.trans <- function(x, row.names = NULL, optional = FALSE, ...) {
  value <- list(x)
  if (!optional) names(value) <- paste(deparse(substitute(x)), collapse = "")
  structure(value, row.names = .set_row_names(nrow(unclass(x))), class = "data.frame")
}
# }}}1

# {{{1 internal helpers
#' @noRd
ms_prepare <- function(x, cluster) {
  y <- unclass(x); S <- length(ms_states(x))
  from <- as.integer(y[, "from"]) - 1L; to <- as.integer(y[, "to"]) - 1L
  cl <- as.integer(factor(cluster)) - 1L
  list(cl = cl, from = from, to = to, tstart = y[, "start"], tstop = y[, "stop"],
       status = as.integer(y[, "status"] == 1 & from != to),
       S = S, C = max(cl) + 1L, states = ms_states(x), labels = levels(factor(cluster)))
}
#' @noRd
resolve_cluster <- function(id, cluster, data, n) {
  get <- function(x, what) {
    if (is.null(x)) return(NULL)
    if (is.character(x) && length(x) == 1L && !is.null(data)) {
      if (!x %in% names(data)) stop(what, " '", x, "' not found in data")
      x <- data[[x]]
    }
    if (length(x) != n) stop(what, " must have length ", n)
    if (anyNA(x)) stop(what, " contains missing values")
    x
  }
  id <- get(id, "id"); cluster <- get(cluster, "cluster")
  if (!is.null(id) && !is.null(cluster) &&
      any(tapply(as.character(cluster), id, function(z) length(unique(z))) > 1))
    warning("some ids belong to several clusters; variance is computed by cluster")
  list(by = if (!is.null(cluster)) cluster else if (!is.null(id)) id else seq_len(n), id = id, cluster = cluster)
}
#' @noRd
.aj_default_times <- function(tmax, tau) {
  H <- if (is.finite(tau)) tau else tmax
  tt <- pretty(c(0, H), n = 5)                    # round times, e.g. 5, 10, 15, 20
  tt <- tt[tt > 0 & tt <= H]
  if (is.finite(tau) && !(tau %in% tt)) tt <- c(tt, tau)
  unique(tt)
}
#' @noRd
.aj_names <- function(states, times, prefix) {
  g <- expand.grid(state = states, time = times, stringsAsFactors = FALSE)
  paste0(prefix, "[", g$state, "]@", format(g$time, trim = TRUE))
}
# }}}1

# {{{1 .aj_grid: influences, estimates and joint covariance at chosen times
#' @noRd
.aj_grid <- function(pp, q0, times, keep.influence = FALSE) {
  S <- pp$S; C <- pp$C; Tn <- length(times); st <- pp$states
  r <- aj_ifl_cpp(pp$cl, pp$from, pp$to, pp$tstart, pp$tstop, pp$status, S, C, q0, as.numeric(times))
  Ifl <- cbind(matrix(r$IP, C, S * Tn), matrix(r$IR, C, S * Tn))      # columns: P(time-major), T(time-major)
  nmP <- .aj_names(st, times, "P"); nmT <- .aj_names(st, times, "T")
  colnames(Ifl) <- c(nmP, nmT); rownames(Ifl) <- pp$labels
  V <- crossprod(Ifl)                                                 # sum over clusters of xi xi'
  est <- c(as.vector(t(r$P)), as.vector(t(r$T))); names(est) <- c(nmP, nmT)
  se <- sqrt(pmax(diag(V), 0))
  mk <- function(v) matrix(v, Tn, S, byrow = TRUE, dimnames = list(times, st))
  list(times = times, est = est, vcov = V,
       P = mk(est[nmP]), rmst = mk(est[nmT]), se_P = mk(se[nmP]), se_rmst = mk(se[nmT]),
       influence = if (keep.influence) Ifl else NULL)
}
# }}}1

# {{{1 aj_fit
#' Aalen-Johansen estimator with robust standard errors (MSEvent interface)
#'
#' Estimates the state occupation probabilities \eqn{P(0,t)=Q(0)\prod(I+d\hat A)} and the
#' expected time spent in each state, \eqn{\int_0^\tau P(0,t)dt}, for a multistate model whose
#' possible transitions are read off the data. Variances are robust (clustered infinitesimal
#' jackknife): the influence function of every cluster is summed, squared and added over
#' clusters. This does not use the Markov assumption in the variance.
#'
#' The point estimate costs \eqn{O(n\log n)}. The covariance at the \code{times} grid costs
#' \eqn{O(n S + m S^3)} per time point (linear in the number of rows \eqn{n}; \eqn{m} = number of
#' transition times). With \code{cov = "all"} the covariance is also computed at every
#' transition time, by the method chosen in \code{method}. \code{"linear"} factorises the
#' influence functions through the inverse of the product integral and costs
#' \eqn{O((n + m) S^3)}, plus \eqn{O(C S^2)} for every restart (made when a factor is singular
#' or the inverse gets large; \eqn{C} = number of clusters). \code{"forward"} (forward recursion) propagates all
#' cluster influences at every transition time, \eqn{O(C m S^2)}. The two are algebraically
#' identical and differ only by rounding.
#'
#' @param y an \code{\link{MSEvent}}.
#' @param id,cluster vectors (or column names in \code{data}) identifying subjects and
#'   clusters. The variance sums influences within \code{cluster} if given, otherwise within
#'   \code{id}; without either each row is its own cluster.
#' @param data data used when \code{id}/\code{cluster} are column names.
#' @param init initial distribution \eqn{Q(0)} (default: everybody in the first state).
#'   It is treated as known.
#' @param tau right limit; transition times after \code{tau} are dropped from the output.
#' @param times times at which \eqn{P(0,t)} and the expected time in state up to \eqn{t} are
#'   reported with joint covariance. Default: round times from \code{pretty()} up to \code{tau} (or the
#'   largest transition time).
#' @param cov \code{"all"} (default): the joint robust covariance at \code{times}, and in addition the
#'   estimates and robust standard errors of \eqn{P(0,t)} and of the expected time in state at
#'   \emph{every} transition time, kept in the fit; \code{"grid"}: only the joint covariance at
#'   \code{times} (the all-times results are then computed once, when first needed, by
#'   \code{pstate_at}, \code{rmst_at} or \code{plot}); \code{"none"}: estimates only.
#' @param full with \code{cov = "all"}: also keep the full \eqn{S \times S} covariance matrices at every
#'   transition time (\code{cov}, \code{cov.rmst}, \code{cov.pstate.rmst}); default \code{FALSE}, since
#'   they need memory of order \eqn{3 S^2 m} (\eqn{m} = number of transition times).
#' @param method used when \code{cov = "all"}: \code{"linear"} (default), \code{"forward"} (forward
#'   recursion, probabilities only, quadratic in the number of rows), or
#'   \code{"both"}, which computes the two and compares them (\code{cov.diff}).
#' @param max_inverse for the linear method: restart the product when an entry of the inverse
#'   exceeds this value in absolute value.
#' @param influence keep the cluster influence matrix (clusters x quantities) in the fit?
#' @param rmst deprecated: times added to \code{times} (the expected time in state is always
#'   computed at \code{times}).
#' @return an object of class \code{aalen_johansen} with elements \code{time}, \code{pstate}
#'   (P(0,t) at the transition times), \code{nrisk}, \code{nevent}, \code{grid} (estimates,
#'   standard errors and the joint covariance at \code{times}), \code{transitions},
#'   \code{counts}, and, with \code{cov="all"}, at every transition time (matrices, rows = transition
#'   times, columns = states): \code{se} (standard errors of \code{pstate}), \code{rmst} (expected time
#'   in each state up to that time) and \code{se.rmst}; also \code{cov.method} and \code{restarts}
#'   (linear method). With \code{full = TRUE} also the \eqn{S \times S \times m} covariance arrays
#'   \code{cov} (probabilities), \code{cov.rmst} (expected times) and \code{cov.pstate.rmst} (rows:
#'   probabilities, columns: expected times). With \code{method="both"}, \code{se} (and \code{cov}) are
#'   from the linear method and the fit also has \code{se.forward}, (with \code{full}) \code{cov.forward}
#'   and \code{cov.diff} (largest difference relative to the largest entry). The forward method gives
#'   only probabilities (no \code{rmst}); results for expected time in state are then computed when
#'   first needed.
#' @seealso \code{\link{aalen_johansen}}, \code{\link{summary.aalen_johansen}},
#'   \code{\link{pstate_at}}, \code{\link{rmst_at}}, \code{\link{aj_lincomb}}
#' @examples
#' d <- simulate_illness_death(300, seed = 1)
#' y <- MSEvent(d$tstart, d$tstop, d$status, d$from, d$to)
#' fit <- aj_fit(y, cluster = d$cluster, times = c(5, 10, 20))
#' fit
#' fit$grid$P        # P(0,t) at the chosen times
#' fit$grid$se_P     # robust standard errors
#' fit$grid$rmst     # expected time in each state up to t
#' fa <- aj_fit(y, cluster = d$cluster)               # default: also all transition times
#' head(cbind(time = fa$time, fa$pstate, se = fa$se))  # P(0,t) and robust se at every transition time
#' head(fa$se.rmst)                                     # se of the expected time in state
#' ff <- aj_fit(y, cluster = d$cluster, full = TRUE)    # also the covariances at every time
#' dim(ff$cov)
#' fb <- aj_fit(y, cluster = d$cluster, method = "both")
#' fb$cov.diff       # rounding only
#' @export
aj_fit <- function(y, id = NULL, cluster = NULL, data = NULL, init = NULL, tau = Inf,
                   times = NULL, cov = c("all", "grid", "none"), influence = FALSE, rmst = NULL,
                   method = c("linear", "forward", "both"), max_inverse = 100, full = FALSE) {
  stopifnot(inherits(y, "MSEvent"))
  cov <- match.arg(cov)
  method <- match.arg(method)
  if (!is.null(rmst)) {                       # deprecated alias: both quantities live on the same grid
    message("'rmst' is deprecated: expected time in state is reported at 'times' (use rmst_at())")
    times <- sort(unique(c(if (is.null(times)) numeric(0) else times, rmst)))
  }
  n  <- length(y)
  cl <- resolve_cluster(id, cluster, data, n)
  if (is.null(cl$id) && is.null(cl$cluster) && cov != "none")
    message("no id/cluster given: each row is treated as its own cluster")
  pp <- ms_prepare(y, cluster = cl$by)
  S <- pp$S; st <- pp$states
  q0 <- numeric(S)
  if (is.null(init)) q0[1] <- 1
  else q0 <- if (!is.null(names(init))) as.numeric(init[st]) else as.numeric(init)
  stopifnot(length(q0) == S, !anyNA(q0), abs(sum(q0) - 1) < 1e-8)

  out <- aj_est_cpp(pp$from, pp$to, pp$tstart, pp$tstop, pp$status, S, q0)
  tmax <- max(out$time)
  keep <- out$time <= tau
  out$time <- out$time[keep]
  out$pstate <- out$pstate[keep, , drop = FALSE]; out$nrisk <- out$nrisk[keep, , drop = FALSE]
  out$nevent <- out$nevent[, , keep, drop = FALSE]
  colnames(out$pstate) <- colnames(out$nrisk) <- st
  dimnames(out$nevent) <- list(from = st, to = st, NULL)

  if (cov != "none") {
    if (is.null(times)) times <- .aj_default_times(tmax, tau)
    times <- sort(unique(as.numeric(times)))
    if (is.finite(tau) && any(times > tau)) { warning("times beyond tau removed"); times <- times[times <= tau] }
    out$grid <- .aj_grid(pp, q0, times, influence)
  }
  if (cov == "all") {
    args <- list(pp$cl, pp$from, pp$to, pp$tstart, pp$tstop, pp$status, S, pp$C, q0)
    tidy <- function(cv) { cv <- cv[, , keep, drop = FALSE]; dimnames(cv) <- list(st, st, NULL); cv }
    vm <- function(v) { v <- v[keep, , drop = FALSE]; dimnames(v) <- list(NULL, st); v }
    se_of <- function(cv) {                    # square roots of the diagonals, K x S
      K <- dim(cv)[3]
      matrix(sqrt(pmax(t(matrix(cv, S * S, K)[seq(1, S * S, by = S + 1), , drop = FALSE]), 0)),
             K, S, dimnames = list(NULL, st))
    }
    if (method != "forward") {
      lin <- do.call(aj_cov_lin_cpp, c(args, list(max_inverse, full || method == "both")))
      out$restarts <- lin$restarts
      out$rmst <- vm(lin$stay)
      out$se <- sqrt(pmax(vm(lin$var_prob), 0)); out$se.rmst <- sqrt(pmax(vm(lin$var_stay), 0))
      out$.all <- list(time = out$time, P = out$pstate, stay = out$rmst,
                       vP = vm(lin$var_prob), vS = vm(lin$var_stay), vC = vm(lin$var_cross))
      if (full) {
        out$cov <- tidy(lin$cov); out$cov.rmst <- tidy(lin$cov_stay)
        out$cov.pstate.rmst <- tidy(lin$cov_prob_stay)
      }
    }
    if (method != "linear") {
      cvq <- tidy(do.call(aj_cov_all_cpp, args))
      if (method == "forward") {
        out$se <- se_of(cvq)
        if (full) out$cov <- cvq
      } else {
        out$se.forward <- se_of(cvq)
        out$cov.diff <- max(abs(tidy(lin$cov) - cvq)) / max(abs(cvq), .Machine$double.xmin)
        if (full) out$cov.forward <- cvq
      }
    }
    out$cov.method <- method
  }
  out$q0 <- setNames(q0, st); out$states <- st
  out$counts <- ms_events(y); out$transitions <- out$counts > 0
  out$tau <- tau; out$n.rows <- n; out$n.clusters <- pp$C
  out$cluster.by <- if (!is.null(cl$cluster)) "cluster" else if (!is.null(cl$id)) "id" else "row"
  out$.pp <- pp
  out$.cache <- new.env()                  # filled lazily by .aj_all()
  class(out) <- "aalen_johansen"
  out
}
# }}}1

# {{{1 generics and formula interface
#' Aalen-Johansen estimator
#'
#' Generic with methods for an \code{\link{MSEvent}} and for a formula
#' \code{Event(start, stop, status) ~ trans(from, to) + strata(g) + cluster(id)}.
#' @param x an \code{MSEvent} or a formula.
#' @param ... passed on to \code{\link{aj_fit}}.
#' @return \code{aalen_johansen} object (or \code{aalen_johansen_strata} with \code{strata()}).
#' @examples
#' d <- simulate_illness_death(300, seed = 1)
#' fit <- aalen_johansen(Event(tstart, tstop, status) ~ trans(from, to) + cluster(cluster), data = d)
#' summary(fit)
#' fs <- aalen_johansen(Event(tstart, tstop, status) ~ trans(from, to) +
#'                      strata(from) + cluster(cluster), data = d)
#' @export
aalen_johansen <- function(x, ...) UseMethod("aalen_johansen")
#' @export
aalen_johansen.MSEvent <- function(x, ...) aj_fit(x, ...)

#' Read an Aalen-Johansen formula
#'
#' Reads \code{Event(start, stop, status) ~ trans(from, to) + strata(.) + cluster(.)}.
#' With \code{reader = "builtin"} (default) this is done with \code{terms(specials=)} and
#' \code{model.frame}, the same pattern as \code{phreg}; \code{trans}, \code{strata} and
#' \code{cluster} are then defined locally. \code{Event} is taken from the user's environment
#' (\pkg{timereg}/\pkg{mets}) if available, otherwise a plain 3-column version is used.
#' Any status different from the censoring code (default 0) is a transition \code{from -> to}.
#' With \code{reader = "proc_design"} the formula is read with mets' internal \code{proc_design}.
#' @param formula,data as usual.
#' @param id optional id vector or column name.
#' @param reader \code{"builtin"} or \code{"proc_design"}.
#' @return list with the \code{MSEvent} (\code{y}), \code{strata}, \code{cluster}, \code{id}.
#' @noRd
aj_design <- function(formula, data, id = NULL, reader = c("builtin", "proc_design")) {
  reader <- match.arg(reader)
  if (reader == "proc_design") {
    des <- proc_design(formula, data = data, specials = c("cluster", "strata", "trans"), intercept = FALSE)
    Y <- des$y
    if (!inherits(Y, c("Event", "Surv"))) stop("Expected a 'Surv' or 'Event'-object")
    Yu <- unclass(Y)
    if (ncol(Yu) == 2) { entry <- rep(0, nrow(Yu)); exit <- Yu[, 1]; stat <- Yu[, 2] }
    else { entry <- Yu[, 1]; exit <- Yu[, 2]; stat <- Yu[, 3] }
    tr <- des$trans
    if (is.null(tr)) {                                  # evaluate the trans() term directly
      tt <- terms(formula, specials = "trans", data = data)
      idx <- attr(tt, "specials")$trans
      if (is.null(idx)) stop("add a trans(from, to) term to the formula")
      tr <- eval(attr(tt, "variables")[[idx + 1L]], data, environment(formula))
    }
    cc <- attr(Y, "cens.code"); if (is.null(cc)) cc <- 0
    r <- cbind(entry, exit, stat); strat <- des$strata; clust <- des$cluster
  } else {
    env <- new.env(parent = environment(formula))
    env$cluster <- function(x) x
    env$strata <- function(..., sep = ", ") {
      a <- list(...)
      if (length(a) == 1L) droplevels(as.factor(a[[1]])) else droplevels(interaction(a, sep = sep))
    }
    env$trans <- trans
    if (!exists("Event", envir = environment(formula), mode = "function"))
      env$Event <- function(start, stop, status)
        cbind(start = as.numeric(start), stop = as.numeric(stop), status = as.numeric(status))
    environment(formula) <- env
    tt <- terms(formula, specials = c("strata", "cluster", "trans"), data = data)
    mf <- model.frame(tt, data = data, na.action = na.pass)
    sp <- attr(tt, "specials")
    for (k in names(sp)) if (length(sp[[k]]) > 1L) stop("use a single ", k, "() term")
    pick <- function(k) if (is.null(sp[[k]])) NULL else mf[[sp[[k]]]]
    tr <- pick("trans"); strat <- pick("strata"); clust <- pick("cluster")
    if (is.null(tr)) stop("add a trans(from, to) term to the formula")
    resp <- mf[[1L]]
    cc <- attr(resp, "cens.code"); if (is.null(cc)) cc <- 0
    r <- unclass(resp); attr(r, "cens.code") <- NULL
    if (!is.matrix(r) || ncol(r) != 3L) stop("left-hand side must be Event(start, stop, status)")
  }
  trm <- unclass(tr); n <- nrow(r)
  if (is.character(id) && length(id) == 1L) id <- data[[id]]
  if (!is.null(id) && length(id) != n) stop("id must have length ", n)
  status <- as.integer(r[, 3] != cc)
  ok <- stats::complete.cases(r) & !is.na(trm[, "from"]) & !(status == 1 & is.na(trm[, "to"]))
  if (!is.null(strat)) ok <- ok & !is.na(strat)
  if (!is.null(clust)) ok <- ok & !is.na(clust)
  if (!all(ok)) message(sum(!ok), " rows with missing values removed")
  sub <- function(v) if (is.null(v)) NULL else v[ok]
  y <- MSEvent(r[ok, 1], r[ok, 2], status[ok], from = trm[ok, "from"], to = trm[ok, "to"],
               states = attr(tr, "states"))
  list(y = y, strata = sub(strat), cluster = sub(clust), id = sub(id))
}

#' @rdname aalen_johansen
#' @param data data frame for the formula.
#' @param id optional subject id (vector or column name).
#' @param reader how the formula is read: \code{"builtin"} (default) or \code{"proc_design"}
#'   (mets' reader; not tested together with the \code{trans} special).
#' @export
aalen_johansen.formula <- function(x, data, id = NULL, reader = c("builtin", "proc_design"), ...) {
  d <- aj_design(x, data, id, match.arg(reader))
  sub2 <- function(v, ix) if (is.null(v)) NULL else v[ix]
  fit_one <- function(ix) aj_fit(d$y[ix, ], id = sub2(d$id, ix), cluster = sub2(d$cluster, ix), ...)
  if (is.null(d$strata)) { out <- fit_one(seq_len(length(d$y))); out$call <- match.call(); return(out) }
  st <- droplevels(as.factor(d$strata))
  fits <- lapply(levels(st), function(l) fit_one(which(st == l)))
  names(fits) <- levels(st)
  structure(list(fits = fits, strata = levels(st), call = match.call()), class = "aalen_johansen_strata")
}
# }}}1

# {{{1 print, coef, vcov
#' @export
print.aalen_johansen <- function(x, ...) {
  cat("Aalen-Johansen estimate,", length(x$states), "states,", length(x$time), "transition times\n")
  cat(x$n.rows, "rows,", x$n.clusters, "clusters (robust variance by", x$cluster.by, ")\n")
  cat("Observed transitions (counts; from rows, to columns):\n"); print(x$counts)
  cat("Start distribution:", paste(names(x$q0), signif(x$q0, 3), sep = "=", collapse = ", "), "\n")
  if (!is.null(x$grid)) cat("Robust covariance available at times:", format(x$grid$times, trim = TRUE),
                            "\n  use summary(fit), pstate_at(), rmst_at(), vcov(fit), aj_lincomb(fit, a)\n")
  invisible(x)
}

#' Estimates and joint covariance for linear combinations and the delta method
#'
#' \code{coef} returns all estimates on the \code{times} grid: \code{P[state]@t}, the state
#' occupation probability \eqn{P_{0,\ell}(t)}, and \code{T[state]@t}, the expected time in the
#' state up to \eqn{t}. \code{vcov} returns their joint robust covariance
#' \eqn{\sum_c \hat\xi_c\hat\xi_c^\top}, including covariances between probabilities and
#' stays and between different times, so that any (smooth) function can be handled by the
#' delta theorem.
#'
#' @param object an \code{aalen_johansen} fit.
#' @param ... unused.
#' @examples
#' d <- simulate_illness_death(300, seed = 1)
#' fit <- aalen_johansen(Event(tstart, tstop, status) ~ trans(from, to) + cluster(cluster),
#'                       data = d, times = c(5, 10, 20))
#' round(coef(fit), 3)
#' dim(vcov(fit))
#' # difference between P(dead) and P(ill) at time 10, and the ratio of expected times
#' aj_lincomb(fit, c("P[D]@10" = 1, "P[I]@10" = -1))
#' aj_delta(fit, function(b) b["T[I]@20"] / (b["T[I]@20"] + b["T[H]@20"]))
#' @name aj_coef
#' @export
coef.aalen_johansen <- function(object, ...) {
  if (is.null(object$grid)) stop("fit has no covariance; refit with cov = 'grid'")
  object$grid$est
}
#' @rdname aj_coef
#' @export
vcov.aalen_johansen <- function(object, ...) {
  if (is.null(object$grid)) stop("fit has no covariance; refit with cov = 'grid'")
  object$grid$vcov
}

#' Influence functions of the estimates
#'
#' Per-cluster influence functions \eqn{\hat\xi_c}, the terms whose outer products add up to the
#' robust covariance, \eqn{\sum_c \hat\xi_c\hat\xi_c^\top}. Rows are clusters (the \code{cluster}
#' if given, otherwise the \code{id}, otherwise the rows), in the sorted order of the cluster labels.
#' The influence functions have mean zero, \code{colSums(.)} is 0, and
#' \code{crossprod(aj_influence(fit))} equals the corresponding part of \code{vcov(fit)}.
#'
#' @param fit an \code{aalen_johansen} fit.
#' @param what \code{"pstate"}: state occupation probabilities \eqn{P(0,t)} (columns
#'   \code{P[state]@t}); \code{"rmst"}: expected time in state up to \eqn{t} (columns
#'   \code{T[state]@t}); \code{"hazard"}: cumulative transition hazards \eqn{A_{ij}(t)} of the
#'   observed transitions (columns \code{A[from->to]@t}).
#' @param times times; default the \code{times} grid of the fit. Other times are computed on the fly.
#' @param from,to for \code{what = "hazard"}: restrict to these states (default all observed transitions).
#' @return a matrix (clusters x quantities).
#' @examples
#' d <- simulate_illness_death(200, seed = 1)
#' fit <- aalen_johansen(Event(tstart, tstop, status) ~ trans(from, to) + cluster(cluster),
#'                       data = d, times = c(5, 10, 20))
#' Ip <- aj_influence(fit, "pstate")
#' Ir <- aj_influence(fit, "rmst")
#' Ia <- aj_influence(fit, "hazard", times = 10)
#' max(abs(colSums(Ip)))                                       # 0
#' all.equal(crossprod(Ip), vcov(fit)[colnames(Ip), colnames(Ip)])
#' @export
aj_influence <- function(fit, what = c("pstate", "rmst", "hazard"), times = NULL, from = NULL, to = NULL) {
  what <- match.arg(what)
  if (is.null(times)) {
    if (is.null(fit$grid)) stop("give 'times' (fit has no grid)")
    times <- fit$grid$times
  }
  times <- as.numeric(times)
  if (what != "hazard") {
    g <- if (!is.null(fit$grid$influence) && identical(times, fit$grid$times)) fit$grid
         else .aj_grid(fit$.pp, fit$q0, times, keep.influence = TRUE)
    return(g$influence[, grepl(if (what == "pstate") "^P\\[" else "^T\\[", colnames(g$influence)), drop = FALSE])
  }
  pp <- fit$.pp; st <- fit$states; K <- length(fit$time)
  Y <- fit$nrisk; N <- fit$nevent                         # Y: K x S ; N: S x S x K
  ks <- findInterval(pp$tstart, fit$time) + 1L            # first transition time index after entry
  ke <- findInterval(pp$tstop, fit$time)                  # last transition time index within the row
  evk <- ifelse(pp$status == 1, match(pp$tstop, fit$time), NA_integer_)
  fr <- pp$from + 1L; tt <- pp$to + 1L
  ed <- which(fit$counts > 0, arr.ind = TRUE)
  if (!is.null(from)) ed <- ed[st[ed[, 1]] %in% from, , drop = FALSE]
  if (!is.null(to))   ed <- ed[st[ed[, 2]] %in% to, , drop = FALSE]
  out <- list()
  for (e in seq_len(nrow(ed))) {
    a <- ed[e, 1]; b <- ed[e, 2]
    h <- ifelse(Y[, a] > 0, N[a, b, ] / Y[, a]^2, 0)       # dA_ab(k) / Y_a(k)
    H <- c(0, cumsum(h))                                    # H[k+1] = sum_{k' <= k} h(k')
    rows <- which(fr == a)
    for (t in times) {
      Kt <- findInterval(t, fit$time); kend <- pmin(ke[rows], Kt)
      risk <- ifelse(ks[rows] <= kend, H[kend + 1L] - H[ks[rows]], 0)
      isev <- tt[rows] == b & !is.na(evk[rows]) & evk[rows] <= Kt
      ev <- ifelse(isev, 1 / Y[cbind(pmax(evk[rows], 1L), a)], 0)
      v <- numeric(pp$C); agg <- rowsum(ev - risk, pp$cl[rows] + 1L)
      v[as.integer(rownames(agg))] <- agg[, 1]
      out[[sprintf("A[%s->%s]@%s", st[a], st[b], format(t, trim = TRUE))]] <- v
    }
  }
  m <- do.call(cbind, out); rownames(m) <- pp$labels; m
}

#' Linear combinations and delta method
#'
#' @param fit an \code{aalen_johansen} fit.
#' @param level confidence level.
#' @param a named vector (names as in \code{names(coef(fit))}) or a matrix whose columns are
#'   named that way (one row per combination); unnamed entries are zero.
#' @param f a function of the named coefficient vector returning a number or a vector; its
#'   Jacobian is computed by central differences.
#' @return data.frame with estimate, se and Wald limits.
#' @rdname aj_coef
#' @export
aj_lincomb <- function(fit, a, level = 0.95) {
  b <- coef(fit); V <- vcov(fit)
  if (is.null(dim(a))) a <- matrix(a, nrow = 1, dimnames = list(NULL, names(a)))
  if (is.null(colnames(a))) { stopifnot(ncol(a) == length(b)); colnames(a) <- names(b) }
  miss <- setdiff(colnames(a), names(b))
  if (length(miss)) stop("unknown coefficient(s): ", paste(miss, collapse = ", "))
  A <- matrix(0, nrow(a), length(b), dimnames = list(rownames(a), names(b)))
  A[, colnames(a)] <- a
  est <- drop(A %*% b); se <- sqrt(pmax(diag(A %*% V %*% t(A)), 0)); z <- qnorm(1 - (1 - level) / 2)
  data.frame(estimate = est, se = se, lower = est - z * se, upper = est + z * se,
             row.names = if (is.null(rownames(a))) paste("combination", seq_along(est)) else rownames(a))
}
#' @rdname aj_coef
#' @export
aj_delta <- function(fit, f, level = 0.95) {
  b <- coef(fit); V <- vcov(fit); f0 <- f(b)
  J <- matrix(0, length(f0), length(b))
  for (k in seq_along(b)) {
    h <- 1e-6 * max(1, abs(b[k])); bp <- bm <- b; bp[k] <- b[k] + h; bm[k] <- b[k] - h
    J[, k] <- (f(bp) - f(bm)) / (2 * h)
  }
  se <- sqrt(pmax(diag(J %*% V %*% t(J)), 0)); z <- qnorm(1 - (1 - level) / 2)
  data.frame(estimate = as.vector(f0), se = se, lower = as.vector(f0) - z * se, upper = as.vector(f0) + z * se)
}
#' Difference between two strata
#'
#' Differences of all grid estimates between two strata of a stratified fit. The strata are
#' assumed to be independent (disjoint sets of clusters), so the variances add. Pass the same
#' \code{times} when fitting so that the grids agree.
#' @param fit an \code{aalen_johansen_strata} object.
#' @param s1,s2 stratum names.
#' @param level confidence level.
#' @return data.frame with estimate, se and limits for every coefficient.
#' @export
aj_diff <- function(fit, s1, s2, level = 0.95) {
  a <- fit$fits[[s1]]; b <- fit$fits[[s2]]
  if (!identical(names(coef(a)), names(coef(b)))) stop("grids differ; refit with the same 'times'")
  est <- coef(a) - coef(b); se <- sqrt(pmax(diag(vcov(a)), 0) + pmax(diag(vcov(b)), 0))
  z <- qnorm(1 - (1 - level) / 2)
  data.frame(estimate = est, se = se, lower = est - z * se, upper = est + z * se)
}
# }}}1

# {{{1 pstate_at, rmst_at
#' Linear all-times results of a fit (computed once, then cached)
#'
#' Probabilities, expected times in state and their variances (and the covariance between the
#' probability and the expected time of the same state) at every transition time, by the linear
#' algorithm. They are taken from the fit when \code{cov = "all"} was used with the linear method,
#' otherwise computed once from the data (cost linear in the number of rows) and kept in the
#' fit's cache.
#' @noRd
.aj_all <- function(fit) {
  if (!is.null(fit$.all)) return(fit$.all)                  # computed by aj_fit(cov = "all")
  ch <- fit$.cache
  if (!is.null(ch) && !is.null(ch$all)) return(ch$all)
  K <- length(fit$time); S <- length(fit$states); pp <- fit$.pp; ix <- seq_len(K)
  lin <- aj_cov_lin_cpp(pp$cl, pp$from, pp$to, pp$tstart, pp$tstop, pp$status, S, pp$C, fit$q0, 100, FALSE)
  all <- list(time = fit$time, P = fit$pstate, stay = lin$stay[ix, , drop = FALSE],
              vP = lin$var_prob[ix, , drop = FALSE], vS = lin$var_stay[ix, , drop = FALSE],
              vC = lin$var_cross[ix, , drop = FALSE])
  if (!is.null(ch)) ch$all <- all
  all
}

#' Estimates and standard errors at arbitrary times, from the all-times results
#'
#' P(0,t) is a step function, so its value and variance are those at the last transition time
#' <= t. The expected time in state is linear between transition times: with u the last
#' transition time <= t and g = t - u,  stay(t) = stay(u) + g P(u)  and
#' Var stay(t) = Var stay(u) + 2 g Cov(P(u), stay(u)) + g^2 Var P(u)  (per state).
#' Before the first transition P = Q(0) and stay = t Q(0) (no variance).
#' @noRd
.aj_at <- function(fit, times) {
  a <- .aj_all(fit); times <- as.numeric(times)
  S <- ncol(a$P); k <- findInterval(times, a$time); i <- pmax(k, 1L); first <- k == 0L
  gap <- times - ifelse(first, 0, a$time[i])
  pick <- function(m, fill = 0) { v <- m[i, , drop = FALSE]; v[first, ] <- fill; v }
  P <- pick(a$P)
  if (any(first)) P[first, ] <- matrix(fit$q0, sum(first), S, byrow = TRUE)
  vP <- pick(a$vP); vS <- pick(a$vS); vC <- pick(a$vC); stay <- pick(a$stay)
  rmst <- stay + gap * P
  vr <- vS + 2 * gap * vC + gap^2 * vP
  dn <- list(times, fit$states)
  mk <- function(v) { dimnames(v) <- dn; v }
  list(times = times, P = mk(P), rmst = mk(rmst),
       se_P = mk(sqrt(pmax(vP, 0))), se_rmst = mk(sqrt(pmax(vr, 0))))
}

#' @noRd
.grid_for <- function(fit, times) {
  g <- fit$grid
  if (is.null(times)) {
    if (is.null(g)) stop("fit has no covariance; refit with cov = 'grid'")
    return(g)
  }
  times <- as.numeric(times)
  if (is.finite(fit$tau) && any(times > fit$tau)) warning("some times are beyond tau")
  if (!is.null(g) && all(times %in% g$times)) {
    ix <- match(times, g$times)
    return(list(times = times, P = g$P[ix, , drop = FALSE], rmst = g$rmst[ix, , drop = FALSE],
                se_P = g$se_P[ix, , drop = FALSE], se_rmst = g$se_rmst[ix, , drop = FALSE]))
  }
  .aj_at(fit, times)      # look-up in the all-times linear results (computed once, cached)
}

#' State occupation probabilities with confidence intervals
#'
#' \eqn{P(0,t)}, the probability of being in each state at time \eqn{t} given the initial
#' distribution, with robust standard errors and pointwise confidence limits.
#'
#' @param fit an \code{aalen_johansen} fit.
#' @param times times; default the \code{times} grid of the fit. Other times are looked up in the
#'   estimates at the transition times (\eqn{P(0,t)} is a step function, the expected time in state
#'   is linear between transition times), which are computed once, in time linear in the number of
#'   rows, and kept in the fit; the result is exact, not an approximation.
#' @param level confidence level.
#' @param conf.type \code{"cloglog"}, \code{"log"} or \code{"plain"}.
#' @param ... unused.
#' @return a \code{pstate_ci} object with matrices \code{est, se, lower, upper}
#'   (rows = times, columns = states); \code{as.data.frame} gives a long format.
#' @examples
#' d <- simulate_illness_death(300, seed = 1)
#' fit <- aalen_johansen(Event(tstart, tstop, status) ~ trans(from, to) + cluster(cluster), data = d)
#' pstate_at(fit)                      # default times
#' pstate_at(fit, c(2, 7), level = 0.9, conf.type = "plain")
#' @export
pstate_at <- function(fit, ...) UseMethod("pstate_at")
#' @rdname pstate_at
#' @export
pstate_at.aalen_johansen <- function(fit, times = NULL, level = 0.95,
                                     conf.type = c("cloglog", "log", "plain"), ...) {
  conf.type <- match.arg(conf.type)
  g <- .grid_for(fit, times)
  est <- g$P; se <- g$se_P
  z <- qnorm(1 - (1 - level) / 2); lower <- upper <- est
  ok <- est > 0 & est < 1 & se > 0
  p <- est[ok]; s <- se[ok]
  if (conf.type == "plain") { lower[ok] <- pmax(0, p - z * s); upper[ok] <- pmin(1, p + z * s) }
  else if (conf.type == "log") { lower[ok] <- p * exp(-z * s / p); upper[ok] <- pmin(1, p * exp(z * s / p)) }
  else { sc <- s / (p * abs(log(p))); lower[ok] <- p^exp(z * sc); upper[ok] <- p^exp(-z * sc) }
  structure(list(time = g$times, est = est, se = se, lower = lower, upper = upper,
                 level = level, conf.type = conf.type), class = "pstate_ci")
}
#' @export
pstate_at.aalen_johansen_strata <- function(fit, times = NULL, ...)
  structure(lapply(fit$fits, pstate_at, times = times, ...), class = "pstate_ci_strata")

#' Expected time in each state with confidence intervals
#'
#' The expected time spent in each state up to time \eqn{\tau}, \eqn{\int_0^\tau P_{0,\ell}(t)dt},
#' (restricted mean time in state) with robust standard errors. The estimates over all states
#' add up to \eqn{\tau}.
#' @inheritParams pstate_at
#' @return an \code{rmst_ci} object with matrices \code{est, se, lower, upper}.
#' @examples
#' d <- simulate_illness_death(300, seed = 1)
#' fit <- aalen_johansen(Event(tstart, tstop, status) ~ trans(from, to) + cluster(cluster), data = d)
#' rmst_at(fit, c(5, 15))
#' @export
rmst_at <- function(fit, ...) UseMethod("rmst_at")
#' @rdname rmst_at
#' @export
rmst_at.aalen_johansen <- function(fit, times = NULL, level = 0.95, ...) {
  g <- .grid_for(fit, times); z <- qnorm(1 - (1 - level) / 2)
  tm <- matrix(g$times, nrow(g$rmst), ncol(g$rmst))
  structure(list(time = g$times, est = g$rmst, se = g$se_rmst,
                 lower = pmax(g$rmst - z * g$se_rmst, 0), upper = pmin(g$rmst + z * g$se_rmst, tm),
                 level = level), class = "rmst_ci")
}
#' @export
rmst_at.aalen_johansen_strata <- function(fit, times = NULL, ...)
  structure(lapply(fit$fits, rmst_at, times = times, ...), class = "rmst_ci_strata")

#' @noRd
.fmt_ci <- function(est, lo, up, digits) {
  m <- matrix(sprintf(paste0("%.", digits, "f (%.", digits, "f, %.", digits, "f)"), est, lo, up),
              nrow(est), ncol(est), dimnames = dimnames(est))
  m
}
#' @export
print.pstate_ci <- function(x, digits = 3, ...) {
  cat("State occupation probabilities P(0,t), ", 100 * x$level, "% pointwise intervals (", x$conf.type, ")\n", sep = "")
  print(noquote(.fmt_ci(x$est, x$lower, x$upper, digits)))
  invisible(x)
}
#' @export
print.rmst_ci <- function(x, digits = 2, ...) {
  cat("Expected time in state up to t, ", 100 * x$level, "% pointwise intervals\n", sep = "")
  print(noquote(.fmt_ci(x$est, x$lower, x$upper, digits)))
  invisible(x)
}
#' @export
as.data.frame.pstate_ci <- function(x, ...) {
  S <- ncol(x$est)
  data.frame(time = rep(x$time, S),
             state = factor(rep(colnames(x$est), each = length(x$time)), levels = colnames(x$est)),
             est = as.vector(x$est), se = as.vector(x$se), lower = as.vector(x$lower), upper = as.vector(x$upper))
}
#' @export
as.data.frame.rmst_ci <- as.data.frame.pstate_ci
#' @export
as.data.frame.pstate_ci_strata <- function(x, ...)
  do.call(rbind, lapply(names(x), function(s) cbind(stratum = s, as.data.frame(x[[s]]))))
# }}}1

# {{{1 summary
#' Summary of an Aalen-Johansen fit
#'
#' Prints the observed transitions, the state occupation probabilities and, when available, the
#' expected time in each state, at a set of times (default: the \code{times} grid of the fit),
#' each with robust standard errors and confidence intervals.
#' @param object an \code{aalen_johansen} fit.
#' @param times times to report (default the grid).
#' @param level confidence level.
#' @param conf.type for the probabilities.
#' @param ... unused.
#' @return a \code{summary.aalen_johansen} object (list with \code{counts, pstate, rmst, ...}).
#' @examples
#' d <- simulate_illness_death(300, seed = 1)
#' fit <- aalen_johansen(Event(tstart, tstop, status) ~ trans(from, to) + cluster(cluster), data = d)
#' summary(fit)
#' summary(fit, times = c(3, 12), level = 0.9)
#' @export
summary.aalen_johansen <- function(object, times = NULL, level = 0.95,
                                   conf.type = c("cloglog", "log", "plain"), ...) {
  conf.type <- match.arg(conf.type)
  structure(list(counts = object$counts, states = object$states, q0 = object$q0,
                 n.rows = object$n.rows, n.clusters = object$n.clusters, cluster.by = object$cluster.by,
                 tau = object$tau, level = level,
                 pstate = pstate_at(object, times, level, conf.type), rmst = rmst_at(object, times, level)),
            class = "summary.aalen_johansen")
}
#' @export
print.summary.aalen_johansen <- function(x, digits = 3, ...) {
  cat("Aalen-Johansen estimate with robust standard errors\n")
  cat(x$n.rows, "rows,", x$n.clusters, "clusters (variance by", x$cluster.by, ")\n")
  cat("Start distribution:", paste(names(x$q0), signif(x$q0, 3), sep = "=", collapse = ", "), "\n\n")
  cat("Observed transitions (from rows, to columns):\n"); print(x$counts)
  cat("\n"); print(x$pstate, digits = digits)
  cat("\n"); print(x$rmst, digits = 2)
  invisible(x)
}
#' @export
summary.aalen_johansen_strata <- function(object, ...) {
  structure(lapply(object$fits, summary, ...), class = "summary.aalen_johansen_strata")
}
#' @export
print.summary.aalen_johansen_strata <- function(x, ...) {
  for (s in names(x)) { cat("\n=== ", s, " ===\n", sep = ""); print(x[[s]], ...) }
  invisible(x)
}
#' @export
print.aalen_johansen_strata <- function(x, ...) {
  cat("Aalen-Johansen estimate in", length(x$strata), "strata\n")
  for (s in x$strata) { cat("\n--- ", s, " ---\n", sep = ""); print(x$fits[[s]]) }
  invisible(x)
}
#' @export
`[[.aalen_johansen_strata` <- function(x, i, ...) x$fits[[i]]
# }}}1

# {{{1 plot
#' Plot an Aalen-Johansen fit
#'
#' \describe{
#'  \item{\code{type = "model"}}{the multistate diagram: one node per state and one arrow per
#'   observed transition, labelled with the number of transitions (\code{labels = "counts"}) and
#'   optionally with \eqn{P(0,t)} in the nodes (\code{pstate.time}). The transition matrix is
#'   converted to a \pkg{lava} \code{lvm} object and drawn with \code{plot} for \code{lvm} objects,
#'   so \strong{this plot needs \pkg{lava} and one of the graph engines that \pkg{lava} supports:
#'   \pkg{igraph}, or \pkg{Rgraphviz} (with \pkg{graph}), or \pkg{visNetwork}}. The engine is the
#'   one chosen by \pkg{lava} (\code{lava::lava.options(plot.engine = )}); if \pkg{Rgraphviz} is
#'   not installed \pkg{lava} falls back to \pkg{visNetwork} and then to \pkg{igraph}.}
#'  \item{\code{"pstate"}}{curves of \eqn{P(0,t)} with robust pointwise intervals, one panel per state.}
#'  \item{\code{"stacked"}}{stacked state occupation probabilities.}
#'  \item{\code{"rmst"}}{expected time in each state up to \eqn{t}, as curves against \eqn{t} (one per
#'   state, optionally with pointwise limits), from the all-times results; the curves are piecewise linear
#'   between transition times, with slope \eqn{P(0,u)}.}
#' }
#' @param x an \code{aalen_johansen} fit.
#' @param type one of the types above.
#' @param ... further arguments: for \code{"model"}: \code{labels} (\code{"counts"} or
#'   \code{"none"}), \code{pstate.time}, \code{layout} (for \pkg{igraph}: a matrix of coordinates, one
#'   row per plotted state, or a function of the graph; otherwise passed on to \pkg{lava}),
#'   \code{cex}, \code{col.box}, \code{col.arrow}, \code{main}, and further arguments of
#'   \code{plot} for \code{lvm} objects (for \pkg{igraph} also \code{vertex.*} and \code{edge.*});
#'   for \code{"pstate"}: \code{states}, \code{level}, \code{conf.type}, \code{ngrid} (default \code{NULL}: the
#'   transition times, i.e. the exact step functions, or a regular grid of 1000 points if there are
#'   more transition times than that; a number gives a regular grid of that size), \code{ncol};
#'   for \code{"rmst"}: \code{states}, \code{level}, \code{ngrid}, \code{ci} (add pointwise limits,
#'   default \code{FALSE}), \code{col}, \code{lwd}, \code{legend}. For \code{"pstate"}, \code{"rmst"}
#'   and the strata plot, \code{polygon=TRUE} (default) shows the confidence limits as a shaded region
#'   (transparency \code{alpha}), as in the \pkg{mets} baseline plots; \code{polygon=FALSE} gives dashed
#'   limit curves; for \code{"pstate"} \code{ci=FALSE} omits the limits.
#' @examples
#' d <- simulate_illness_death(300, seed = 1)
#' fit <- aalen_johansen(Event(tstart, tstop, status) ~ trans(from, to) + cluster(cluster), data = d)
#' if (requireNamespace("lava", quietly = TRUE) && requireNamespace("igraph", quietly = TRUE)) {
#'   plot(fit)                              # model diagram with counts
#'   plot(fit, pstate.time = 10)            # with P(0,10) in the boxes
#' }
#' plot(fit, type = "pstate")
#' plot(fit, type = "stacked")
#' @export
plot.aalen_johansen <- function(x, type = c("model", "pstate", "stacked", "rmst"), ...) {
  type <- match.arg(type)
  switch(type, model = .plot_model(x, ...), pstate = .plot_pstate(x, ...),
         stacked = .plot_stacked(x, ...), rmst = .plot_rmst(x, ...))
  invisible(x)
}

#' Transition matrix -> lava model
#'
#' @param m logical matrix with dimnames, \code{m[from, to]} is \code{TRUE} for a transition.
#' @param labels optional named character vector of node labels (names = states).
#' @noRd
.aj_mat2lvm <- function(m, labels = NULL, ...) {
  mod <- lava::lvm(colnames(m))
  for (i in seq_len(ncol(m))) {
    col <- m[, i]
    if (any(col)) {
      from <- names(col)[which(col)]
      mod <- lava::regression(mod, to = colnames(m)[i], from = from)
    }
  }
  mod <- lava::`exogenous<-`(mod, value = NULL)
  if (!is.null(labels)) mod <- lava::`labels<-`(mod, value = labels)
  mod
}

#' Graph engine used by lava::plot.lvm (same fall-back order as lava); NA if none is available
#' @noRd
.aj_plot_engine <- function() {
  have <- function(p) requireNamespace(p, quietly = TRUE)
  eng <- tolower(lava::lava.options()$plot.engine)
  if (eng == "rgraphviz" && !(have("graph") && have("Rgraphviz"))) eng <- "visnetwork"
  if (eng == "visnetwork" && !have("visNetwork")) eng <- "igraph"
  if (eng == "igraph" && !have("igraph")) return(NA_character_)
  eng
}

#' @noRd
.plot_model <- function(x, labels = c("counts", "none"), pstate.time = NULL, layout = NULL, cex = 1,
                        col.box = "grey92", col.arrow = "grey30", main = "", ...) {
  labels <- match.arg(labels)
  if (!requireNamespace("lava", quietly = TRUE))
    stop("plot(type = 'model') needs the 'lava' package, with one of 'igraph', 'Rgraphviz' (and 'graph') ",
         "or 'visNetwork' for drawing the graph")
  eng <- .aj_plot_engine()
  if (is.na(eng))
    stop("plot(type = 'model') needs a graph engine for lava: install 'igraph' (or 'Rgraphviz' with 'graph', ",
         "or 'visNetwork')")
  st <- x$states; cn <- x$counts
  used <- which(rowSums(cn) + colSums(cn) > 0 | x$q0 > 0)
  nm <- st[used]
  tm <- unname(x$transitions[used, used, drop = FALSE]); dimnames(tm) <- list(nm, nm)
  lab <- stats::setNames(nm, nm)
  if (!is.null(pstate.time)) {
    pe <- pstate_at(x, pstate.time)$est[1, ]
    lab[] <- paste0(nm, "\nP(", format(pstate.time), ") = ", sprintf("%.2f", pe[used]))
  }
  mod <- .aj_mat2lvm(tm, labels = lab)
  if (labels == "counts") {
    ed <- which(tm, arr.ind = TRUE)
    for (r in seq_len(nrow(ed)))
      mod <- lava::`edgelabels<-`(mod, from = nm[ed[r, 1]], to = nm[ed[r, 2]],
                                  value = as.character(cn[used[ed[r, 1]], used[ed[r, 2]]]))
  }
  args <- list(mod, labels = FALSE, ...)
  if (eng == "igraph") {
    if (is.null(layout))                       # layers (initial states first) from left to right
      layout <- function(g) { L <- igraph::layout_with_sugiyama(g)$layout; cbind(-L[, 2], L[, 1]) }
    # igraph sizes boxes relative to the device, text has a fixed size: size the boxes from the text
    if (grDevices::dev.cur() == 1L) grDevices::dev.new()
    lines <- strsplit(unname(lab), "\n", fixed = TRUE)
    tw <- max(graphics::strwidth(unlist(lines), units = "inches", cex = cex))
    th <- graphics::strheight("Ag", units = "inches", cex = cex)
    dev <- grDevices::dev.size("in"); dev[2] <- dev[2] - if (nzchar(main)) 0.4 else 0
    defaults <- list(plot.engine = "igraph", layout = layout, vertex.label = unname(lab),
                     vertex.shape = "rectangle", vertex.color = col.box, vertex.frame.color = "grey30",
                     vertex.label.color = "black", vertex.label.cex = cex,
                     vertex.size = 400 * (1.2 * tw + 0.12) / dev[1],
                     vertex.size2 = 400 * (max(lengths(lines)) * 1.7 * th + 0.12) / dev[2],
                     edge.color = col.arrow, edge.label.color = col.arrow, edge.label.cex = 0.8 * cex,
                     edge.arrow.size = 0.6, asp = 0, margin = rep(0.06, 4), main = main)
  } else {
    defaults <- list(main = main)
    if (!is.null(layout)) defaults$layout <- layout
    else defaults$graph <- list(rankdir = "LR")
  }
  for (k in names(defaults)) if (is.null(args[[k]])) args[[k]] <- defaults[[k]]
  invisible(do.call(graphics::plot, args))
}

#' Times used for the curves: the transition times (exact step functions), thinned to a regular
#' grid of 1000 points when there are more; or a regular grid of \code{ngrid} points
#' @noRd
.aj_plot_times <- function(x, H, ngrid = NULL) {
  if (is.null(ngrid)) {
    tt <- unique(c(0, x$time[x$time <= H], H))
    if (length(tt) > 1000) tt <- seq(0, H, length.out = 1000)
    tt
  } else seq(0, H, length.out = ngrid)
}

#' Confidence band as shaded region (step shaped for step curves) or as two dashed lines
#' @noRd
.aj_band <- function(tt, lo, up, col, type = "s", polygon = TRUE, alpha = 0.25, lty = 2, lwd = 1) {
  if (polygon) {
    ok <- is.finite(lo) & is.finite(up); tt <- tt[ok]; lo <- lo[ok]; up <- up[ok]
    if (!length(tt)) return(invisible())
    if (type == "s" && length(tt) > 1) {        # step polygon: value at t_i holds up to t_{i+1}
      n <- length(tt); xx <- c(tt[1], rep(tt[-1], each = 2))
      ii <- c(rep(seq_len(n - 1), each = 2), n); lo <- lo[ii]; up <- up[ii]
    } else xx <- tt
    cc <- grDevices::col2rgb(col) / 255
    polygon(c(xx, rev(xx)), c(lo, rev(up)), col = grDevices::rgb(cc[1], cc[2], cc[3], alpha), border = NA)
  } else {
    lines(tt, lo, type = type, lty = lty, col = col, lwd = lwd)
    lines(tt, up, type = type, lty = lty, col = col, lwd = lwd)
  }
}

#' @noRd
.plot_pstate <- function(x, states = NULL, level = 0.95, conf.type = "cloglog", ngrid = NULL, ncol = NULL,
                         col = "black", ci = TRUE, polygon = TRUE, alpha = 0.25, ...) {
  H <- if (is.finite(x$tau)) x$tau else max(x$time)
  tt <- .aj_plot_times(x, H, ngrid)
  r <- pstate_at(x, tt, level, conf.type)
  if (is.null(states)) states <- x$states[colSums(x$counts) > 0 | x$q0 > 0]
  nc <- if (is.null(ncol)) ceiling(sqrt(length(states))) else ncol
  op <- par(mfrow = c(ceiling(length(states) / nc), nc), mar = c(4, 4, 2, 1)); on.exit(par(op))
  for (s in states) {
    plot(tt, r$est[, s], type = "n", ylim = c(0, max(if (ci) r$upper[, s] else r$est[, s], 0.05)), main = s,
         xlab = "time", ylab = "P(0, t)")
    if (ci) .aj_band(tt, r$lower[, s], r$upper[, s], col, "s", polygon, alpha)
    lines(tt, r$est[, s], type = "s", col = col, lwd = 2)
  }
}

#' @noRd
.plot_stacked <- function(x, col = NULL, xlab = "time", ylab = "P(0, t)", ...) {
  xx <- c(0, x$time); P <- rbind(x$q0, x$pstate); S <- ncol(P); n <- length(xx)
  cum <- t(apply(P, 1, cumsum))
  if (is.null(col)) col <- .aj_cols(S)
  tt <- rep(xx, each = 2)[-1]
  plot(range(xx), c(0, 1), type = "n", xlab = xlab, ylab = ylab, ...)
  for (s in S:1) {
    yy <- rep(cum[, s], each = 2)[-(2 * n)]
    polygon(c(tt, rev(tt)), c(yy, rep(0, length(yy))), col = col[s], border = NA)
  }
  legend("topright", colnames(P), fill = col, bty = "n")
}

#' @noRd
.plot_rmst <- function(x, states = NULL, level = 0.95, ngrid = NULL, ci = FALSE, polygon = TRUE, alpha = 0.2, col = NULL, lwd = 2,
                       xlab = "time", ylab = "expected time in state up to t", legend = TRUE, ...) {
  H <- if (is.finite(x$tau)) x$tau else max(x$time)
  tt <- .aj_plot_times(x, H, ngrid)
  r <- rmst_at(x, tt, level)
  if (is.null(states)) states <- x$states[colSums(x$counts) > 0 | x$q0 > 0]
  if (is.null(col)) col <- .aj_cols(length(states))
  col <- rep_len(col, length(states)); names(col) <- states
  ymax <- max(if (ci) r$upper[, states] else r$est[, states])
  plot(range(tt), c(0, ymax), type = "n", xlab = xlab, ylab = ylab, ...)
  for (st in states) {
    if (ci) .aj_band(tt, r$lower[, st], r$upper[, st], col[st], "l", polygon, alpha)
    lines(tt, r$est[, st], col = col[st], lwd = lwd)
  }
  if (legend) graphics::legend("topleft", states, col = col, lwd = lwd, bty = "n")
}

#' Compare strata in a plot
#'
#' Overlays \eqn{P(0,t)} for one state across the strata of a stratified fit, with robust bands.
#' @param x an \code{aalen_johansen_strata} object.
#' @param state state to plot (default the last).
#' @param level confidence level.
#' @param ngrid number of time points.
#' @param col colours.
#' @param polygon shaded confidence region (default) or dashed limits.
#' @param alpha transparency of the shaded region.
#' @param ... unused.
#' @export
plot.aalen_johansen_strata <- function(x, state = NULL, level = 0.95, ngrid = 40, col = NULL, polygon = TRUE, alpha = 0.2, ...) {
  f1 <- x$fits[[1]]; if (is.null(state)) state <- tail(f1$states, 1)
  H <- max(vapply(x$fits, function(f) if (is.finite(f$tau)) f$tau else max(f$time), 0))
  tt <- seq(0, H, length.out = ngrid)
  if (is.null(col)) col <- seq_along(x$fits)
  ci <- lapply(x$fits, pstate_at, times = tt, level = level)
  ymax <- max(vapply(ci, function(z) max(z$upper[, state]), 0))
  plot(range(tt), c(0, ymax), type = "n", xlab = "time", ylab = paste0("P(0, t) in ", state))
  for (k in seq_along(ci)) {
    .aj_band(tt, ci[[k]]$lower[, state], ci[[k]]$upper[, state], col[k], "s", polygon, alpha)
    lines(tt, ci[[k]]$est[, state], type = "s", col = col[k], lwd = 2)
  }
  legend("topleft", names(x$fits), col = col, lty = 1, lwd = 2, bty = "n")
  invisible(ci)
}
# }}}1

# }}}
