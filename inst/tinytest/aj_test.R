## Aalen-Johansen estimator with robust variance (tinytest)
## structure: one test_*() function per block, called directly after its definition

aj_testdata <- function() simulate_illness_death(150, seed = 1)
aj_formula  <- Event(tstart, tstop, status) ~ trans(from, to) + cluster(id)

## state probabilities sum to one, time in state sums to t
test_aj_sums <- function() {
  set.seed(101)
  d <- aj_testdata()
  fit <- aalen_johansen(aj_formula, data = d, times = c(5, 10, 20))
  expect_equal(rowSums(fit$pstate), rep(1, nrow(fit$pstate)))
  expect_equal(unname(rowSums(fit$grid$P)), rep(1, 3))
  expect_equal(unname(rowSums(fit$grid$rmst)), c(5, 10, 20))
  V <- vcov(fit)
  expect_true(isSymmetric(V))
  P <- colnames(V)[grepl("^P\\[", colnames(V))]
  expect_equal(unname(rowSums(V[P[1:3], P[1:3]])), rep(0, 3), tolerance = 1e-10)
}
test_aj_sums()

## grid covariance equals the forward every-time reference
test_aj_grid_vs_all <- function() {
  set.seed(101)
  d <- aj_testdata()
  fit <- aalen_johansen(aj_formula, data = d, times = c(5, 10), cov = "all")
  k <- findInterval(c(5, 10), fit$time)
  expect_equal(unname(fit$grid$se_P), unname(fit$se[k, ]), tolerance = 1e-10)
}
test_aj_grid_vs_all()

## influence functions have mean zero and reproduce vcov
test_aj_influence <- function() {
  set.seed(101)
  d <- aj_testdata()
  fit <- aalen_johansen(aj_formula, data = d, times = c(5, 10, 20))
  Ip <- aj_influence(fit, "pstate"); Ir <- aj_influence(fit, "rmst")
  expect_true(max(abs(colSums(Ip))) < 1e-10 & max(abs(colSums(Ir))) < 1e-10)
  expect_equal(unname(crossprod(Ip)), unname(vcov(fit)[colnames(Ip), colnames(Ip)]))
  expect_equal(unname(crossprod(Ip, Ir)), unname(vcov(fit)[colnames(Ip), colnames(Ir)]))
  Ia <- aj_influence(fit, "hazard", times = 10)
  expect_true(max(abs(colSums(Ia))) < 1e-10)
}
test_aj_influence()

## time in state is the area under the step function
test_aj_rmst_area <- function() {
  set.seed(101)
  d <- aj_testdata()
  fit <- aalen_johansen(aj_formula, data = d, times = 15)
  tt <- c(0, fit$time[fit$time < 15], 15)
  area <- colSums(rbind(fit$q0, fit$pstate[fit$time < 15, , drop = FALSE]) * diff(tt))
  expect_equal(unname(fit$grid$rmst[1, ]), unname(area))
}
test_aj_rmst_area()

## MSEvent and formula interfaces agree; stratified fit equals subset fit
test_aj_interfaces <- function() {
  set.seed(101)
  d <- aj_testdata()
  y <- MSEvent(d$tstart, d$tstop, d$status, d$from, d$to)
  a <- aj_fit(y, id = d$id, times = c(5, 10))
  b <- aalen_johansen(aj_formula, data = d, times = c(5, 10))
  expect_true(isTRUE(all.equal(a$grid$est, b$grid$est)) &
              isTRUE(all.equal(a$grid$vcov, b$grid$vcov)))
  d$g <- d$id %% 2
  fs <- aalen_johansen(Event(tstart, tstop, status) ~ trans(from, to) + strata(g) + cluster(id),
                       data = d, times = c(5, 10))
  fo <- aalen_johansen(aj_formula, data = d[d$g == 1, ], times = c(5, 10))
  expect_equal(fs$fits[["1"]]$grid$est, fo$grid$est)
  expect_inherits(summary(fs), "summary.aalen_johansen_strata")
}
test_aj_interfaces()

## linear combinations versus delta method
test_aj_lincomb_delta <- function() {
  set.seed(101)
  d <- aj_testdata()
  fit <- aalen_johansen(aj_formula, data = d, times = c(5, 10))
  a <- aj_lincomb(fit, c("P[D]@10" = 1, "P[I]@10" = -1))
  b <- aj_delta(fit, function(b) b["P[D]@10"] - b["P[I]@10"])
  expect_true(abs(a$estimate - b$estimate) < 1e-8 & abs(a$se - b$se) < 1e-5)
  s <- aj_lincomb(fit, c("P[H]@5" = 1, "P[I]@5" = 1, "P[D]@5" = 1))
  expect_true(abs(s$estimate - 1) < 1e-8 & s$se < 1e-8)
}
test_aj_lincomb_delta()

## same as survival::survfit (multistate Aalen-Johansen with id)
test_aj_survfit <- function() {
  if (!requireNamespace("survival", quietly = TRUE)) return(invisible(NULL))
  set.seed(101)
  d <- aj_testdata()
  d$event <- factor(ifelse(d$status == 1, as.character(d$to), "cens"),
                    levels = c("cens", "H", "I", "D"))
  sf <- survival::survfit(survival::Surv(tstart, tstop, event) ~ 1, id = id, istate = from, data = d)
  fit <- aalen_johansen(aj_formula, data = d, times = c(5, 10))
  ix <- findInterval(c(5, 10), sf$time)
  col <- match(fit$states, sf$states)
  expect_true( (sum(abs(fit$grid$P - sf$pstate[ix, col])) < 1e-8) &
               (sum(abs(fit$grid$se_P - sf$std.err[ix, col])) < 1e-6) )
}
test_aj_survfit()

## pstate_at, rmst_at and summary with default and other times
test_aj_pstate_rmst <- function() {
  set.seed(101)
  d <- aj_testdata()
  fit <- aalen_johansen(aj_formula, data = d)
  p <- pstate_at(fit); r <- rmst_at(fit)
  expect_equal(p$time, fit$grid$times)
  expect_equal(r$time, fit$grid$times)
  p2 <- pstate_at(fit, c(2, 7))
  expect_equal(dim(p2$est), c(2, 3))
  expect_true(all(p2$lower <= p2$est + 1e-12 & p2$est <= p2$upper + 1e-12))
  expect_stdout(print(summary(fit)), "Observed transitions")
}
test_aj_pstate_rmst()

## plots run
test_aj_plots <- function() {
  set.seed(101)
  d <- aj_testdata()
  fit <- aalen_johansen(aj_formula, data = d)
  pdf(NULL); on.exit(dev.off())
  expect_silent(plot(fit))
  expect_silent(plot(fit, pstate.time = 10))
  expect_silent(plot(fit, type = "pstate"))
  expect_silent(plot(fit, type = "stacked"))
  expect_silent(plot(fit, type = "rmst"))
}
test_aj_plots()

## RMST from Aalen-Johansen (survival, two states) versus resmean_phreg
test_aj_resmean_phreg <- function() {
  set.seed(101)
  data(bmt)
  bmt$time <- bmt$time+runif(nrow(bmt))*0.001

### expected time in the alive state up to 30 is the restricted mean survival time
  bmt$id <- seq_len(nrow(bmt)); bmt$start <- 0
  bmt$from <- factor("alive", levels = c("alive", "dead"))
  bmt$to <- factor(ifelse(bmt$cause != 0, "dead", "alive"), levels = c("alive", "dead"))
  bmt$dead <- as.numeric(bmt$cause != 0)
  fs <- aalen_johansen(Event(start, time, dead) ~ trans(from, to) + strata(tcell) + cluster(id),
                       data = bmt, times = 30)
  est <- vapply(fs$fits, function(f) f$grid$rmst[1, "alive"], 0)
  se  <- vapply(fs$fits, function(f) f$grid$se_rmst[1, "alive"], 0)

  out1 <- phreg(Surv(time,cause!=0)~strata(tcell),data=bmt)
  rm1 <- resmean_phreg(out1,times=30)
  expect_true( (sum(abs(rm1$intkmtimes[,3] - est))<0.0001) &
               (sum(abs(rm1$intkmtimes[,4] - se))<0.05) )
}
test_aj_resmean_phreg()

## time lost (years lost) from Aalen-Johansen (competing risks) versus cif_yearslost
test_aj_cif_yearslost <- function() {
  set.seed(101)
  data(bmt); bmt$time <- bmt$time+runif(nrow(bmt))*0.001

### expected time in the cause-1 state up to 30 is the integrated cumulative incidence
  bmt$id <- seq_len(nrow(bmt)); bmt$start <- 0
  bmt$from <- factor("alive", levels = c("alive", "cause1", "cause2"))
  bmt$to <- factor(c("alive", "cause1", "cause2")[bmt$cause + 1],
                   levels = c("alive", "cause1", "cause2"))
  bmt$status <- as.numeric(bmt$cause != 0)
  fs <- aalen_johansen(Event(start, time, status) ~ trans(from, to) + strata(tcell) + cluster(id),
                       data = bmt, times = 30)
  est <- vapply(fs$fits, function(f) f$grid$rmst[1, "cause1"], 0)
  se  <- vapply(fs$fits, function(f) f$grid$se_rmst[1, "cause1"], 0)

  ## competing risks years-lost for cause 1
  rmc1 <- cif_yearslost(Event(time,cause)~strata(tcell),data=bmt,times=30,cause=1)
  expect_true( (sum(abs(rmc1$intkmtimes[,3] - est))<0.0001) &
               (sum(abs(rmc1$intkmtimes[,5] - se))<0.05) )
}
test_aj_cif_yearslost()
