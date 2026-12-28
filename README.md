
<!-- README.md is generated from README.Rmd. Please edit that file -->

<!-- badges: start-->

[![R-CMD-check](https://github.com/kkholst/mets/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/kkholst/mets/actions/workflows/R-CMD-check.yaml)
[![coverage](https://codecov.io/github/kkholst/mets/coverage.svg)](https://app.codecov.io/github/kkholst/mets?branch=master)
[![cran](https://www.r-pkg.org/badges/version-last-release/mets)](https://CRAN.R-project.org/package=mets)
[![cran-dl](https://cranlogs.r-pkg.org/badges/mets)](https://cranlogs.r-pkg.org/downloads/total/last-month/mets)

<!-- badges: end -->

# Multivariate Event Times (`mets`) <img src="man/figures/logo.png" align="right" height="250" style="float:right; height:250px;"  alt="mets website">

Implementation of various statistical models for multivariate event
history data <doi:10.1007/s10985-013-9244-x>. Including multivariate
cumulative incidence models <doi:10.1002/sim.6016>, and bivariate random
effects probit models (Liability models)
<doi:10.1016/j.csda.2015.01.014>. Modern methods for survival analysis,
including regression modelling (Cox, Fine-Gray, Ghosh-Lin, Binomial
regression) with fast computation of influence functions. Restricted
mean survival time regression and years lost for competing risks.
Average treatment effects and G-computation. Cross-validate Brier scores
for binreg objects. Aalen-Johansen for non-markov situation with robust
standard errors. All functions can be used with clusters and will work
for large data.

## Table of Contents

- [Installation](#installation)
- [Citation](#citation)
- [Examples: Twins Polygenic
  modelling](#examples-twins-polygenic-modelling)
- [Examples: Twins Polygenic modelling time-to-events
  Data](#examples-twins-polygenic-modelling-time-to-events-data)
- [Examples: Twins Concordance for time-to-events
  Data](#examples-twins-concordance-for-time-to-events-data)
- [Examples: Cox model, Standardization
  G-computation](#examples-cox-model-standardization-g-computation)
- [Examples: Cox model IPTW](#examples-cox-model-iptw)
- [Examples: RMST and RMTL for survival and competing
  risks](#examples-rmst-and-rmtl-for-survival-and-competing-risks)
- [Examples: Competing risks regression, Binomial
  Regression](#examples-competing-risks-regression-binomial-regression)
- [Examples: Brier-score for Binomial
  Regression](#examples-brier-score-for-binomial-regression)
- [Examples: Competing risks regression, Fine-Gray/Logistic
  link](#examples-competing-risks-regression-fine-graylogistic-link)
- [Examples: Marginal mean for recurrent
  events](#examples-marginal-mean-for-recurrent-events)
- [Examples: Ghosh-Lin for recurrent
  events](#examples-ghosh-lin-for-recurrent-events)
- [Examples: Fixed time modelling for recurrent
  events](#examples-fixed-time-modelling-for-recurrent-events)
- [Examples: Regression for RMST/Restricted mean survival for survival
  and competing risks using
  IPCW](#examples-regression-for-rmstrestricted-mean-survival-for-survival-and-competing-risks-using-ipcw)
- [Examples: Average treatment effects (ATE) for survival or competing
  risks](#examples-average-treatment-effects-ate-for-survival-or-competing-risks)
- [Examples: While Alive estimands for recurrent
  events](#examples-while-alive-estimands-for-recurrent-events)
- [Examples: Aalen-Johansen for non-markov situation: State-occupation
  and
  expected-stay](#examples-aalen-johansen-for-non-markov-situation-state-occupation-and-expected-stay)

## Installation

``` r
install.packages("mets")
```

The development version may be installed directly from github (requires
[Rtools](https://cran.r-project.org/bin/windows/Rtools/) on windows and
[development tools](https://mac.r-project.org/tools/) (+Xcode) for Mac
OS X):

``` r
remotes::install_github("kkholst/mets", dependencies="Suggests")
```

or to get development version

``` r
remotes::install_github("kkholst/mets",ref="develop")
```

## Citation

To cite the `mets` package please use one of the following references

> Thomas H. Scheike and Klaus K. Holst (2022). A Practical Guide to
> Family Studies with Lifetime Data. Annual Review of Statistics and Its
> Application 9, pp. 47-69. doi:
> <http://dx.doi.org/10.1146/annurev-statistics-040120-024253>

> Thomas H. Scheike and Klaus K. Holst and Jacob B. Hjelmborg (2013).
> Estimating heritability for cause specific mortality based on twin
> studies. Lifetime Data Analysis.
> <http://dx.doi.org/10.1007/s10985-013-9244-x>

> Klaus K. Holst and Thomas H. Scheike Jacob B. Hjelmborg (2015). The
> Liability Threshold Model for Censored Twin Data. Computational
> Statistics and Data Analysis.
> <http://dx.doi.org/10.1016/j.csda.2015.01.014>

BibTeX:

    @Article{,
      title = {A Practical Guide to Family Studies with Lifetime Data},
      author = {Thomas H. Scheike and Klaus K. Holst},
      year = {2014},
      volume = {9},
      pages = {47-69},
      journal = {Annual Review of Statistics and Its Application},
      doi = {10.1146/annurev-statistics-040120-024253},
    }

    @Article{,
      title={Estimating heritability for cause specific mortality based on twin studies},
      author={Scheike, Thomas H. and Holst, Klaus K. and Hjelmborg, Jacob B.},
      year={2013},
      issn={1380-7870},
      journal={Lifetime Data Analysis},
      doi={10.1007/s10985-013-9244-x},
      url={http://dx.doi.org/10.1007/s10985-013-9244-x},
      publisher={Springer US},
      keywords={Cause specific hazards; Competing risks; Delayed entry;
            Left truncation; Heritability; Survival analysis},
      pages={1-24},
      language={English}
    }

    @Article{,
      title={The Liability Threshold Model for Censored Twin Data},
      author={Holst, Klaus K. and Scheike, Thomas H. and Hjelmborg, Jacob B.},
      year={2015},
      doi={10.1016/j.csda.2015.01.014},
      url={http://dx.doi.org/10.1016/j.csda.2015.01.014},
      journal={Computational Statistics and Data Analysis}
    }

## Examples: Twins Polygenic modelling

First considering standard twin modelling (ACE, AE, ADE, and more
models)

``` r
# simulated data with pairs of observations in twins on long #data format
set.seed(1)
d <- twinsim(1000, b1=c(1,-1), b2=c(), acde=c(1,1,0,1))
# Polygenic model with Additive genetic effects, and shared and invidual environmental effects (ACE)
ace <- twinlm(y ~ 1, data=d, DZ="DZ", zyg="zyg", id="id")
ace
#>        Estimate Std. Error Z value  Pr(>|z|)
#> y     -0.019439   0.041817 -0.4649     0.642
#> sd(A)  0.902004   0.203909  4.4236 9.708e-06
#> sd(C)  1.137025   0.132954  8.5520 < 2.2e-16
#> sd(E)  1.728992   0.037417 46.2084 < 2.2e-16
#> 
#> MZ-pairs DZ-pairs 
#>     1000     1000 
#> 
#> Variance decomposition:
#>   Estimate 2.5%    97.5%  
#> A 0.15966  0.01855 0.30077
#> C 0.25370  0.13911 0.36829
#> E 0.58664  0.53676 0.63651
#> 
#> 
#>                          Estimate 2.5%    97.5%  
#> Broad-sense heritability 0.15966  0.01855 0.30077
#> 
#>                        Estimate 2.5%    97.5%  
#> Correlation within MZ: 0.41336  0.36228 0.46197
#> Correlation within DZ: 0.33353  0.27931 0.38564
#> 
#> 'log Lik.' -8779.953 (df=4)
#> AIC: 17567.91 
#> BIC: 17590.31
# An AE-model could be fitted as
ae <- twinlm(y ~ 1, data=d, DZ="DZ", zyg="zyg", id="id", type="ae")
# AIC
AIC(ae)-AIC(ace)
#> [1] 15.20656
# To adjust for the covariates we simply alter the formula statement
ace2 <- twinlm(y ~ x1+x2, data=d, DZ="DZ", zyg="zyg", id="id", type="ace")
 ## Summary/GOF
summary(ace2)
#>        Estimate Std. Error  Z value Pr(>|z|)
#> y     -0.026049   0.034844  -0.7476   0.4547
#> sd(A)  1.066060   0.072910  14.6215   <2e-16
#> sd(C)  0.980740   0.073589  13.3273   <2e-16
#> sd(E)  0.979980   0.021887  44.7748   <2e-16
#> y~x1   1.006963   0.021900  45.9806   <2e-16
#> y~x2  -0.993802   0.021962 -45.2511   <2e-16
#> 
#> MZ-pairs DZ-pairs 
#>     1000     1000 
#> 
#> Variance decomposition:
#>   Estimate 2.5%    97.5%  
#> A 0.37156  0.27297 0.47015
#> C 0.31446  0.22640 0.40253
#> E 0.31398  0.28382 0.34414
#> 
#> 
#>                          Estimate 2.5%    97.5%  
#> Broad-sense heritability 0.37156  0.27297 0.47015
#> 
#>                        Estimate 2.5%    97.5%  
#> Correlation within MZ: 0.68602  0.65467 0.71502
#> Correlation within DZ: 0.50024  0.45537 0.54258
#> 
#> 'log Lik.' -7449.697 (df=6)
#> AIC: 14911.39 
#> BIC: 14945
```

## Examples: Twins Polygenic modelling time-to-events Data

In the context of time-to-events data we consider the “Liabilty
Threshold model” with IPCW adjustment for censoring.

First we fit the bivariate probit model (same marginals in MZ and DZ
twins but different correlation parameter). Here we evaluate the risk of
getting cancer before the last double cancer event (95 years)

``` r
data(prt)
prt0 <-  force.same.cens(prt, cause="status", cens.code=0, time="time", id="id")
prt0$country <- relevel(prt0$country, ref="Sweden")
prt_wide <- fast.reshape(prt0, id="id", num="num", varying=c("time","status","cancer"))
prt_time <- subset(prt_wide,  cancer1 & cancer2, select=c(time1, time2, zyg))
tau <- 95
tt <- seq(70, tau, length.out=5) ## Time points to evaluate model in

b0 <- bptwin.time(cancer ~ 1, data=prt0, id="id", zyg="zyg", DZ="DZ", type="cor",
              cens.formula=Surv(time,status==0)~zyg, breaks=tau)
summary(b0)
#> 
#>                Estimate   Std.Err        Z   p-value    
#> (Intercept)   -1.348188  0.026276 -51.3086 < 2.2e-16 ***
#> atanh(rho) MZ  0.735992  0.087838   8.3789 < 2.2e-16 ***
#> atanh(rho) DZ  0.353023  0.068234   5.1737 2.295e-07 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> 
#>  Total MZ/DZ Complete pairs MZ/DZ
#>  1994/3618   997/1809            
#> 
#>                            Estimate 2.5%    97.5%  
#> Tetrachoric correlation MZ 0.62672  0.51081 0.72024
#> Tetrachoric correlation DZ 0.33905  0.21584 0.45164
#> 
#> MZ:
#>                      Estimate 2.5%    97.5%  
#> Concordance          0.03504  0.02779 0.04409
#> Casewise Concordance 0.39458  0.31876 0.47584
#> Marginal             0.08880  0.08086 0.09743
#> Rel.Recur.Risk       4.44351  3.50521 5.38182
#> log(OR)              2.34131  1.87105 2.81157
#> DZ:
#>                      Estimate 2.5%    97.5%  
#> Concordance          0.01952  0.01449 0.02625
#> Casewise Concordance 0.21983  0.16667 0.28415
#> Marginal             0.08880  0.08086 0.09743
#> Rel.Recur.Risk       2.47556  1.81096 3.14016
#> log(OR)              1.23088  0.81020 1.65156
#> 
#>                          Estimate 2.5%    97.5%  
#> Broad-sense heritability 0.57533  0.25790 0.89276
#> 
#> 
#> Event of interest before time 95
```

Liability threshold model with ACE random effects structure

``` r
b1 <- bptwin.time(cancer ~ 1, data=prt0, id="id", zyg="zyg", DZ="DZ", type="ace",
           cens.formula=Surv(time,status==0)~zyg, breaks=tau)
summary(b1)
#> 
#>             Estimate  Std.Err        Z p-value    
#> (Intercept) -2.20664  0.16463 -13.4033  <2e-16 ***
#> log(var(A))  0.43260  0.39149   1.1050  0.2691    
#> log(var(C)) -1.98289  2.52342  -0.7858  0.4320    
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> 
#>  Total MZ/DZ Complete pairs MZ/DZ
#>  1994/3618   997/1809            
#> 
#>                    Estimate 2.5%     97.5%   
#> A                   0.57533  0.25790  0.89276
#> C                   0.05139 -0.20836  0.31114
#> E                   0.37328  0.26874  0.47782
#> MZ Tetrachoric Cor  0.62672  0.51081  0.72024
#> DZ Tetrachoric Cor  0.33905  0.21584  0.45164
#> 
#> MZ:
#>                      Estimate 2.5%    97.5%  
#> Concordance          0.03504  0.02779 0.04409
#> Casewise Concordance 0.39458  0.31876 0.47584
#> Marginal             0.08880  0.08086 0.09743
#> Rel.Recur.Risk       4.44351  3.50520 5.38182
#> log(OR)              2.34131  1.87104 2.81157
#> DZ:
#>                      Estimate 2.5%    97.5%  
#> Concordance          0.01952  0.01449 0.02625
#> Casewise Concordance 0.21983  0.16667 0.28415
#> Marginal             0.08880  0.08086 0.09743
#> Rel.Recur.Risk       2.47556  1.81095 3.14017
#> log(OR)              1.23088  0.81020 1.65156
#> 
#>                          Estimate 2.5%    97.5%  
#> Broad-sense heritability 0.57533  0.25790 0.89276
#> 
#> 
#> Event of interest before time 95
```

## Examples: Twins Concordance for time-to-events Data

``` r

data(prt) ## Prostate data example (sim)

## Bivariate competing risk, concordance estimates
p33 <- bicomprisk(Event(time,status)~strata(zyg)+id(id),
                  data=prt, cause=c(2,2), return.data=1, prodlim=TRUE)
#> Strata 'DZ'
#> Strata 'MZ'

p33dz <- p33$model$"DZ"$comp.risk
p33mz <- p33$model$"MZ"$comp.risk

## Probability weights based on Aalen's additive model (same censoring within pair)
prtw <- ipw(Surv(time,status==0)~country+zyg, data=prt,
            obs.only=TRUE, same.cens=TRUE, 
            cluster="id", weight.name="w")

## Marginal model (wrongly ignoring censorings)
bpmz <- biprobit(cancer~1 + cluster(id), 
                 data=subset(prt,zyg=="MZ"), eqmarg=TRUE)

## Extended liability model
bpmzIPW <- biprobit(cancer~1 + cluster(id),
                    data=subset(prtw,zyg=="MZ"),
                    weights="w")
smz <- summary(bpmzIPW)

## Concordance
plot(p33mz,ylim=c(0,0.1),axes=FALSE, automar=FALSE,atrisk=FALSE,background=TRUE,background.fg="white")
axis(2); axis(1)

abline(h=smz$prob["Concordance",],lwd=c(2,1,1),col="darkblue")
## Wrong estimates:
abline(h=summary(bpmz)$prob["Concordance",],lwd=c(2,1,1),col="lightgray",lty=2)
```

<img src="man/figures/README-prtcomprisk-1.png" alt="" width="50%" />

## Examples: Cox model, Standardization G-computation

We can fit the Cox model and compute many useful summaries, such as
restricted mean survival and stanardized treatment effects
(G-estimation). First estimating the standardized survival

``` r
 data(bmt)
 bmt$time <- bmt$time+runif(408)*0.001
 bmt$event <- (bmt$cause!=0)*1
 dfactor(bmt) <- tcell.f~tcell

 ss <- phreg(Surv(time,event)~tcell.f+platelet+age,bmt) 
 summary(survivalG(ss,bmt,50))
#> G-estimator :
#>       Estimate Std.Err   2.5%  97.5%    P-value
#> risk0   0.6539 0.02708 0.6008 0.7070 9.119e-129
#> risk1   0.5641 0.05973 0.4470 0.6811  3.600e-21
#> 
#> Average Treatment effect: difference (G-estimator) :
#>     Estimate Std.Err    2.5%   97.5% P-value
#> ps0 -0.08982 0.06293 -0.2132 0.03352  0.1535
#> 
#> Average Treatment effect: ratio (G-estimator) :
#> log-ratio: 
#>       Estimate  Std.Err       2.5%      97.5%   P-value
#> ps0 -0.1477619 0.109562 -0.3624994 0.06697567 0.1774462
#> ratio: 
#>      Estimate      2.5%    97.5%
#> ps0 0.8626365 0.6959347 1.069269
#> 
#> Average Treatment effect:  survival-difference (G-estimator) :
#>       Estimate    Std.Err        2.5%     97.5%   P-value
#> ps0 0.08981829 0.06292811 -0.03351854 0.2131551 0.1534889
#> 
#> Average Treatment effect: 1-G (survival)-ratio (G-estimator) :
#> log-ratio: 
#>     Estimate   Std.Err        2.5%     97.5%   P-value
#> ps0 0.230711 0.1504459 -0.06415759 0.5255796 0.1251491
#> ratio: 
#>     Estimate      2.5%    97.5%
#> ps0 1.259495 0.9378572 1.691439

 sst <- survivalGtime(ss,bmt,n=50)
 plot(sst,type=c("survival","risk","survival.ratio")[1])
```

<img src="man/figures/README-coxrmst-1.png" alt="" width="50%" />

## Examples: Cox model IPTW

We can fit the Cox model with inverse probabilty of treatment weights
based on logistic regression. The treatment weights can be
time-dependent and then mutiplicative weights are applied (see details
and vignette).

``` r
data(bmt)
bmt$time <- bmt$time+runif(408)*0.001
bmt$id <- seq_len(nrow(bmt))
bmt$event <- (bmt$cause!=0)*1
dfactor(bmt) <- tcell.f~tcell

fit <- phreg_IPTW(Surv(time,event)~tcell.f+cluster(id),data=bmt,treat.model=tcell.f~platelet+age) 
summary(fit)
#> 
#>    n events
#>  408    248
#> 
#>  408 clusters
#> coefficients:
#>           Estimate      S.E.   dU^-1/2 P-value
#> tcell.f1 -0.108497  0.199556  0.089653  0.5867
#> 
#> exp(coefficients):
#>          Estimate    2.5%  97.5%
#> tcell.f1  0.89718 0.60676 1.3266
head(IC(fit))
#>    tcell.f1
#> 1 -1.639241
#> 2 -1.669074
#> 3 -1.749761
#> 4 -1.745988
#> 5 -1.625416
#> 6 -1.793372
```

## Examples: RMST and RMTL for survival and competing risks

Based on the phreg we can also compute the restricted mean survival time
and years lost (via Kaplan-Meier estimates). The function does it for
all times at once and can be plotted as restricted mean survival or
years lost at the different time horizons

``` r
 data(bmt)
 bmt$time <- bmt$time+runif(408)*0.001
 bmt$event <- (bmt$cause!=0)*1
 dfactor(bmt) <- tcell.f~tcell

 out1 <- phreg(Surv(time,cause!=0)~strata(tcell,platelet),data=bmt)
 
 rm1 <- resmean_phreg(out1, times=c(50))
 summary(rm1)
#>                     Estimate Std.Err  2.5% 97.5%   P-value
#> tcell=0, platelet=0    20.48   1.411 17.72 23.25 9.546e-48
#> tcell=0, platelet=1    28.32   2.196 24.02 32.63 4.698e-38
#> tcell=1, platelet=0    22.75   4.054 14.80 30.69 2.010e-08
#> tcell=1, platelet=1    26.12   4.231 17.82 34.41 6.704e-10
 par(mfrow=c(1, 2))
 plot(rm1,se=1)
 plot(rm1,years.lost=TRUE,se=1)
```

<img src="man/figures/README-unnamed-chunk-2-1.png" alt="" width="50%" />

For competing risks the years lost can be decomposed into different
causes and is based on the integrated Aalen-Johansen estimators for the
different strata

``` r
 ## years.lost decomposed into causes
 drm1 <- cif_yearslost(Event(time,cause)~strata(tcell,platelet),data=bmt,times=50)
 par(mfrow=c(1,2)); plot(drm1,cause=1,se=1); title(main="Cause 1"); plot(drm1,cause=2,se=1); title(main="Cause 2")
```

<img src="man/figures/README-yearslostcause-1.png" alt="" width="50%" />

``` r
 summary(drm1)
#> cause1 
#>                     Estimate Std.Err   2.5% 97.5%   P-value
#> tcell=0, platelet=0    21.37   1.477 18.474 24.26 1.860e-47
#> tcell=0, platelet=1    12.99   2.048  8.972 17.00 2.283e-10
#> tcell=1, platelet=0    12.65   4.090  4.629 20.66 1.989e-03
#> tcell=1, platelet=1    11.81   3.674  4.609 19.01 1.306e-03
#> cause2 
#>                     Estimate Std.Err  2.5% 97.5%   P-value
#> tcell=0, platelet=0    8.148   1.094 6.003 10.29 9.691e-14
#> tcell=0, platelet=1    8.690   1.712 5.333 12.05 3.884e-07
#> tcell=1, platelet=0   14.609   3.730 7.297 21.92 8.994e-05
#> tcell=1, platelet=1   12.075   3.890 4.450 19.70 1.910e-03
```

Computations are again done for all time horizons at once as illustrated
in the plot.

## Examples: Competing risks regression, Binomial Regression

We can fit the logistic regression model at a specific time-point with
IPCW adjustment

``` r
data(bmt); bmt$time <- bmt$time+runif(408)*0.001
# logistic regresion with IPCW binomial regression

out <- binreg(Event(time,cause)~tcell+platelet,bmt,time=50)
summary(out)
#> Regression: outcome = cif, link = logit
#> 
#>    n events
#>  408    160
#> 
#>  408 clusters
#> coeffients:
#>              Estimate   Std.Err      2.5%     97.5% P-value
#> (Intercept) -0.180389  0.126751 -0.428816  0.068038  0.1547
#> tcell       -0.419034  0.345489 -1.096180  0.258112  0.2252
#> platelet    -0.436925  0.240978 -0.909233  0.035383  0.0698
#> 
#> exp(coeffients):
#>             Estimate    2.5%  97.5%
#> (Intercept)  0.83495 0.65128 1.0704
#> tcell        0.65768 0.33415 1.2945
#> platelet     0.64602 0.40283 1.0360
head(IC(out))
#>        [,1]     [,2]     [,3]
#> 1 -2.834074 1.633533 2.520281
#> 2 -2.834074 1.633533 2.520281
#> 3 -2.834074 1.633533 2.520281
#> 4 -2.834074 1.633533 2.520281
#> 5 -2.834074 1.633533 2.520281
#> 6 -2.834074 1.633533 2.520281
 predict(out,data.frame(tcell=c(0,1),platelet=c(1,1)),se=TRUE)
#>        pred         se     lower     upper
#> 1 0.3503926 0.04848720 0.2553577 0.4454275
#> 2 0.2618552 0.06969753 0.1252481 0.3984624
```

## Examples: Brier-score for Binomial Regression

``` r
 bmt$id <- seq_len(nrow(bmt))

 ## --- competing risks CIF/Survival (default) ---
 fit <- brier_binreg(
   Event(time, cause) ~ tcell + platelet + age + cluster(id),
   data = bmt, time = 50,
   rhs = list(small = ~age, full = ~tcell + platelet + age)
 )
 summary(fit)                        ## log scale
#> 
#> Cross-validated Brier score summary  [log scale]
#> Call: brier_binreg(formula = Event(time, cause) ~ tcell + platelet + 
#>     age + cluster(id), data = bmt, time = 50, rhs = list(small = ~age, 
#>     full = ~tcell + platelet + age))
#> Evaluation time(s): 50   Folds: 5   CI level: 95%
#> Estimator: binregStrata  |  IID: block-diagonal delta-method correction
#> 
#> Models:
#>   null (rhs0)        : ~+1
#>   small              : age
#>   full               : tcell + platelet + age
#> 
#> CV Brier scores by model:
#> 
#>   time = 50
#>          model   Brier     SE   lower   upper
#>  null.bbrierCV -1.4156 0.0197 -1.4543 -1.3769
#>          small -1.4450 0.0273 -1.4985 -1.3916
#>           full -1.4364 0.0334 -1.5019 -1.3709
#> -------------------------------------------------------- 
#> 
#> Model comparisons (delta CV Brier):
#> 
#>   time = 50
#>  time model     reference delta.Brier     SE   lower  upper      P
#>    50 small null.bbrierCV     -0.0295 0.0202 -0.0691 0.0102 0.1453
#>    50  full null.bbrierCV     -0.0208 0.0272 -0.0741 0.0324 0.4433
#>    50  full         small      0.0086 0.0200 -0.0305 0.0477 0.6653
#> -------------------------------------------------------- 
#> 
#> Note: use summary(fit, transform = exp) for Brier scores on the original scale.
 summary(fit, transform = exp)       ## Brier scale
#> 
#> Cross-validated Brier score summary  [transformed scale]
#> Call: brier_binreg(formula = Event(time, cause) ~ tcell + platelet + 
#>     age + cluster(id), data = bmt, time = 50, rhs = list(small = ~age, 
#>     full = ~tcell + platelet + age))
#> Evaluation time(s): 50   Folds: 5   CI level: 95%
#> Estimator: binregStrata  |  IID: block-diagonal delta-method correction
#> 
#> Models:
#>   null (rhs0)        : ~+1
#>   small              : age
#>   full               : tcell + platelet + age
#> 
#> CV Brier scores by model:
#> 
#>   time = 50
#>          model  Brier     SE  lower  upper
#>  null.bbrierCV 0.2428 0.0048 0.2334 0.2522
#>          small 0.2357 0.0064 0.2231 0.2483
#>           full 0.2378 0.0079 0.2222 0.2534
#> -------------------------------------------------------- 
#> 
#> Model comparisons (delta CV Brier):
#> 
#>   time = 50
#>  time model     reference delta.Brier     SE   lower  upper      P
#>    50 small null.bbrierCV     -0.0071 0.0048 -0.0164 0.0023 0.1404
#>    50  full null.bbrierCV     -0.0050 0.0065 -0.0177 0.0077 0.4387
#>    50  full         small      0.0020 0.0047 -0.0073 0.0113 0.6666
#> --------------------------------------------------------
```

Consequently, we can also compute Brier-score for RMST and RMTL
regression for survival and competing risks data using the outcome model
specification for the binreg function (see examples).

## Examples: Competing risks regression, Fine-Gray/Logistic link

We can fit the Fine-Gray model and the logit-link competing risks model
(using IPCW adjustment). Starting with the logit-link model

``` r
data(bmt)
bmt$time <- bmt$time+runif(nrow(bmt))*0.01
bmt$id <- 1:nrow(bmt)
## logistic link  OR interpretation
 or=cifreg(Event(time,cause)~strata(tcell)+platelet+age,data=bmt,cause=1)
summary(or)
#> 
#>    n events
#>  408    161
#> 
#>  408 clusters
#> coefficients:
#>           Estimate      S.E.   dU^-1/2 P-value
#> platelet -0.454565  0.235420  0.187997  0.0535
#> age       0.390183  0.097674  0.083636  0.0001
#> 
#> exp(coefficients):
#>          Estimate    2.5%  97.5%
#> platelet  0.63472 0.40012 1.0069
#> age       1.47725 1.21987 1.7889
par(mfrow=c(1,2))
 ## to see baseline 
plot(or)

 # predictions 
nd <- data.frame(tcell=c(1,0),platelet=0,age=0)
pll <- predict(or,nd)
plot(pll)
```

<img src="man/figures/README-cifreg-1.png" alt="" width="50%" />

Similarly, the Fine-Gray model can be estimated using IPCW adjustment

``` r
 ## Fine-Gray model
 fg=cifreg(Event(time,cause)~strata(tcell)+platelet+age,data=bmt,cause=1,propodds=NULL)
 summary(fg)
#> 
#>    n events
#>  408    161
#> 
#>  408 clusters
#> coefficients:
#>           Estimate      S.E.   dU^-1/2 P-value
#> platelet -0.424470  0.180813  0.187823  0.0189
#> age       0.341850  0.079846  0.086279  0.0000
#> 
#> exp(coefficients):
#>          Estimate    2.5%  97.5%
#> platelet  0.65412 0.45893 0.9323
#> age       1.40755 1.20364 1.6460
## baselines

plot(fg)
```

<img src="man/figures/README-finegrary-1.png" alt="" width="50%" />

``` r
nd <- data.frame(tcell=c(1,0),platelet=0,age=0)
pfg <- predict(fg,nd,se=1)
plot(pfg,se=1)
```

<img src="man/figures/README-finegrary-2.png" alt="" width="50%" />

``` r

## influence functions of regression coefficients
head(iid(fg))
#>      platelet           age
#> 1 0.004953183  0.0001246371
#> 2 0.005347617 -0.0022334433
#> 3 0.006066954 -0.0087177952
#> 4 0.006040927 -0.0084153825
#> 5 0.004732081  0.0011837861
#> 6 0.006328440 -0.0121633783
```

and we can get standard errors for predictions based on the influence
functions of the baseline and the regression coefiicients (these are
used in the predict function)

``` r
baseid <- iidBaseline(fg,time=40)
FGprediid(baseid,nd)
#>           pred     se-log     lower     upper
#> [1,] 0.2787353 0.23977631 0.1742184 0.4459538
#> [2,] 0.4505935 0.07265927 0.3907844 0.5195563
```

further G-estimation can be done

``` r
 dfactor(bmt) <- tcell.f~tcell
 fg1 <- cifreg(Event(time,cause)~tcell.f+platelet+age,bmt,cause=1,propodds=NULL)
 summary(survivalG(fg1,bmt,50))
#> G-estimator :
#>       Estimate Std.Err   2.5%  97.5%   P-value
#> risk0   0.4332 0.02749 0.3793 0.4871 6.338e-56
#> risk1   0.2726 0.05862 0.1577 0.3875 3.303e-06
#> 
#> Average Treatment effect: difference (G-estimator) :
#>     Estimate Std.Err   2.5%    97.5% P-value
#> ps0  -0.1605 0.06351 -0.285 -0.03605 0.01149
#> 
#> Average Treatment effect: ratio (G-estimator) :
#> log-ratio: 
#>       Estimate   Std.Err       2.5%       97.5%    P-value
#> ps0 -0.4629861 0.2211724 -0.8964761 -0.02949611 0.03632002
#> ratio: 
#>      Estimate      2.5%     97.5%
#> ps0 0.6294014 0.4080049 0.9709347
```

## Examples: Marginal mean for recurrent events

We can estimate the expected number of events non-parametrically and get
standard errors for this estimator

``` r
data(hfactioncpx12)
dtable(hfactioncpx12,~status)
#> 
#> status
#>    0    1    2 
#>  617 1391  124

gl1 <- recurrentMarginal(Event(entry,time,status)~strata(treatment)+cluster(id),hfactioncpx12,cause=1,death.code=2)
summary(gl1,times=1:5)
#> [[1]]
#>       new.time      mean         se   CI-2.5% CI-97.5% strata
#> 325          1 0.8737156 0.06783343 0.7503858 1.017315      0
#> 555          2 1.5718563 0.09572955 1.3949953 1.771140      0
#> 682          3 2.1184963 0.11385721 1.9066915 2.353829      0
#> 748          4 2.6815219 0.15451005 2.3951619 3.002118      0
#> 748.1        5 2.6815219 0.15451005 2.3951619 3.002118      0
#> 
#> [[2]]
#>       new.time      mean         se   CI-2.5%  CI-97.5% strata
#> 284          1 0.7815557 0.06908585 0.6572305 0.9293989      1
#> 499          2 1.4534055 0.10315606 1.2646561 1.6703258      1
#> 601          3 1.9240624 0.12165771 1.6998008 2.1779119      1
#> 645          4 2.3134997 0.14963892 2.0380418 2.6261880      1
#> 645.1        5 2.3134997 0.14963892 2.0380418 2.6261880      1
plot(gl1,se=1)
```

<img src="man/figures/README-recurrentevents-1.png" alt="" width="50%" />

## Examples: Ghosh-Lin for recurrent events

We can fit the Ghosh-Lin model for the expected number of events
observed before dying (using IPCW adjustment and get predictions)

``` r
data(hfactioncpx12)
dtable(hfactioncpx12,~status)
#> 
#> status
#>    0    1    2 
#>  617 1391  124

gl1 <- recreg(Event(entry,time,status)~treatment+cluster(id),hfactioncpx12,cause=1,death.code=2)
summary(gl1)
#> 
#>     n events
#>  2132   1391
#> 
#>  741 clusters
#> coefficients:
#>             Estimate      S.E.   dU^-1/2 P-value
#> treatment1 -0.110404  0.078656  0.053776  0.1604
#> 
#> exp(coefficients):
#>            Estimate    2.5%  97.5%
#> treatment1  0.89547 0.76754 1.0447

## influence functions of regression coefficients
head(iid(gl1))
#>      treatment1
#> 1 -1.266428e-04
#> 2 -6.112340e-04
#> 3  2.885192e-03
#> 4  1.308207e-03
#> 5  5.404664e-05
#> 6  2.229380e-03
```

and we can get standard errors for predictions based on the influence
functions of the baseline and the regression coefiicients

``` r
 nd=data.frame(treatment=levels(hfactioncpx12$treatment),id=1)
 pfg <- predict(gl1,nd,se=1)
 summary(pfg,times=1:5)
#> Predictions of type 'cumhaz'
#>   Showing subjects: 1, 2
#>   Showing times:    1, 2, 3, 4, 5
#> 
#> -- Subject 1 --
#>  time cumhaz     se  lower  upper
#>     1 0.8573 0.0572 0.7522 0.9771
#>     2 1.5923 0.0882 1.4285 1.7748
#>     3 2.1212 0.1096 1.9169 2.3473
#>     4 2.6354 0.1430 2.3696 2.9311
#>     5 2.6354 0.1430 2.3696 2.9311
#> 
#> -- Subject 2 --
#>  time cumhaz     se  lower  upper
#>     1 0.7677 0.0576 0.6627 0.8894
#>     2 1.4258 0.0950 1.2513 1.6246
#>     3 1.8995 0.1185 1.6809 2.1464
#>     4 2.3600 0.1484 2.0863 2.6695
#>     5 2.3600 0.1484 2.0863 2.6695
 plot(pfg,se=1)
```

<img src="man/figures/README-unnamed-chunk-5-1.png" alt="" width="50%" />

The influence functions of the baseline and regression coefficients at a
specific time-point can be obtained

``` r
baseid <- iidBaseline(gl1,time=2)
dd <- data.frame(treatment=levels(hfactioncpx12$treatment),id=1)
GLprediid(baseid,dd)
#>          pred     se-log    lower    upper
#> [1,] 1.596065 0.05530215 1.432113 1.778786
#> [2,] 1.429231 0.06660096 1.254329 1.628521
```

and G-computation

``` r
 hfactioncpx12$age <- (50+rnorm(741)*4)[hfactioncpx12$id]

 GLout <- recreg(Event(entry,time,status)~treatment+age,data=hfactioncpx12,cause=1,death.code=2)
 summary(GLout)
#> 
#>     n events
#>  2132   1391
#> 
#>  2132 clusters
#> coefficients:
#>              Estimate       S.E.    dU^-1/2 P-value
#> treatment1 -0.1073019  0.0641362  0.0537891  0.0943
#> age         0.0174642  0.0077722  0.0065034  0.0246
#> 
#> exp(coefficients):
#>            Estimate    2.5%  97.5%
#> treatment1  0.89825 0.79215 1.0186
#> age         1.01762 1.00223 1.0332
 summary(survivalG(GLout,hfactioncpx12,time=4))
#> G-estimator :
#>       Estimate Std.Err  2.5% 97.5%    P-value
#> risk0    2.639  0.1210 2.402 2.877 1.763e-105
#> risk1    2.371  0.1172 2.141 2.601  5.667e-91
#> 
#> Average Treatment effect: difference (G-estimator) :
#>    Estimate Std.Err    2.5%  97.5% P-value
#> p2  -0.2686  0.1602 -0.5826 0.0455 0.09374
#> 
#> Average Treatment effect: ratio (G-estimator) :
#> log-ratio: 
#>      Estimate   Std.Err       2.5%      97.5%    P-value
#> p2 -0.1073019 0.0641362 -0.2330065 0.01840274 0.09432102
#> ratio: 
#>     Estimate      2.5%    97.5%
#> p2 0.8982544 0.7921484 1.018573
```

## Examples: Fixed time modelling for recurrent events

We can fit a log-link regression model at 2 years for the expected
number of events observed before dying (using IPCW adjustment)

``` r
data(hfactioncpx12)

e2 <- recregIPCW(Event(entry,time,status)~treatment+cluster(id),hfactioncpx12,cause=1,death.code=2,time=2)
summary(e2)
#>    n events
#>  741   1052
#> 
#>  741 clusters
#> coeffients:
#>              Estimate   Std.Err      2.5%     97.5% P-value
#> (Intercept)  0.452430  0.060814  0.333236  0.571624  0.0000
#> treatment1  -0.078322  0.093560 -0.261696  0.105052  0.4025
#> 
#> exp(coeffients):
#>             Estimate    2.5%  97.5%
#> (Intercept)  1.57213 1.39548 1.7711
#> treatment1   0.92467 0.76974 1.1108
head(iid(e2))
#>            [,1]          [,2]
#> 1  1.959479e-04 -2.266440e-04
#> 2  2.237613e-03 -2.227140e-03
#> 3 -9.349773e-06  1.293789e-03
#> 4 -9.653029e-04  9.653029e-04
#> 5 -1.203962e-04  6.744236e-05
#> 6 -2.861359e-03  2.871831e-03
```

## Examples: Regression for RMST/Restricted mean survival for survival and competing risks using IPCW

RMST can be computed using the Kaplan-Meier (via phreg) and the for
competing risks via the cumulative incidence functions, but we can also
get these estimates via IPCW adjustment and then we can do regression

``` r
 ### same as Kaplan-Meier for full censoring model 
 bmt$int <- with(bmt,strata(tcell,platelet))
 out <- resmeanIPCW(Event(time,cause!=0)~-1+int,bmt,time=30,
                         cens.model=~strata(platelet,tcell),model="lin")
 estimate(out)
#>                        Estimate Std.Err  2.5% 97.5%   P-value
#> inttcell=0, platelet=0    13.61  0.8315 11.98 15.24 3.463e-60
#> inttcell=0, platelet=1    18.90  1.2694 16.42 21.39 3.720e-50
#> inttcell=1, platelet=0    16.19  2.4057 11.48 20.91 1.680e-11
#> inttcell=1, platelet=1    17.77  2.4532 12.96 22.58 4.395e-13
 head(iid(out))
#>          [,1] [,2] [,3] [,4]
#> 1 -0.05340888    0    0    0
#> 2 -0.05342000    0    0    0
#> 3 -0.05341546    0    0    0
#> 4 -0.05344702    0    0    0
#> 5 -0.05341307    0    0    0
#> 6 -0.05343606    0    0    0
 ## same as 
 out1 <- phreg(Surv(time,cause!=0)~strata(tcell,platelet),data=bmt)
 rm1 <- resmean_phreg(out1,times=30)
 summary(rm1)
#>                     Estimate Std.Err  2.5% 97.5%   P-value
#> tcell=0, platelet=0    13.61  0.8314 11.98 15.24 3.413e-60
#> tcell=0, platelet=1    18.90  1.2691 16.42 21.39 3.522e-50
#> tcell=1, platelet=0    16.19  2.4002 11.49 20.90 1.512e-11
#> tcell=1, platelet=1    17.77  2.4418 12.98 22.55 3.420e-13
 
 ## competing risks years-lost for cause 1  
 out1 <- resmeanIPCW(Event(time,cause)~-1+int,bmt,time=30,cause=1,
                       cens.model=~strata(platelet,tcell),model="lin")
 estimate(out1)
#>                        Estimate Std.Err   2.5%  97.5%   P-value
#> inttcell=0, platelet=0   12.103  0.8507 10.436 13.770 6.168e-46
#> inttcell=0, platelet=1    6.883  1.1739  4.582  9.184 4.534e-09
#> inttcell=1, platelet=0    7.260  2.3530  2.648 11.872 2.033e-03
#> inttcell=1, platelet=1    5.779  2.0921  1.679  9.880 5.737e-03
 ## same as 
 drm1 <- cif_yearslost(Event(time,cause)~strata(tcell,platelet),data=bmt,times=30)
 summary(drm1)
#> cause1 
#>                     Estimate Std.Err   2.5%  97.5%   P-value
#> tcell=0, platelet=0   12.103  0.8507 10.436 13.770 6.168e-46
#> tcell=0, platelet=1    6.883  1.1739  4.582  9.184 4.534e-09
#> tcell=1, platelet=0    7.260  2.3530  2.648 11.872 2.033e-03
#> tcell=1, platelet=1    5.779  2.0921  1.679  9.880 5.737e-03
#> cause2 
#>                     Estimate Std.Err  2.5%  97.5%   P-value
#> tcell=0, platelet=0    4.291  0.6160 3.084  5.499 3.267e-12
#> tcell=0, platelet=1    4.214  0.9055 2.439  5.988 3.267e-06
#> tcell=1, platelet=0    6.546  1.9699 2.686 10.407 8.896e-04
#> tcell=1, platelet=1    6.452  2.0812 2.373 10.532 1.933e-03
```

## Examples: Average treatment effects (ATE) for survival or competing risks

We can compute ATE for survival or competing risks data for the
probabilty of dying

``` r
 bmt$event <- bmt$cause!=0; dfactor(bmt) <- tcell~tcell
 brs <- binregATE(Event(time,cause)~tcell+platelet+age,bmt,time=50,cause=1,
      treat.model=tcell~platelet+age)
 summary(brs)
#> Regression: outcome = cif, link = logit
#> 
#>    n events
#>  408    160
#> 
#>  408 clusters
#> coeffients:
#>              Estimate   Std.Err      2.5%     97.5% P-value
#> (Intercept) -0.199027  0.130985 -0.455753  0.057698  0.1286
#> tcell1      -0.637878  0.356670 -1.336939  0.061183  0.0737
#> platelet    -0.344104  0.246032 -0.826318  0.138110  0.1619
#> age          0.437366  0.107272  0.227117  0.647615  0.0000
#> 
#> exp(coeffients):
#>             Estimate    2.5%  97.5%
#> (Intercept)  0.81953 0.63397 1.0594
#> tcell1       0.52841 0.26265 1.0631
#> platelet     0.70886 0.43766 1.1481
#> age          1.54862 1.25498 1.9110
#> 
#> Average Treatment effects (G-formula) :
#>             Estimate    Std.Err       2.5%      97.5% P-value
#> treat0     0.4287982  0.0275146  0.3748705  0.4827259  0.0000
#> treat1     0.2898452  0.0659015  0.1606807  0.4190098  0.0000
#> treat:1-0 -0.1389529  0.0717718 -0.2796231  0.0017173  0.0529
#> 
#> Average Treatment effects (double robust) :
#>            Estimate   Std.Err      2.5%     97.5% P-value
#> treat0     0.428209  0.027617  0.374082  0.482337  0.0000
#> treat1     0.250336  0.064791  0.123349  0.377324  0.0001
#> treat:1-0 -0.177873  0.070146 -0.315357 -0.040389  0.0112
 head(brs$riskDR.iid)
#>         iidriskDR     iidriskDR
#> [1,] -0.001159038 -3.525017e-05
#> [2,] -0.001201103  7.613035e-05
#> [3,] -0.001326528  3.362363e-04
#> [4,] -0.001320387  3.250279e-04
#> [5,] -0.001140786 -9.095776e-05
#> [6,] -0.001398301  4.597740e-04
 head(brs$riskG.iid)
#>          iidriskG      iidriskG
#> [1,] -0.001190753 -0.0001528432
#> [2,] -0.001242458  0.0001088942
#> [3,] -0.001355310  0.0006916005
#> [4,] -0.001350722  0.0006676847
#> [5,] -0.001164517 -0.0002838559
#> [6,] -0.001404163  0.0009471771
```

or the the restricted mean survival or years-lost to cause 1

``` r
 out <- resmeanATE(Event(time,event)~tcell+platelet,data=bmt,time=40,treat.model=tcell~platelet)
 summary(out)
#> Regression: outcome = rmst, link = exp
#> 
#>    n events
#>  408    241
#> 
#>  408 clusters
#> coeffients:
#>              Estimate   Std.Err      2.5%     97.5% P-value
#> (Intercept)  2.852850  0.062472  2.730408  2.975293  0.0000
#> tcell1       0.021472  0.122889 -0.219385  0.262329  0.8613
#> platelet     0.303356  0.090731  0.125526  0.481185  0.0008
#> 
#> exp(coeffients):
#>             Estimate     2.5%  97.5%
#> (Intercept) 17.33713 15.33914 19.595
#> tcell1       1.02170  0.80301  1.300
#> platelet     1.35440  1.13375  1.618
#> 
#> Average Treatment effects (G-formula) :
#>           Estimate  Std.Err     2.5%    97.5% P-value
#> treat0    19.26472  0.95910 17.38493 21.14452  0.0000
#> treat1    19.68284  2.22796 15.31612 24.04956  0.0000
#> treat:1-0  0.41812  2.41076 -4.30688  5.14313  0.8623
#> 
#> Average Treatment effects (double robust) :
#>           Estimate  Std.Err     2.5%    97.5% P-value
#> treat0    19.28378  0.95791 17.40631 21.16126  0.0000
#> treat1    20.34794  2.54088 15.36792 25.32797  0.0000
#> treat:1-0  1.06416  2.70959 -4.24654  6.37486  0.6945
 head(out$riskDR.iid)
#>        iidriskDR   iidriskDR
#> [1,] -0.05142861 0.005886916
#> [2,] -0.05143624 0.005886916
#> [3,] -0.05143313 0.005886916
#> [4,] -0.05145479 0.005886916
#> [5,] -0.05143149 0.005886916
#> [6,] -0.05144727 0.005886916
 head(out$riskG.iid)
#>         iidriskG    iidriskG
#> [1,] -0.05185575 -0.01866173
#> [2,] -0.05186345 -0.01866399
#> [3,] -0.05186031 -0.01866307
#> [4,] -0.05188215 -0.01866948
#> [5,] -0.05185865 -0.01866258
#> [6,] -0.05187456 -0.01866725

 out1 <- resmeanATE(Event(time,cause)~tcell+platelet,data=bmt,cause=1,time=40,
                    treat.model=tcell~platelet)
 summary(out1)
#> Regression: outcome = rmtl, link = exp
#> 
#>    n events
#>  408    157
#> 
#>  408 clusters
#> coeffients:
#>              Estimate   Std.Err      2.5%     97.5% P-value
#> (Intercept)  2.806168  0.069617  2.669722  2.942615  0.0000
#> tcell1      -0.374440  0.247758 -0.860036  0.111156  0.1307
#> platelet    -0.491650  0.164934 -0.814916 -0.168385  0.0029
#> 
#> exp(coeffients):
#>             Estimate     2.5%   97.5%
#> (Intercept) 16.54639 14.43595 18.9654
#> tcell1       0.68767  0.42315  1.1176
#> platelet     0.61162  0.44268  0.8450
#> 
#> Average Treatment effects (G-formula) :
#>           Estimate  Std.Err     2.5%    97.5% P-value
#> treat0    14.53028  0.95691 12.65478 16.40578   0.000
#> treat1     9.99210  2.37794  5.33143 14.65278   0.000
#> treat:1-0 -4.53818  2.57488 -9.58485  0.50849   0.078
#> 
#> Average Treatment effects (double robust) :
#>             Estimate    Std.Err       2.5%      97.5% P-value
#> treat0     14.512229   0.957864  12.634851  16.389608  0.0000
#> treat1      9.362218   2.416828   4.625321  14.099114  0.0001
#> treat:1-0  -5.150012   2.597684 -10.241379  -0.058645  0.0474
```

Here event is 0/1 thus leading to restricted mean and cause taking the
values 0,1,2 produces regression for the years lost due to cause 1.

## Examples: While Alive estimands for recurrent events

We consider an RCT and aim to describe the treatment effect via while
alive estimands

``` r
data(hfactioncpx12)

dtable(hfactioncpx12,~status)
#> 
#> status
#>    0    1    2 
#>  617 1391  124
dd <- WA_recurrent(Event(entry,time,status)~treatment+cluster(id),hfactioncpx12,time=2,death.code=2)
summary(dd)
#> While-Alive summaries:  
#> 
#> RMST,  E(min(D,t)) 
#>            Estimate Std.Err  2.5% 97.5% P-value
#> treatment0    1.859 0.02108 1.817 1.900       0
#> treatment1    1.924 0.01502 1.894 1.953       0
#>  
#>                           Estimate Std.Err    2.5%    97.5% P-value
#> [treatment0] - [treat.... -0.06517 0.02588 -0.1159 -0.01444  0.0118
#> mean events, E(N(min(D,t))): 
#>            Estimate Std.Err  2.5% 97.5%   P-value
#> treatment0    1.572 0.09573 1.384 1.759 1.375e-60
#> treatment1    1.453 0.10315 1.251 1.656 4.376e-45
#>  
#>                           Estimate Std.Err    2.5%  97.5% P-value
#> [treatment0] - [treat....   0.1185  0.1407 -0.1574 0.3943     0.4
#> _______________________________________________________ 
#> Ratio of means E(N(min(D,t)))/E(min(D,t)) 
#>    Estimate Std.Err   2.5%  97.5%   P-value
#> p1   0.8457 0.05264 0.7425 0.9488 4.411e-58
#> p2   0.7555 0.05433 0.6490 0.8619 5.963e-44
#>  
#>             Estimate Std.Err     2.5%  97.5% P-value
#> [p1] - [p2]  0.09022 0.07565 -0.05805 0.2385   0.233
#> _______________________________________________________ 
#> Mean of Events per time-unit E(N(min(D,t))/min(D,t)) 
#>        Estimate Std.Err   2.5%  97.5%   P-value
#> treat0   1.0725  0.1222 0.8331 1.3119 1.645e-18
#> treat1   0.7552  0.0643 0.6291 0.8812 7.508e-32
#>  
#>                     Estimate Std.Err    2.5%  97.5% P-value
#> [treat0] - [treat1]   0.3173  0.1381 0.04675 0.5879 0.02153

dd <- WA_recurrent(Event(entry,time,status)~treatment+cluster(id),hfactioncpx12,time=2,
           death.code=2,trans=.333)
summary(dd,type="log")
#> While-Alive summaries, log-scale:  
#> 
#> RMST,  E(min(D,t)) 
#>            Estimate  Std.Err   2.5%  97.5% P-value
#> treatment0   0.6199 0.011340 0.5977 0.6421       0
#> treatment1   0.6543 0.007807 0.6390 0.6696       0
#>  
#>                           Estimate Std.Err     2.5%     97.5% P-value
#> [treatment0] - [treat.... -0.03446 0.01377 -0.06145 -0.007478 0.01231
#> mean events, E(N(min(D,t))): 
#>            Estimate Std.Err   2.5%  97.5%   P-value
#> treatment0   0.4523 0.06090 0.3329 0.5716 1.119e-13
#> treatment1   0.3739 0.07097 0.2348 0.5130 1.376e-07
#>  
#>                           Estimate Std.Err    2.5%  97.5% P-value
#> [treatment0] - [treat....  0.07835 0.09352 -0.1049 0.2616  0.4022
#> _______________________________________________________ 
#> Ratio of means E(N(min(D,t)))/E(min(D,t)) 
#>            Estimate Std.Err    2.5%    97.5%   P-value
#> treatment0  -0.1676 0.06224 -0.2896 -0.04563 7.081e-03
#> treatment1  -0.2804 0.07192 -0.4214 -0.13947 9.651e-05
#>  
#>                           Estimate Std.Err     2.5%  97.5% P-value
#> [treatment0] - [treat....   0.1128 0.09511 -0.07361 0.2992  0.2356
#> _______________________________________________________ 
#> Mean of Events per time-unit E(N(min(D,t))/min(D,t)) 
#>        Estimate Std.Err    2.5%   97.5%   P-value
#> treat0  -0.3833 0.04939 -0.4801 -0.2865 8.487e-15
#> treat1  -0.5380 0.05666 -0.6491 -0.4270 2.191e-21
#>  
#>                     Estimate Std.Err     2.5%  97.5% P-value
#> [treat0] - [treat1]   0.1548 0.07517 0.007459 0.3021 0.03948
```

## Examples: Aalen-Johansen for non-markov situation: State-occupation and expected-stay

We estimate state occupation probabilies and length of expected stay
using the Aalen-Johansen estimator with robust standard errors. The
standard errors thus hold both for the markov or non-markov case

``` r
d <- simulate_illness_death(300, csize = 2, seed = 1)
head(d, 8)
#>     id cluster from to    tstart     tstop status
#> 1    1       1    H  I  0.000000  7.551818      1
#> 301  1       1    I  D  7.551818 19.018430      1
#> 2    2       1    H  I  0.000000 11.816428      1
#> 302  2       1    I  I 11.816428 13.898053      0
#> 3    3       2    H  I  0.000000  1.457067      1
#> 303  3       2    I  D  1.457067  1.709575      1
#> 4    4       2    H  I  0.000000  1.397953      1
#> 304  4       2    I  D  1.397953  6.623875      1

fit <- aalen_johansen(Event(tstart, tstop, status) ~ trans(from, to) + cluster(cluster),
                      data = d, times = c(5, 10, 20))
fit
#> Aalen-Johansen estimate, 3 states, 371 transition times
#> 470 rows, 150 clusters (robust variance by cluster )
#> Observed transitions (counts; from rows, to columns):
#>     to
#> from H   I   D
#>    H 0 170  84
#>    I 0   0 117
#>    D 0   0   0
#> Start distribution: H=1, I=0, D=0 
#> Robust covariance available at times: 5 10 20 
#>   use summary(fit), pstate_at(), rmst_at(), vcov(fit), aj_lincomb(fit, a)

summary(fit)
#> Aalen-Johansen estimate with robust standard errors
#> 470 rows, 150 clusters (variance by cluster )
#> Start distribution: H=1, I=0, D=0 
#> 
#> Observed transitions (from rows, to columns):
#>     to
#> from H   I   D
#>    H 0 170  84
#>    I 0   0 117
#>    D 0   0   0
#> 
#> State occupation probabilities P(0,t), 95% pointwise intervals (cloglog)
#>    H                    I                    D                   
#> 5  0.493 (0.434, 0.550) 0.223 (0.178, 0.271) 0.283 (0.234, 0.334)
#> 10 0.215 (0.167, 0.268) 0.270 (0.218, 0.324) 0.515 (0.453, 0.573)
#> 20 0.035 (0.012, 0.077) 0.112 (0.067, 0.170) 0.853 (0.783, 0.902)
#> 
#> Expected time in state up to t, 95% pointwise intervals
#>    H                 I                 D                 
#> 5  3.61 (3.41, 3.81) 0.65 (0.50, 0.80) 0.74 (0.58, 0.91) 
#> 10 5.32 (4.91, 5.73) 1.95 (1.64, 2.27) 2.73 (2.34, 3.12) 
#> 20 6.14 (5.53, 6.75) 4.04 (3.45, 4.64) 9.82 (9.02, 10.61)
```
