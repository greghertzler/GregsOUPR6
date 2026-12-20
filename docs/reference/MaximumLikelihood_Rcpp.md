# MaximumLikelihood_Rcpp functions to estimate an Ornstein-Uhlenbeck Process

Calculations for the R6 class 'MaximumLikelihood', with sequential and
parallel processing.

## Usage

``` r
RcppOUPMLLogLikelihood(tau,z,rho,mu,sigma)

RcppOUPMLNMStart(tau,z,rhor,mur,sigmar,rhos,mus,sigmas)

RcppOUPMLNelderMead(tau,z,theta,steps)

RcppOUPMLGoodnessOfFit(tau,z,theta)

RcppOUPMLLikelihoodRatioTest(alpha,lnL,lnLr,m)
```

## Arguments

- tau:

  vector of times

- z:

  vector of states

- rho:

  rate parameter 0\<=rho\<inf

- mu:

  location parameter -inf\<mu\<inf

- sigma:

  scale parameter -inf\<sigma\<inf

- rhor:

  optional constant to fix the rate parameter 0\<=rhor\<inf

- mur:

  optional constant to fix the location parameter -inf\<mur\<inf

- sigmar:

  optional constant to fix scale parameter -inf\<sigmar\<inf

- rhos:

  optional starting value for the rate parameter 0\<=rhos\<inf

- mus:

  optional starting value for the location parameter -inf\<mus\<inf

- sigmas:

  optional starting value the scale parameter -inf\<sigmas\<inf

- theta:

  vector with rho,mu,sigma,vsigma,alpha,lnL,k,m1

- steps:

  vector of 0's or 1's, 0 for fixed, 1 for variable

- alpha:

  identifies the distribution of lnL 0.5\<alpha\<1

- lnL:

  log likelihood of estimates lnL\<0

- lnLr:

  the log likelihood for restricted parameters lnLr\<=lnL

- m:

  number of times t in the data set

## Value

logL(5) \<- RcppOUPMLLogLikelihood()

start(2,4) \<- RcppOUPMLNMStart()

theta(3) \<- RcppOUPMLNelderMead()

gof(3,10) \<- RcppOUPMLGoodnessOfFit()

lrt(2) \<- RcppOUPMLLikelihoodRatioTest()

## Notes on Values

Return values are vectors and matrices allocated in Rcpp. The dimensions
are shown for information. Of course, do not include them in R calls.
For example:

    logL <- RcppOUPMLLogLikelihood(tau,z,rho,mu,sigma)

The return value:

    logL(5)

is a vector containing vsigma, alpha, LogLikelihood, NA and m-1, subset
in R as:

    logL <- RcppOUPMLLogLikelihood(tau,z,rho,mu,sigma)
    vsigma <- logL[1]
    alpha <- logL[2]
    lnL <- logL[3]
    k <- logL[4]
    m1 <- logL[5]

The return value:

    nmstart(2,4)

is a matrix containing the starting theta, starting steps, length of tau
and number of non-zero steps. Each non-zero step identifies a free
parameter in theta. Subset in R as:

    nmstart <- RcppOUPMLNMStart(tau,z,rhor,mur,sigmar,rhos,mus,sigmas)
    thetas <- nmstart[1,1:3]
    stepss <- nmstart[2,1:3]
    m <- nmstart[1,4]
    nk <- nmstart[2,4]

The return value:

    theta(3)

is a vector containing the estimated parameters, subset in R as:

    nm <- RcppOUPMLNelderMead(tau,z,theta,steps)
    rho <- nm[1]
    mu <- nm[2]
    sigma <- nma[3]

The return value:

    gof(3,10)

is a matrix containing three row vectors. The estimates for comparison
are in row 0. The Invariant estimates are in row 1 and the Scaled
Brownian Motion estimates are in row 2. The last column contains the R2
and P values. In R, the results are combined into five lists:

    gof <- RcppOUPMLGoodnessOfFit(tau,z,theta)
    theta_e <- list(rho=gof[1,1],mu=gof[1,2],sigma=gof[1,3],vsigma=gof[1,4],alpha=gof[1,5],lnL=gof[1,6],k=gof[1,7],m1=gof[1,8])
    theta_i <- list(rhor=gof[2,1],mu=gof[2,2],sigma=gof[2,3],vsigma=gof[2,4],alphar=gof[2,5],lnLr=gof[2,6],kr=gof[2,7],m1=gof[2,8])
    theta_s <- list(rhor=gof[3,1],mur=gof[3,2],sigma=gof[3,3],vsigma=gof[3,4],alphar=gof[3,5],lnLr=gof[3,6],kr=gof[3,7],m1=gof[3,8])
    Inv <- list(R2=gof[2,9],PVal=gof[2,10])
    SBM <- list(R2=gof[3,9],Pval=gof[3,10])

The return value:

    lrt(2)

is a vector containing R2 and Pval, subset in R as:

    lrt <- RcppOUPMLLikelihoodRatioTest(lnL,alpha,m,lnLr)
    R2 <- lrt[1]
    PVal <- lrt[2]

## Discussion

First, maximum likelihood estimation was implemented in R6 as a
single-threaded application. Then the R6 code was translated into Rcpp
sequential code and, where possible, into RcppParallel code. The
Nelder-Mead algorithm and the Likelihood Ratio Test are hopelessly
sequential. The Goodness of Fit test is amenable to parallel processing.
Parallel routines were coded, but executed slower than the sequential
versions. Therefore, the only function with parallel processing is the
Log Likelihood. The R6 single-threaded code was archived.

Below are microbenchmark median times for estimating the
Ornstein-Uhlenbeck Process with 19,312 observations on an i7 CPU with 12
threads running at a maximum speed of 4.5 GHz.

    Unit: milliseconds             R6      R6+      R6+Rcpp+
              function  single-thread     Rcpp  RcppParallel
    --------------------------------------------------------
             Estimates        3951.54  2561.28       2273.58

R6 single-thread takes almost 4 seconds. R6+Rcpp, with sequential
processing for both the Nelder-Mead algorithm and the Log Likelihood
function, calculates 1.5 times faster. R6+Rcpp+RcppParallel, with
parallel processing of the Log Likelihood function, calculates 1.1 times
faster than R6+Rcpp and 1.7 times faster than R6 single-thread.

RccpParallel uses Intel's Threading Building Blocks (TBB) on the CPU.
Unlike parallel processing on a GPU or accelerator, there is less
overhead. On small problems, both the parallel and sequential code
calculate within a clock tick. On large problems parallel processing may
be faster.

Here are microbenchmark median times for the data set with 19,312
observations by number of threads:

    Unit: milliseconds
               threads  Estimates  threads  Estimates
    -------------------------------------------------
                     1    3075.44        7    2131.54
                     2    2642.89        8    2050.80
                     3    2537.62        9    2251.44
                     4    2259.63       10    2159.32
                     5    2242.52       11    2247.47
                     6    2413.20       12    2273.58

With one thread, RcppParallel reverts to sequential processing, but is
slower than Rcpp alone. There is little gain to RcppParallel for this
problem.

Estimation could be tweaked by using the RcppParallel commands:

     library(RcppParallel)
     defaultNumThreads()
     setThreadOptions(numThreads=2)

RcppParallel is an optional package. If it is installed, it will be
used. Function RcppParallelInstalled() will enquire whether code is
compiled with RcppParallel or has fallen back to Rcpp.

## From the Console

These functions are available in R, the RStudio console and RShiny apps.
For example, an estimation of unrestricted parameters would be:

    df <- OUPDataRead("OUP_Convergence")
    tau <- df[[1]]
    z <- df[[2]]
    nmstart <- RcppOUPMLNMStart(tau,z)
    thetas <- nmstart[1,1:3]
    steps <- nmstart[2,1:3]
    theta <- RcppOUPMLNelderMead(tau,z,thetas,steps)

Good starting values are calculated from the data in RcppOUPMLNMStart(),
or starting values can be chosen some other way. Both thetas and steps
are called by reference and modified within RcppOUPMLNelderMead().
Calling RcppOUPMLNelderMead() again, will start from where it left off
with thetas and steps. This can be used to iterate over similar data
sets without calling RcppOUPMLNMStart() each time.

Sequential calculations are reproducible, but parallel calculations are
not. Two runs of the same problem will agree to about 12 significant
digits, but disagree thereafter. For exact arithmetic, order doesn't
matter. For floating-point arithmetic, it does. For example, a Log
Likelihood is rounded to 15 digits as Log Likelihoods for each
observation are added. Changing the order changes the rounding and may
give slightly different answers. Intel's Threading Building Blocks (TBB)
determines the order.

Potentially, the Rcpp functions could be imported into other packages.
