###############################################################################
## 03-simulation-n20.R
##
## Simulation scenario with K = 100 clusters of size n = 20 for the marginal
## promotion time cure model.
##
## The cluster is split into three dependence blocks: the first five subjects
## are exchangeable, the next ten are exchangeable among themselves and the
## last five follow an AR(1) pattern. The association matrices of the cure
## indicators and of the latent variables that generate the failure times are
## built from corr1 and corr2 respectively, so the working correlation of the
## fitted model is misspecified.
##
## Running this script leaves the object `data` in the workspace:
##   data$Y      replication x (K * n) matrix of follow-up times
##   data$delta  replication x (K * n) matrix of event indicators
##   data$Z      list of length replication, each a (K * n) x 3 covariate
##               matrix ordered by cluster
##   data$RC     realised right-censoring rate
##   data$CR     realised cure rate
##
## Only the block sizes, n and the scenario settings differ from
## 02-simulation-n10.R.
###############################################################################

remove(list = ls())

library(Matrix)
library(miscTools)
library(maxLik)     # solve MLE
library(nleqslv)
library("foreign")
library(numDeriv)   # Hessian matrix
library(MASS)
library(foreach)
library(doParallel)
library(bootstrap)
library(boot)
library(survival)
library(mvtBinaryEP)
library(survival)
library(qif)
library(MASS)

## ---------------------------------------------------------------------------
## Helpers
## ---------------------------------------------------------------------------

## Split a matrix into a list of its rows
Transform2 <- function(x) {

  r.num = nrow(x)
  y = list()

  for (r in 1:r.num) {
    y[[r]] = x[r, ]
  }

  return(y)
}

## ---------------------------------------------------------------------------
## Data generation
## ---------------------------------------------------------------------------

## Simulate `replication` data sets. Each call draws a new set of covariates,
## cure indicators, failure times and censoring times, and returns them
## stacked over replications.
GetSimltData = function(replication) {

  ## One data set
  GetRandom <- function() {

    ## Tune nu until the average cure rate matches CureR
    repeat {

      mar_var <- 1
      ## Equicorrelation matrix, kept from the original script
      ar1_cor <- function(n, r) {
        exponent <- abs(matrix(1:n - 1, nrow = n, ncol = n, byrow = TRUE) - (1:n - 1))
        r^exponent
      }

      ## Association matrix of the cure indicators: an exchangeable block of
      ## five, an exchangeable block of ten and an AR(1) block of five
      exc_block <- matrix(corr1, 5, 5)
      exc_block1 <- matrix(corr1, 10, 10)
      diag(exc_block) <- 1
      diag(exc_block1) <- 1
      ar_block <- toeplitz(corr1^(0:4))
      r1 <- as.matrix(bdiag(exc_block, exc_block1, ar_block))

      ## Association matrix of the latent variables that generate the failure
      ## times, with the same block structure but correlation corr2
      exc_block <- matrix(corr2, 5, 5)
      exc_block1 <- matrix(corr2, 10, 10)
      diag(exc_block) <- 1
      diag(exc_block1) <- 1
      ar_block <- toeplitz(corr2^(0:4))
      r2 <- as.matrix(bdiag(exc_block, exc_block1, ar_block))

      ## Covariance of the latent normal variables behind the covariates
      rz = matrix(0.7, n, n); diag(rz) <- 1

      ## Cure indicators per cluster, and the covariate array
      icr = matrix(0, K, n)
      Z <- array(0, c(n, length(beta.true), K))

      for (g in 1:K)
      {

        ## The association model accepts a cluster only if the draw succeeds
        repeat {
          Zg <- matrix(1, nrow = n, ncol = length(beta.true))
          Z0 = 1

          ## Binary covariate: sign of a latent normal variable
          mnorm1 <- mvrnorm(n = 1, mu = rep(0, n), Sigma = rz)
          Z1 <- as.numeric(mnorm1 >= 0)
          ## Continuous covariate: normal cdf of a latent normal variable,
          ## shifted by nu to control the cure rate
          mnorm2 <- mvrnorm(n = 1, mu = rep(0, n), Sigma = rz)
          Z2 <- pnorm(mnorm2, 0, 1) + nu
          Zg[, 1] <- Z0
          Zg[, 2] <- Z1; Zg[, 3] <- Z2

          ## Cure probability implied by the promotion time model
          p = exp(-exp(Zg %*% beta.true))
          ## Exchangeable Bernoulli draw with association matrix r1
          icr1 = try(ep(mu = p, R = r1, n = n, nRep = 1)$y[1, ], silent = TRUE)
          if (is(icr1, "try-error") == FALSE)
            break
        }

        attributes(icr1)$names <- NULL

        icr[g, ] = icr1

        Z[, , g] = Zg

      }
      ## Report the current cure rate and stop once it is close enough
      print(c("nu", nu, mean(icr)))
      if (abs(mean(icr) - CureR) < 0.005) {
        print(c("nu", nu))
        break
      }

    }

    ## Failure times: invert the survival function at a uniform draw
    tt = matrix(0, K, n)

    for (i in 1:K)
    {
      icr11 <- icr[i, ]

      ## Latent variable that carries the within-cluster dependence
      mnorm <- mvrnorm(n = 1, mu = rep(0, n), Sigma = r2)

      x = Z[, , i]
      u = pnorm(mnorm, 0, 1) * (1 - exp(-exp(x %*% beta.true)))

      ## Cured subjects are assigned an infinite time and censored below;
      ## the others are obtained by solving S(t | x) = u on [0, tau]
      for (m in 1:n) {
        if (icr11[m] == 0) {
          tt[i, m] = uniroot(function(t) { 1 - exp(-F_0(t) * exp(x[m, ] %*% beta.true)) - u[m] }, c(0, tau))$root
          if (tt[i, m] == 0) tt[i, m] <- 1e-8
        } else { tt[i, m] <- Inf }
      }

    }

    ## Stack the times in cluster order and stack the covariates accordingly
    t1 = as.vector(t(tt))
    xxx = apply(Z, 2, rbind)

    ## Resample the censoring times until the censoring rate matches CenR
    repeat {
      censor <- runif(K * n, 1e-8, c0)
      t2 = pmin(t1, censor)
      c1 <- rep(0, times = K * n)
      c1[t1 <= censor] <- 1
      print(c(c0, 1 - mean(c1)))
      if (abs(1 - mean(c1) - CenR) < 0.005) {
        print(c("c0", c0))
        break
      }
    }
    print(1 - mean(c1))
    return(list(Y = t2, delta = c1, Z = xxx))
  }

  ## Storage over the replications
  Y = matrix(0, nrow = replication, ncol = K * n)
  delta = matrix(0, nrow = replication, ncol = K * n)
  Z = vector("list", replication)

  for (i in 1:replication) {
    temp = GetRandom()
    Y[i, ] = temp$Y
    delta[i, ] = temp$delta
    Z[[i]] = temp$Z
  }

  ## Realised right-censoring rate
  RC = apply(delta, 1, function(x) sum(x == 0) / length(x))
  RC = mean(RC)

  ## Realised cure rate
  temp = NULL
  for (i in 1:replication) {
    CR = mean(exp(-exp(Z[[i]] %*% beta.true)))
    temp[i] = CR
  }
  CR = mean(temp)

  print(replication)
  return(list(Y = Y, delta = delta, Z = Z, RC = RC, CR = CR))
}
###############################################################################


## ---------------------------------------------------------------------------
## main progress
## ---------------------------------------------------------------------------

## True regression coefficients
beta.true <- matrix(c(-0.5, 1, 1))

## Cure rate, censoring rate and the shift of the continuous covariate;
## exactly one of the three settings below is active at a time
#CureR <- 0.1; CenR <- 0.15; nu <- 0.7
#CureR <- 0.4; CenR <- 0.45; nu <- -0.5
CureR <- 0.85; CenR <- 0.87; nu <- -2.5

c0 <- 3
## Dependence: (0, 0) independent, (0.2, 0.4) moderate, (0.4, 0.8) strong
corr1 <- 0.4
corr2 <- 0.8
K <- 100
n <- 20                 # cluster size
tau <- 1.5
replication <- 1000


## Cumulative baseline hazard of the promotion time
F_0 = function(t) {
  f = (1 - exp(-2 * t)) / (1 - exp(-2 * tau)) * ifelse(0 <= t & t <= tau, 1, 0)
  return(f)
}

## Get Data
data = GetSimltData(replication)   # Y and delta are replication * (K * n); Z[[r]] is (K * n) * 3


data$CR; data$RC

## Scenario: K = 100, n = 20, three dependence blocks (5 + 10 + 5), strong
## dependence, high cure rate