###############################################################################
## 04-gee-qif.R
##
## Comparators for the simulation study: GEE under an independence, an
## exchangeable and an AR(1) working correlation structure, and QIF under an
## exchangeable and an AR(1) structure.
##
## The script reads the simulated data set `data` produced by
## 02-simulation-n10.R or 03-simulation-n20.R and the estimating functions of
## 01-functions.R, and reports for each estimator
##   * the bias of the regression coefficients,
##   * the mean of the sandwich variance estimates,
##   * the empirical variance of the estimates,
##   * the coverage probability of the 95% confidence intervals,
##   * the mean squared error.
##
## Averaging is over the `replication` data sets; the true coefficients are
## beta = (-0.5, 1, 1).
###############################################################################

library(MASS)

## ---------------------------------------------------------------------------
## GEE, independence working correlation
## ---------------------------------------------------------------------------
beta <- c(0, 0, 0)
id <- rep((1:K), each = n)
eps <- 1e-6
corstr <- 'independence'
itermax <- 500

geebeta = matrix(0, replication, 3)
baseFF <- list()

for (i in 1:replication) {
  print(i)
  GE = geq(data$Y[i, ], data$delta[i, ], data$Z[[i]], beta, id, eps, corstr, itermax)
  geebeta[i, ] = rbind(GE$beta[1, ], GE$beta[2, ], GE$beta[3, ])
  ## Estimated cumulative baseline hazard, re-used by the LARS procedure
  baseFF[[i]] = GE$baseFF
}
mean(geebeta[, 1])
mean(geebeta[, 2])
mean(geebeta[, 3])

#### GEE variance
geevar = matrix(0, replication, 3)
geeCI1 = matrix(0, replication, 2)
geeCI2 = matrix(0, replication, 2)
geeCI3 = matrix(0, replication, 2)

for (i in 1:replication) {
  beta <- geebeta[i, ]
  V = vargee(data$Y[i, ], data$delta[i, ], data$Z[[i]], id, beta, corstr)
  geevar[i, ] = c(V$var_beta)
  geeCI1[i, ] = c(geebeta[i, 1] - 1.96 * (V$sd_beta[1]), geebeta[i, 1] + 1.96 * (V$sd_beta[1]))
  geeCI2[i, ] = c(geebeta[i, 2] - 1.96 * (V$sd_beta[2]), geebeta[i, 2] + 1.96 * (V$sd_beta[2]))
  geeCI3[i, ] = c(geebeta[i, 3] - 1.96 * (V$sd_beta[3]), geebeta[i, 3] + 1.96 * (V$sd_beta[3]))
}


## Bias: average estimate minus the true value
mean(geebeta[, 1]) - (-0.5)
mean(geebeta[, 2]) - 1
mean(geebeta[, 3]) - 1

## Variance: mean of the sandwich estimates, then empirical variance
mean(geevar[, 1])
mean(geevar[, 2])
mean(geevar[, 3])
var(geebeta[, 1])
var(geebeta[, 2])
var(geebeta[, 3])


## Coverage probability of the 95% confidence intervals
sum(geeCI1[, 1] < -0.5 & geeCI1[, 2] > -0.5) / replication
sum(geeCI2[, 1] < 1 & geeCI2[, 2] > 1) / replication
sum(geeCI3[, 1] < 1 & geeCI3[, 2] > 1) / replication


## Mean squared error
mse_geebeta1 <- var(geebeta[, 1]) + (mean(geebeta[, 1]) - (-0.5))^2
mse_geebeta2 <- var(geebeta[, 2]) + (mean(geebeta[, 2]) - 1)^2
mse_geebeta3 <- var(geebeta[, 3]) + (mean(geebeta[, 3]) - 1)^2

mse_geebeta1
mse_geebeta2
mse_geebeta3


library(MASS)

## ---------------------------------------------------------------------------
## GEE, exchangeable working correlation
## ---------------------------------------------------------------------------
beta <- c(0, 0, 0)
id <- rep((1:K), each = n)
eps <- 1e-6
corstr <- 'exchangeable'
itermax <- 500

geebeta_EXC = matrix(0, replication, 3)

for (i in 1:replication) {
  print(i)
  GE_EXC = geq(data$Y[i, ], data$delta[i, ], data$Z[[i]], beta, id, eps, corstr, itermax)
  geebeta_EXC[i, ] = rbind(GE_EXC$beta[1, ], GE_EXC$beta[2, ], GE_EXC$beta[3, ])
}
mean(geebeta_EXC[, 1])
mean(geebeta_EXC[, 2])
mean(geebeta_EXC[, 3])

#### GEE variance
geevar_EXC = matrix(0, replication, 3)
geeCI1_EXC = matrix(0, replication, 2)
geeCI2_EXC = matrix(0, replication, 2)
geeCI3_EXC = matrix(0, replication, 2)

for (i in 1:replication) {
  beta <- geebeta_EXC[i, ]
  V = vargee(data$Y[i, ], data$delta[i, ], data$Z[[i]], id, beta, corstr)
  geevar_EXC[i, ] = c(V$var_beta)
  geeCI1_EXC[i, ] = c(geebeta_EXC[i, 1] - 1.96 * (V$sd_beta[1]), geebeta_EXC[i, 1] + 1.96 * (V$sd_beta[1]))
  geeCI2_EXC[i, ] = c(geebeta_EXC[i, 2] - 1.96 * (V$sd_beta[2]), geebeta_EXC[i, 2] + 1.96 * (V$sd_beta[2]))
  geeCI3_EXC[i, ] = c(geebeta_EXC[i, 3] - 1.96 * (V$sd_beta[3]), geebeta_EXC[i, 3] + 1.96 * (V$sd_beta[3]))
}


## ---------------------------------------------------------------------------
## QIF, exchangeable working correlation
## ---------------------------------------------------------------------------
beta <- c(0, 0, 0)
id <- rep((1:K), each = n)
eps <- 1e-6
corstr <- 'exchangeable'
itermax <- 500

qifbeta_EXC = matrix(0, replication, 3)

for (i in 1:replication) {
  print(i)
  Qi_EXC = qeq(data$Y[i, ], data$delta[i, ], data$Z[[i]], beta, id, eps, corstr, itermax)
  qifbeta_EXC[i, ] = rbind(Qi_EXC$beta[1, ], Qi_EXC$beta[2, ], Qi_EXC$beta[3, ])
}
mean(qifbeta_EXC[, 1])
mean(qifbeta_EXC[, 2])
mean(qifbeta_EXC[, 3])


### QIF variance
qifvar_EXC = matrix(0, replication, 3)
qifCI1_EXC = matrix(0, replication, 2)
qifCI2_EXC = matrix(0, replication, 2)
qifCI3_EXC = matrix(0, replication, 2)

for (i in 1:replication) {
  beta <- qifbeta_EXC[i, ]
  Vi = varqif(data$Y[i, ], data$delta[i, ], data$Z[[i]], id, beta, corstr)
  qifvar_EXC[i, ] = c(Vi$var_beta)
  qifCI1_EXC[i, ] = c(qifbeta_EXC[i, 1] - 1.96 * (Vi$sd_beta[1]), qifbeta_EXC[i, 1] + 1.96 * (Vi$sd_beta[1]))
  qifCI2_EXC[i, ] = c(qifbeta_EXC[i, 2] - 1.96 * (Vi$sd_beta[2]), qifbeta_EXC[i, 2] + 1.96 * (Vi$sd_beta[2]))
  qifCI3_EXC[i, ] = c(qifbeta_EXC[i, 3] - 1.96 * (Vi$sd_beta[3]), qifbeta_EXC[i, 3] + 1.96 * (Vi$sd_beta[3]))
}


## Bias, GEE and QIF
mean(geebeta_EXC[, 1]) - (-0.5)
mean(geebeta_EXC[, 2]) - 1
mean(geebeta_EXC[, 3]) - 1

mean(qifbeta_EXC[, 1]) - (-0.5)
mean(qifbeta_EXC[, 2]) - 1
mean(qifbeta_EXC[, 3]) - 1

## Variance: model-based estimates first, empirical variances second
mean(geevar_EXC[, 1])           # sandwich formula
mean(geevar_EXC[, 2])
mean(geevar_EXC[, 3])
var(geebeta_EXC[, 1])           # empirical
var(geebeta_EXC[, 2])
var(geebeta_EXC[, 3])

mean(qifvar_EXC[, 1])           # sandwich formula
mean(qifvar_EXC[, 2])
mean(qifvar_EXC[, 3])
var(qifbeta_EXC[, 1])           # empirical
var(qifbeta_EXC[, 2])
var(qifbeta_EXC[, 3])

## Coverage probability of the 95% confidence intervals
sum(geeCI1_EXC[, 1] < -0.5 & geeCI1_EXC[, 2] > -0.5) / replication
sum(geeCI2_EXC[, 1] < 1 & geeCI2_EXC[, 2] > 1) / replication
sum(geeCI3_EXC[, 1] < 1 & geeCI3_EXC[, 2] > 1) / replication

sum(qifCI1_EXC[, 1] < -0.5 & qifCI1_EXC[, 2] > -0.5) / replication
sum(qifCI2_EXC[, 1] < 1 & qifCI2_EXC[, 2] > 1) / replication
sum(qifCI3_EXC[, 1] < 1 & qifCI3_EXC[, 2] > 1) / replication


## Mean squared error, GEE and QIF
mse_exc1 <- var(geebeta_EXC[, 1]) + (mean(geebeta_EXC[, 1]) - (-0.5))^2
mse_exc2 <- var(geebeta_EXC[, 2]) + (mean(geebeta_EXC[, 2]) - 1)^2
mse_exc3 <- var(geebeta_EXC[, 3]) + (mean(geebeta_EXC[, 3]) - 1)^2

mse_qexc1 <- var(qifbeta_EXC[, 1]) + (mean(qifbeta_EXC[, 1]) - (-0.5))^2
mse_qexc2 <- var(qifbeta_EXC[, 2]) + (mean(qifbeta_EXC[, 2]) - 1)^2
mse_qexc3 <- var(qifbeta_EXC[, 3]) + (mean(qifbeta_EXC[, 3]) - 1)^2

mse_exc1
mse_exc2
mse_exc3

mse_qexc1
mse_qexc2
mse_qexc3

library(MASS)

## ---------------------------------------------------------------------------
## GEE, AR(1) working correlation
## ---------------------------------------------------------------------------
beta <- c(0, 0, 0)
id <- rep((1:K), each = n)
eps <- 1e-6
corstr <- 'AR1'
itermax <- 500

geebeta_AR1 = matrix(0, replication, 3)

for (i in 1:replication) {
  print(i)
  GE_AR1 = geq(data$Y[i, ], data$delta[i, ], data$Z[[i]], beta, id, eps, corstr, itermax)
  geebeta_AR1[i, ] = rbind(GE_AR1$beta[1, ], GE_AR1$beta[2, ], GE_AR1$beta[3, ])
}
mean(geebeta_AR1[, 1])
mean(geebeta_AR1[, 2])
mean(geebeta_AR1[, 3])

#### GEE variance
geevar_AR1 = matrix(0, replication, 3)
geeCI1_AR1 = matrix(0, replication, 2)
geeCI2_AR1 = matrix(0, replication, 2)
geeCI3_AR1 = matrix(0, replication, 2)

for (i in 1:replication) {
  beta <- geebeta_AR1[i, ]
  V = vargee(data$Y[i, ], data$delta[i, ], data$Z[[i]], id, beta, corstr)
  geevar_AR1[i, ] = c(V$var_beta)
  geeCI1_AR1[i, ] = c(geebeta_AR1[i, 1] - 1.96 * (V$sd_beta[1]), geebeta_AR1[i, 1] + 1.96 * (V$sd_beta[1]))
  geeCI2_AR1[i, ] = c(geebeta_AR1[i, 2] - 1.96 * (V$sd_beta[2]), geebeta_AR1[i, 2] + 1.96 * (V$sd_beta[2]))
  geeCI3_AR1[i, ] = c(geebeta_AR1[i, 3] - 1.96 * (V$sd_beta[3]), geebeta_AR1[i, 3] + 1.96 * (V$sd_beta[3]))
}


## ---------------------------------------------------------------------------
## QIF, AR(1) working correlation
## ---------------------------------------------------------------------------
beta <- c(0, 0, 0)
id <- rep((1:K), each = n)
eps <- 1e-6
corstr <- 'AR1'
itermax <- 500

qifbeta_AR1 = matrix(0, replication, 3)

for (i in 1:replication) {
  print(i)
  Qi_AR1 = qeq(data$Y[i, ], data$delta[i, ], data$Z[[i]], beta, id, eps, corstr, itermax)
  qifbeta_AR1[i, ] = rbind(Qi_AR1$beta[1, ], Qi_AR1$beta[2, ], Qi_AR1$beta[3, ])
}
mean(qifbeta_AR1[, 1])
mean(qifbeta_AR1[, 2])
mean(qifbeta_AR1[, 3])


### QIF variance
qifvar_AR1 = matrix(0, replication, 3)
qifCI1_AR1 = matrix(0, replication, 2)
qifCI2_AR1 = matrix(0, replication, 2)
qifCI3_AR1 = matrix(0, replication, 2)

for (i in 1:replication) {
  beta <- qifbeta_AR1[i, ]
  Vi = varqif(data$Y[i, ], data$delta[i, ], data$Z[[i]], id, beta, corstr)
  qifvar_AR1[i, ] = c(Vi$var_beta)
  qifCI1_AR1[i, ] = c(qifbeta_AR1[i, 1] - 1.96 * (Vi$sd_beta[1]), qifbeta_AR1[i, 1] + 1.96 * (Vi$sd_beta[1]))
  qifCI2_AR1[i, ] = c(qifbeta_AR1[i, 2] - 1.96 * (Vi$sd_beta[2]), qifbeta_AR1[i, 2] + 1.96 * (Vi$sd_beta[2]))
  qifCI3_AR1[i, ] = c(qifbeta_AR1[i, 3] - 1.96 * (Vi$sd_beta[3]), qifbeta_AR1[i, 3] + 1.96 * (Vi$sd_beta[3]))
}


## Bias, GEE and QIF
mean(geebeta_AR1[, 1]) - (-0.5)
mean(geebeta_AR1[, 2]) - 1
mean(geebeta_AR1[, 3]) - 1

mean(qifbeta_AR1[, 1]) - (-0.5)
mean(qifbeta_AR1[, 2]) - 1
mean(qifbeta_AR1[, 3]) - 1

## Variance: model-based estimates first, empirical variances second
mean(geevar_AR1[, 1])
mean(geevar_AR1[, 2])
mean(geevar_AR1[, 3])
var(geebeta_AR1[, 1])
var(geebeta_AR1[, 2])
var(geebeta_AR1[, 3])

mean(qifvar_AR1[, 1])           # sandwich formula
mean(qifvar_AR1[, 2])
mean(qifvar_AR1[, 3])
var(qifbeta_AR1[, 1])           # empirical
var(qifbeta_AR1[, 2])
var(qifbeta_AR1[, 3])

## Coverage probability of the 95% confidence intervals
sum(geeCI1_AR1[, 1] < -0.5 & geeCI1_AR1[, 2] > -0.5) / replication
sum(geeCI2_AR1[, 1] < 1 & geeCI2_AR1[, 2] > 1) / replication
sum(geeCI3_AR1[, 1] < 1 & geeCI3_AR1[, 2] > 1) / replication

sum(qifCI1_AR1[, 1] < -0.5 & qifCI1_AR1[, 2] > -0.5) / replication
sum(qifCI2_AR1[, 1] < 1 & qifCI2_AR1[, 2] > 1) / replication
sum(qifCI3_AR1[, 1] < 1 & qifCI3_AR1[, 2] > 1) / replication


## Mean squared error, GEE and QIF
mse_ar1 <- var(geebeta_AR1[, 1]) + (mean(geebeta_AR1[, 1]) - (-0.5))^2
mse_ar2 <- var(geebeta_AR1[, 2]) + (mean(geebeta_AR1[, 2]) - 1)^2
mse_ar3 <- var(geebeta_AR1[, 3]) + (mean(geebeta_AR1[, 3]) - 1)^2

mse_qar1 <- var(qifbeta_AR1[, 1]) + (mean(qifbeta_AR1[, 1]) - (-0.5))^2
mse_qar2 <- var(qifbeta_AR1[, 2]) + (mean(qifbeta_AR1[, 2]) - 1)^2
mse_qar3 <- var(qifbeta_AR1[, 3]) + (mean(qifbeta_AR1[, 3]) - 1)^2

mse_ar1
mse_ar2
mse_ar3

mse_qar1
mse_qar2
mse_qar3