###############################################################################
## 01-functions.R
##
## Estimating routines for the marginal promotion time cure model with
## clustered failure times.
##
##   getlambda  : scalar equation that determines the Lagrange multiplier of
##                the Breslow-type baseline, solved by uniroot()
##   geq        : GEE fit of the regression coefficients under a working
##                correlation structure
##   geq_BIC    : the same fit with a user-supplied working correlation matrix
##                (used by the LARS-based procedure)
##   vargee     : sandwich variance for geq()
##   vargee_BIC : sandwich variance for geq_BIC()
##   qeq        : QIF fit of the regression coefficients
##   varqif     : sandwich variance for qeq()
##
## Model: the promotion time cure model with survival function
##   S(t | x) = exp( -baseF(t) * exp(x'beta) ),
## where baseF is the cumulative baseline hazard of the promotion time.
##
## Conventions used below
##   Time   : follow-up time, right-censored
##   Status : 1 = observed failure, 0 = right-censored (cured subjects are
##            censored by construction)
##   id     : cluster label; K = number of clusters, n = vector of cluster
##            sizes, and n[i] is the size of cluster i
##   mu     : exp(X %*% beta), the conditional mean of the promotion time
##   dRbet  : risk-set sum, dRbet[i] = sum_j mu[j] * 1(Time[j] >= Time[i])
##   baseF  : estimated cumulative baseline hazard at each observed time
##   QC     : working correlation matrix of the current cluster
##   pphi   : over-dispersion parameter, estimated from the Pearson residuals
###############################################################################


#' Lagrange multiplier of the baseline cumulative hazard
#'
#' The Breslow-type estimator of the cumulative hazard is written as a
#' weighted sum in which the Lagrange multiplier \code{lam} solves
#' \deqn{ \sum_{i: \delta_i = 1} 1 / (R_i - lam) = 1, }
#' with \eqn{R_i} the risk-set sum of observation \eqn{i}.
#'
#' @param lam candidate value of the multiplier.
#' @param dRbet vector of risk-set sums, one entry per observation.
#' @param delta event indicator, 1 = observed failure, 0 = right-censored.
#'
#' @return the value of the equation at \code{lam}; its root is located by
#'   \code{uniroot}.
getlambda <- function(lam, dRbet, delta) {

  val <- sum(1 / (dRbet[delta == 1] - lam)) - 1
  return(val)

}


#' GEE estimation of the regression coefficients
#'
#' Solves the generalized estimating equations of the marginal promotion time
#' cure model with the working correlation structure given by \code{corstr}.
#' The baseline cumulative hazard and the correlation parameter are updated
#' together with the coefficients at every Newton-Raphson step.
#'
#' @param Time vector of right-censored follow-up times.
#' @param Status event indicator, 1 = observed failure, 0 = right-censored.
#' @param X covariate matrix, one row per observation.
#' @param beta initial value of the regression coefficients.
#' @param id cluster label; its length must equal the number of observations.
#' @param eps convergence tolerance; iteration stops once the largest absolute
#'   change in the coefficients falls below \code{eps}.
#' @param corstr working correlation structure, one of \code{"independence"},
#'   \code{"exchangeable"} or \code{"AR1"}.
#' @param itermax maximum number of iterations; if convergence is not reached
#'   within \code{itermax} steps the last iterate is returned.
#'
#' @return a list with the estimated coefficients \code{beta}, the estimated
#'   correlation parameter \code{rho}, the convergence flag \code{convergence}
#'   and the estimated cumulative baseline hazard \code{baseFF}.
#'
#' @export
geq <- function(Time, Status, X, beta, id, eps, corstr, itermax) {

  ## Ordered failure times and the number of observed events
  t11 <- sort(Time[Status == 1])
  kk <- sum(Status)

  ## Number of clusters and the vector of cluster sizes
  K <- length(unique(id))
  n <- as.vector(table(id))

  ## Starting values of the Newton-Raphson iteration
  gbeta <- beta1 <- beta

  ## Conditional mean of the promotion time
  mu <- exp(X %*% gbeta)

  ## Risk-set sum of every observation, dRbet[i] = sum_j mu_j 1(Time_j >= Time_i)
  dRbet <- sapply(1:sum(n), function(i) {
    sum(mu * (Time >= Time[i]))
  })

  ## Bracket the Lagrange multiplier around the smallest risk-set sum of the
  ## failures, then solve the multiplier equation
  Rbet.min <- min(dRbet[Status == 1])
  interval <- c(Rbet.min - sum(Status), Rbet.min - 1)
  lambet <- uniroot(getlambda, interval, tol = .Machine$double.eps^0.75,
                    dRbet = dRbet, delta = Status)$root

  ## Breslow-type estimate of the cumulative hazard at each observed time
  baseF <- sapply(Time, function(tmj) {
    sum((Time <= tmj)[Status == 1] / (dRbet[Status == 1] - lambet))
  })

  ## Guard against a zero denominator in the pseudo-response
  baseF1 <- baseF
  baseF1[baseF1 == 0] <- 1e-08

  ## Pseudo-response and the diagonal weight matrix
  newY1 <- Status / baseF1
  W1 <- diag(baseF)

  ## Standardized (Pearson) residuals
  res <- as.vector((newY1 - mu) / sqrt(mu))

  ## Over-dispersion parameter and the sum of cross-products used for rho
  rres <- 0
  pphi <- sum(res^2) / (sum(n) - dim(X)[2])

  ## Reshape the residuals into a K x max(n) matrix and transpose it, so that
  ## row i holds the residuals of cluster i
  resm <- matrix(0, ncol = K, nrow = max(n))
  for (i in 1:K) {
    resm[1:n[i], i] <- res[id == i]
  }
  res <- resm
  res <- t(res)

  ## Method-of-moments estimate of the correlation parameter
  if (corstr == "independence") {
    rho <- 0
  } else if (corstr == "exchangeable") {
    ## Sum of the cross-products of all distinct pairs within each cluster
    for (i in 1:K) {
      if (n[i] == 1) {
        rres <- rres + res[i, 1]
      } else {
        for (j in 1:(n[i] - 1)) rres <- rres + res[i, j] * sum(res[i, (j + 1):n[i]])
      }
    }
    rho <- (pphi^(-1)) * rres / (sum(n * (n - 1)) / 2 - dim(X)[2])

  } else if (corstr == "AR1") {
    ## Sum of the cross-products of adjacent pairs within each cluster
    for (i in 1:K) {
      if (n[i] == 1) rres <- rres + res[i, 1] else {
        for (j in 1:(n[i] - 1)) rres <- rres + res[i, j] * res[i, j + 1]
      }
    }
    rho <- (pphi^(-1)) * rres / (sum((n - 1)) - dim(X)[2])

  }

  ## Residual vector that enters the estimating equations
  S1 <- (Status - mu * baseF)
  SK1 <- 1
  repeat {

    ## Working correlation matrix of the first cluster
    if (corstr == "independence") {
      QC <- diag(n[1])
    } else if (corstr == "exchangeable") {
      QC = matrix(rho, n[1], n[1])
      diag(QC) = 1
    } else if (corstr == "AR1") {
      exponent <- abs(matrix(1:n[1] - 1, nrow = n[1], ncol = n[1], byrow = TRUE) - (1:n[1] - 1))
      QC = rho^exponent
    }

    ## Derivative of mu with respect to beta, and the working covariance
    W1 = diag(baseF[id == 1])
    D1 = diag(mu[id == 1]) %*% X[id == 1, ]
    V1 = ginv(sqrt(diag(mu[id == 1]))) %*% (pphi^(-1) * ginv(QC)) %*% ginv(sqrt(diag(mu[id == 1])))

    ## G is the value of the estimating equations and G1 its derivative with
    ## respect to beta, evaluated for the first cluster
    G = t(D1) %*% V1 %*% S1[id == 1]
    G1 = -t(D1) %*% V1 %*% W1 %*% D1

    ## Accumulate the contributions of the remaining clusters
    for (i in 2:K)
    {
      if (corstr == "independence") {
        QC <- diag(n[i])
      } else if (corstr == "exchangeable") {
        QC = matrix(rho, n[i], n[i])
        diag(QC) = 1
      } else if (corstr == "AR1") {
        exponent <- abs(matrix(1:n[i] - 1, nrow = n[i], ncol = n[i], byrow = TRUE) - (1:n[i] - 1))
        QC = rho^exponent
      }

      W1 = diag(baseF[id == i])
      D1 = diag(mu[id == i]) %*% (X[id == i, ])
      V1 = ginv(sqrt(diag(mu[id == i]))) %*% (pphi^(-1) * ginv(QC)) %*% ginv(sqrt(diag(mu[id == i])))

      G_1 = t(D1) %*% V1 %*% S1[id == i]
      G = G + G_1

      G11 = -t(D1) %*% V1 %*% W1 %*% D1
      G1 = G1 + G11

    }

    ## Newton-Raphson update of the coefficients
    gbeta = gbeta - ginv(G1) %*% G

    ## Update mu, the risk-set sums, the baseline and the residual vector with
    ## the new coefficients
    mu <- exp(X %*% gbeta)

    dRbet <- sapply(1:sum(n), function(i) {
      sum(mu * (Time >= Time[i]))
    })
    Rbet.min <- min(dRbet[Status == 1])
    interval <- c(Rbet.min - sum(Status), Rbet.min - 1)
    lambet <- uniroot(getlambda, interval, tol = .Machine$double.eps^0.75,
                      dRbet = dRbet, delta = Status)$root

    baseF <- sapply(Time, function(tmj) {
      sum((Time <= tmj)[Status == 1] / (dRbet[Status == 1] - lambet))
    })

    S1 <- (Status - mu * baseF)

    ## Stop once no coefficient moves by more than eps, or at itermax steps
    if (any(abs(gbeta - beta1) > eps) & SK1 <= itermax) {
      beta1 <- gbeta
      SK1 <- SK1 + 1
    } else break
  }
  convergence <- (SK1 <= itermax)
  list(beta = gbeta, rho = rho, convergence = convergence, baseFF = baseF)
}


## getlambda() is repeated here, as in the original file, so that every block
## below can be sourced on its own
getlambda <- function(lam, dRbet, delta) {

  val <- sum(1 / (dRbet[delta == 1] - lam)) - 1
  return(val)

}


#' GEE estimation with a fixed working correlation matrix
#'
#' Same algorithm as \code{geq}, except that the working correlation matrix is
#' not estimated from the data but supplied through
#' \code{matrix_inverse_estimated}. The argument holds the inverse of the
#' working correlation matrix; it is used as it is passed in, which is what
#' allows the LARS-based procedure to plug in its selected structure.
#'
#' @param Time vector of right-censored follow-up times.
#' @param Status event indicator, 1 = observed failure, 0 = right-censored.
#' @param X covariate matrix, one row per observation.
#' @param beta initial value of the regression coefficients.
#' @param id cluster label, of the same length as \code{Time}.
#' @param eps convergence tolerance for the coefficients.
#' @param matrix_inverse_estimated inverse of the working correlation matrix
#'   (the object named \code{QC} in the iteration).
#' @param itermax maximum number of iterations.
#'
#' @return a list with the estimated coefficients \code{beta} and the
#'   convergence flag \code{convergence}.
#'
#' @export
geq_BIC <- function(Time, Status, X, beta, id, eps, matrix_inverse_estimated, itermax) {

  ## Ordered failure times and the number of observed events
  t11 <- sort(Time[Status == 1])
  kk <- sum(Status)

  ## Number of clusters and the vector of cluster sizes
  K <- length(unique(id))
  n <- as.vector(table(id))

  ## Starting values of the Newton-Raphson iteration
  gbeta <- beta1 <- beta

  ## Conditional mean of the promotion time
  mu <- exp(X %*% gbeta)

  ## Risk-set sums
  dRbet <- sapply(1:sum(n), function(i) {
    sum(mu * (Time >= Time[i]))
  })

  ## Lagrange multiplier and the resulting cumulative baseline hazard
  Rbet.min <- min(dRbet[Status == 1])
  interval <- c(Rbet.min - sum(Status), Rbet.min - 1)
  lambet <- uniroot(getlambda, interval, tol = .Machine$double.eps^0.75,
                    dRbet = dRbet, delta = Status)$root

  baseF <- sapply(Time, function(tmj) {
    sum((Time <= tmj)[Status == 1] / (dRbet[Status == 1] - lambet))
  })

  ## Pseudo-response, weight matrix and residuals
  baseF1 <- baseF
  baseF1[baseF1 == 0] <- 1e-08

  newY1 <- Status / baseF1
  W1 <- diag(baseF)

  res <- as.vector((newY1 - mu) / sqrt(mu))

  ## Over-dispersion parameter; no correlation parameter is needed here
  pphi <- sum(res^2) / (sum(n) - dim(X)[2])

  ## Residual vector that enters the estimating equations
  S1 <- (Status - mu * baseF)
  SK1 <- 1
  repeat {

    ## Working correlation matrix supplied by the caller
    QC <- matrix_inverse_estimated

    ## Derivative of mu with respect to beta, and the working covariance
    W1 = diag(baseF[id == 1])
    D1 = diag(mu[id == 1]) %*% X[id == 1, ]
    V1 = ginv(sqrt(diag(mu[id == 1]))) %*% (pphi^(-1) * QC) %*% ginv(sqrt(diag(mu[id == 1])))

    ## Estimating equations and their derivative for the first cluster
    G = t(D1) %*% V1 %*% S1[id == 1]
    G1 = -t(D1) %*% V1 %*% W1 %*% D1

    ## Accumulate the contributions of the remaining clusters
    for (i in 2:K)
    {
      QC <- matrix_inverse_estimated

      W1 = diag(baseF[id == i])
      D1 = diag(mu[id == i]) %*% (X[id == i, ])
      V1 = ginv(sqrt(diag(mu[id == i]))) %*% (pphi^(-1) * QC) %*% ginv(sqrt(diag(mu[id == i])))

      G_1 = t(D1) %*% V1 %*% S1[id == i]
      G = G + G_1

      G11 = -t(D1) %*% V1 %*% W1 %*% D1
      G1 = G1 + G11

    }

    ## Newton-Raphson update of the coefficients
    gbeta = gbeta - ginv(G1) %*% G

    ## Refresh mu, the risk-set sums, the baseline and the residuals
    mu <- exp(X %*% gbeta)

    dRbet <- sapply(1:sum(n), function(i) {
      sum(mu * (Time >= Time[i]))
    })
    Rbet.min <- min(dRbet[Status == 1])
    interval <- c(Rbet.min - sum(Status), Rbet.min - 1)
    lambet <- uniroot(getlambda, interval, tol = .Machine$double.eps^0.75,
                      dRbet = dRbet, delta = Status)$root

    baseF <- sapply(Time, function(tmj) {
      sum((Time <= tmj)[Status == 1] / (dRbet[Status == 1] - lambet))
    })

    S1 <- (Status - mu * baseF)

    ## Stopping rule
    if (any(abs(gbeta - beta1) > eps) & SK1 <= itermax) {
      beta1 <- gbeta
      SK1 <- SK1 + 1
    } else break
  }
  convergence <- (SK1 <= itermax)
  list(beta = gbeta, convergence = convergence)
}


## getlambda() is repeated here as well, so that the variance routines below
## can be sourced on their own
getlambda <- function(lam, dRbet, delta) {

  val <- sum(1 / (dRbet[delta == 1] - lam)) - 1
  return(val)

}


#' Sandwich variance of the GEE estimator
#'
#' Computes the model-based and the empirical part of the sandwich formula for
#' the GEE estimator returned by \code{geq}, with the correlation parameter
#' re-estimated from the residuals at the fitted coefficients.
#'
#' @param Time vector of right-censored follow-up times.
#' @param Status event indicator, 1 = observed failure, 0 = right-censored.
#' @param X covariate matrix, one row per observation.
#' @param id cluster label, of the same length as \code{Time}.
#' @param beta coefficients returned by \code{geq}.
#' @param corstr working correlation structure used in the fit.
#'
#' @return a list with the variance vector \code{var_beta} and the standard
#'   errors \code{sd_beta}.
#'
#' @export
vargee <- function(Time, Status, X, id, beta, corstr) {
  Kn <- length(id)
  K <- length(unique(id))
  n <- as.vector(table(id))

  ## Conditional mean of the promotion time at the fitted coefficients
  mu <- exp(X %*% beta)

  ## Risk-set sums and the resulting cumulative baseline hazard
  dRbet <- sapply(1:sum(n), function(i) {
    sum(mu * (Time >= Time[i]))
  })
  Rbet.min <- min(dRbet[Status == 1])
  interval <- c(Rbet.min - sum(Status), Rbet.min - 1)
  lambet <- uniroot(getlambda, interval, tol = .Machine$double.eps^0.75,
                    dRbet = dRbet, delta = Status)$root

  baseF <- sapply(Time, function(tmj) {
    sum((Time <= tmj)[Status == 1] / (dRbet[Status == 1] - lambet))
  })

  ## Pseudo-response, residual vector and Pearson residuals
  baseF1 <- baseF
  baseF1[baseF1 == 0] <- 1e-8
  S1 <- (Status - mu * baseF)

  Y1 <- Status / baseF1

  be <- beta
  g1 <- rep(1, Kn)
  S1 = Y1 - mu
  res <- as.vector((Y1 - mu) / sqrt(mu))

  ## Over-dispersion parameter
  rres <- 0
  pphi <- sum(res^2) / (sum(n) - dim(X)[2])

  ## Reshape the residuals into a K x max(n) matrix, one row per cluster
  resm <- matrix(0, ncol = K, nrow = max(n))
  for (i in 1:K) {
    resm[1:n[i], i] <- res[id == i]
  }
  res <- resm
  res <- t(res)

  ## Method-of-moments estimate of the correlation parameter
  if (corstr == "exchangeable") {
    for (i in 1:K) {
      if (n[i] == 1) rres <- rres + res[i, 1] else {
        for (j in 1:(n[i] - 1)) rres <- rres + res[i, j] * sum(res[i, (j + 1):n[i]])
      }
    }
    rho <- (pphi^(-1)) * rres / (sum(n * (n - 1)) / 2 - dim(X)[2])
  } else if (corstr == "AR1") {
    for (i in 1:K) {
      if (n[i] == 1) rres <- rres + res[i, 1] else {
        for (j in 1:(n[i] - 1)) rres <- rres + res[i, j] * res[i, j + 1]
      }
    }
    rho <- (pphi^(-1)) * rres / (sum((n - 1)) - dim(X)[2])
  }

  ## Derivative of the estimating function with respect to beta, accumulated
  ## cluster by cluster
  z2 <- X
  c2 <- Status
  mu2 <- exp(z2 %*% be)
  baseF0 <- baseF
  ABC1 <- rep(0, K)
  VA1 <- matrix(0, dim(z2)[2], dim(z2)[2])
  for (v in 1:dim(z2)[2]) {
    for (w1 in 1:dim(z2)[2]) {
      for (i in 1:K) {

        ## Working correlation matrix of cluster i
        if (corstr == "independence") {
          QC <- diag(n[i])
        } else if (corstr == "exchangeable") {
          QC = matrix(rho, n[i], n[i])
          diag(QC) = 1
        } else if (corstr == "AR1") {
          exponent <- abs(matrix(1:n[i] - 1, nrow = n[i], ncol = n[i], byrow = TRUE) - (1:n[i] - 1))
          QC = rho^exponent
        }

        IQ1 <- solve(QC)
        B2 <- matrix(0, n[i], n[i])
        z22 <- matrix(z2[id == i, ], nrow = n[i], )
        A2 <- t(z22[, v])
        c22 <- c2[id == i]
        g22 <- g1[id == i]
        mu22 <- mu2[id == i]
        baseF22 <- baseF0[id == i]
        BB1 <- (mu22^(1/2)) %*% ((t(mu22))^(-1/2)) * IQ1
        for (s in 1:n[i]) {
          for (l in 1:n[i]) {
            B2[s, l] <- (1/2) * (z22[s, w1] - z22[l, w1]) * BB1[s, l]
          }
        }
        C2 <- c22 - mu22 * baseF22
        D2 <- BB1
        E2 <- z22[, w1] * mu22
        G2 <- diag(g22 * baseF22)
        ABC1[i] <- A2 %*% (B2 %*% C2 - D2 %*% G2 %*% E2)
      }
      VA1[v, w1] <- sum(ABC1) * (pphi^(-1))
      ABC1 <- rep(0, K)
    }
  }

  ## Model-based part of the sandwich
  M <- -VA1

  ## Empirical part of the sandwich, accumulated over the clusters
  fdv <- rep(0, dim(X)[2])
  fdm <- matrix(0, dim(X)[2], dim(X)[2])
  for (i in 1:K) {
    z22 <- X[id == i, ]
    mu22 <- mu[id == i]
    g11 <- g1[id == i]
    mu22m <- diag(mu22, n[i], n[i])
    baseF01 <- baseF[id == i]

    c22 <- c2[id == i]
    C2 <- (c22) - mu22 * baseF01

    ## Working correlation matrix of cluster i
    if (corstr == "independence") {
      Q1 <- diag(n[i])
    } else if (corstr == "exchangeable") {
      Q1 = matrix(rho, n[i], n[i])
      diag(Q1) = 1
    } else if (corstr == "AR1") {
      exponent <- abs(matrix(1:n[i] - 1, nrow = n[i], ncol = n[i], byrow = TRUE) - (1:n[i] - 1))
      Q1 = rho^exponent
    }
    fdv <- t(mu22m %*% z22) %*% ginv(sqrt(mu22m) %*% Q1 %*% sqrt(mu22m) * pphi) %*% C2
    fdm1 <- fdv %*% t(fdv)
    fdm <- fdm + fdm1
  }

  ## Sandwich variance and standard errors
  vcm <- ginv(M) %*% fdm %*% t(ginv(M))
  var_beta <- diag(as.matrix(vcm))
  sd_beta <- sqrt(var_beta)
  list(var_beta = var_beta, sd_beta = sd_beta)
}


#' Sandwich variance for the fixed-correlation GEE fit
#'
#' Same sandwich formula as \code{vargee}, but the working correlation matrix
#' is the one supplied by the caller through
#' \code{matrix_inverse_estimated}, so that the variance matches the fit of
#' \code{geq_BIC}. No correlation parameter is estimated.
#'
#' @param Time vector of right-censored follow-up times.
#' @param Status event indicator, 1 = observed failure, 0 = right-censored.
#' @param X covariate matrix, one row per observation.
#' @param id cluster label, of the same length as \code{Time}.
#' @param beta coefficients returned by \code{geq_BIC}.
#' @param matrix_inverse_estimated inverse of the working correlation matrix
#'   used in the fit.
#'
#' @return a list with the variance vector \code{var_beta} and the standard
#'   errors \code{sd_beta}.
vargee_BIC <- function(Time, Status, X, id, beta, matrix_inverse_estimated) {
  Kn <- length(id)
  K <- length(unique(id))
  n <- as.vector(table(id))

  ## Conditional mean of the promotion time at the fitted coefficients
  mu <- exp(X %*% beta)

  ## Risk-set sums, Lagrange multiplier and cumulative baseline hazard
  dRbet <- sapply(1:sum(n), function(i) {
    sum(mu * (Time >= Time[i]))
  })
  Rbet.min <- min(dRbet[Status == 1])
  interval <- c(Rbet.min - sum(Status), Rbet.min - 1)
  lambet <- uniroot(getlambda, interval, tol = .Machine$double.eps^0.75,
                    dRbet = dRbet, delta = Status)$root

  baseF <- sapply(Time, function(tmj) {
    sum((Time <= tmj)[Status == 1] / (dRbet[Status == 1] - lambet))
  })

  ## Pseudo-response, residual vector and Pearson residuals
  baseF1 <- baseF
  baseF1[baseF1 == 0] <- 1e-8
  S1 <- (Status - mu * baseF)

  Y1 <- Status / baseF1

  be <- beta
  g1 <- rep(1, Kn)
  S1 = Y1 - mu
  res <- as.vector((Y1 - mu) / sqrt(mu))

  ## Over-dispersion parameter
  rres <- 0
  pphi <- sum(res^2) / (sum(n) - dim(X)[2])

  ## Reshape the residuals into a K x max(n) matrix, one row per cluster
  resm <- matrix(0, ncol = K, nrow = max(n))
  for (i in 1:K) {
    resm[1:n[i], i] <- res[id == i]
  }
  res <- resm
  res <- t(res)

  ## Derivative of the estimating function with respect to beta, accumulated
  ## cluster by cluster
  z2 <- X
  c2 <- Status
  mu2 <- exp(z2 %*% be)
  baseF0 <- baseF
  ABC1 <- rep(0, K)
  VA1 <- matrix(0, dim(z2)[2], dim(z2)[2])
  for (v in 1:dim(z2)[2]) {
    for (w1 in 1:dim(z2)[2]) {
      for (i in 1:K) {

        ## Working correlation matrix supplied by the caller
        QC <- matrix_inverse_estimated

        IQ1 <- QC
        B2 <- matrix(0, n[i], n[i])
        z22 <- matrix(z2[id == i, ], nrow = n[i], )
        A2 <- t(z22[, v])
        c22 <- c2[id == i]
        g22 <- g1[id == i]
        mu22 <- mu2[id == i]
        baseF22 <- baseF0[id == i]
        BB1 <- (mu22^(1/2)) %*% ((t(mu22))^(-1/2)) * IQ1
        for (s in 1:n[i]) {
          for (l in 1:n[i]) {
            B2[s, l] <- (1/2) * (z22[s, w1] - z22[l, w1]) * BB1[s, l]
          }
        }
        C2 <- c22 - mu22 * baseF22
        D2 <- BB1
        E2 <- z22[, w1] * mu22
        G2 <- diag(g22 * baseF22)
        ABC1[i] <- A2 %*% (B2 %*% C2 - D2 %*% G2 %*% E2)
      }
      VA1[v, w1] <- sum(ABC1) * (pphi^(-1))
      ABC1 <- rep(0, K)
    }
  }

  ## Model-based part of the sandwich
  M <- -VA1

  ## Empirical part of the sandwich, accumulated over the clusters
  fdv <- rep(0, dim(X)[2])
  fdm <- matrix(0, dim(X)[2], dim(X)[2])
  for (i in 1:K) {
    z22 <- X[id == i, ]
    mu22 <- mu[id == i]
    g11 <- g1[id == i]
    mu22m <- diag(mu22, n[i], n[i])
    baseF01 <- baseF[id == i]

    c22 <- c2[id == i]
    C2 <- (c22) - mu22 * baseF01

    ## Working correlation matrix supplied by the caller
    Q1 <- matrix_inverse_estimated

    fdv <- t(mu22m %*% z22) %*% ginv(sqrt(mu22m)) %*% Q1 %*% ginv(sqrt(mu22m) * pphi) %*% C2
    fdm1 <- fdv %*% t(fdv)
    fdm <- fdm + fdm1
  }

  ## Sandwich variance and standard errors
  vcm <- ginv(M) %*% fdm %*% t(ginv(M))
  var_beta <- diag(as.matrix(vcm))
  sd_beta <- sqrt(var_beta)
  list(var_beta = var_beta, sd_beta = sd_beta)
}


#' QIF estimation of the regression coefficients
#'
#' Estimates the regression coefficients by the quadratic inference
#' functions, which write the inverse of the working correlation matrix as a
#' linear combination of basis matrices: the identity and, when the structure
#' is not independent, the matrix of the within-cluster neighbours.
#'
#' @param Time vector of right-censored follow-up times.
#' @param Status event indicator, 1 = observed failure, 0 = right-censored.
#' @param X covariate matrix, one row per observation.
#' @param beta initial value of the regression coefficients.
#' @param id cluster label; its length must equal the number of observations.
#' @param eps convergence tolerance for the coefficients.
#' @param corstr working correlation structure, \code{"exchangeable"} or
#'   \code{"AR1"}; \code{"independence"} reduces the estimator to the
#'   independence case.
#' @param itermax maximum number of iterations.
#'
#' @return a list with the estimated coefficients \code{beta} and the
#'   convergence flag \code{convergence}.
#'
#' @export
qeq <- function(Time, Status, X, beta, id, eps, corstr, itermax) {

  ## Ordered failure times and the number of observed events
  t11 <- sort(Time[Status == 1])
  kk <- sum(Status)

  ## Number of clusters and the vector of cluster sizes
  K <- length(unique(id))
  n <- as.vector(table(id))

  ## Starting values of the Newton-Raphson iteration
  qbeta <- beta1 <- beta

  ## Conditional mean of the promotion time
  mu <- exp(X %*% qbeta)

  ## Risk-set sums, Lagrange multiplier and cumulative baseline hazard
  dRbet <- sapply(1:sum(n), function(i) {
    sum(mu * (Time >= Time[i]))
  })
  Rbet.min <- min(dRbet[Status == 1])
  interval <- c(Rbet.min - sum(Status), Rbet.min - 1)
  lambet <- uniroot(getlambda, interval, tol = .Machine$double.eps^0.75,
                    dRbet = dRbet, delta = Status)$root

  baseF <- sapply(Time, function(tmj) {
    sum((Time <= tmj)[Status == 1] / (dRbet[Status == 1] - lambet))
  })

  SK1 <- 1
  repeat {

    ## Conditional mean and residual vector at the current coefficients
    mu <- exp(X %*% qbeta)
    S1 <- Status - mu * baseF

    ## Storage for the aggregated extended score, its covariance and its
    ## derivative; the dimensions double when a second basis matrix is used
    if (corstr == "independence") {
      G = matrix(0, dim(X)[2], 1)
      C = matrix(0, dim(X)[2], dim(X)[2])
      G1 = matrix(0, dim(X)[2], dim(X)[2])
    } else {
      G = matrix(0, 2 * dim(X)[2], 1)
      C = matrix(0, 2 * dim(X)[2], 2 * dim(X)[2])
      G1 = matrix(0, 2 * dim(X)[2], dim(X)[2])
    }

    for (i in 1:K) {
      ## Basis matrices of cluster i: the identity, plus the neighbour matrix
      ## of the working structure
      M1 <- diag(n[i])
      if (corstr == "exchangeable") {
        M2 <- matrix(1, n[i], n[i])
        diag(M2) <- 0
      } else if (corstr == "AR1") {
        M2 <- matrix(0, n[i], n[i])
        M2[1, 2] <- 1
        for (o in 2:(n[i] - 1)) {
          M2[o, o + 1] <- 1
          M2[o, o - 1] <- 1
        }
        M2[n[i], n[i] - 1] <- 1
      }

      ## Derivative of mu with respect to beta
      W1 = diag(baseF[id == i])
      D1 = diag(mu[id == i]) %*% (as.matrix(X[id == i, ]))

      ## Extended score and its derivative for the first basis matrix
      V1 = MASS::ginv(sqrt(diag(mu[id == i]))) %*% M1 %*% MASS::ginv(sqrt(diag(mu[id == i])))
      G_1 = -t(D1) %*% V1 %*% S1[id == i]
      VA1 <- t(D1) %*% V1 %*% W1 %*% D1
      ## Second basis matrix, for the dependent structures
      if (corstr != "independence") {
        V2 = MASS::ginv(sqrt(diag(mu[id == i]))) %*% M2 %*% MASS::ginv(sqrt(diag(mu[id == i])))
        G_1 = rbind(G_1, t(D1) %*% V2 %*% S1[id == i])
        VA1 = rbind(VA1, -t(D1) %*% V2 %*% W1 %*% D1)
      }
      G = G + G_1
      C = C + G_1 %*% t(G_1)
      G1 <- G1 + VA1
    }

    ## Quadratic inference function and its derivative
    Q1 = t(G1) %*% ginv(C) %*% G
    Q2 = t(G1) %*% ginv(C) %*% G1

    ## Newton-Raphson update
    qbeta = qbeta - ginv(Q2) %*% Q1

    ## Refresh mu, the risk-set sums, the baseline and the residuals
    mu <- exp(X %*% qbeta)

    dRbet <- sapply(1:sum(n), function(i) {
      sum(mu * (Time >= Time[i]))
    })
    Rbet.min <- min(dRbet[Status == 1])
    interval <- c(Rbet.min - sum(Status), Rbet.min - 1)
    lambet <- uniroot(getlambda, interval, tol = .Machine$double.eps^0.75,
                      dRbet = dRbet, delta = Status)$root

    baseF <- sapply(Time, function(tmj) {
      sum((Time <= tmj)[Status == 1] / (dRbet[Status == 1] - lambet))
    })

    S1 <- (Status - mu * baseF)

    ## Stopping rule
    if (any(abs(qbeta - beta1) > eps) & SK1 <= itermax) {
      beta1 <- qbeta
      SK1 <- SK1 + 1
    } else break
  }

  convergence <- (SK1 <= itermax)
  list(beta = qbeta, convergence = convergence)
}


#' Sandwich variance of the QIF estimator
#'
#' Computes the sandwich formula for the estimator returned by \code{qeq},
#' using the same pair of basis matrices as in the fit.
#'
#' @param Time vector of right-censored follow-up times.
#' @param Status event indicator, 1 = observed failure, 0 = right-censored.
#' @param X covariate matrix, one row per observation.
#' @param id cluster label, of the same length as \code{Time}.
#' @param beta coefficients returned by \code{qeq}.
#' @param corstr working correlation structure used in the fit.
#'
#' @return a list with the variance vector \code{var_beta} and the standard
#'   errors \code{sd_beta}.
#'
#' @export
varqif <- function(Time, Status, X, id, beta, corstr) {
  Kn <- length(id)
  K <- length(unique(id))
  n <- as.vector(table(id))

  ## Conditional mean of the promotion time at the fitted coefficients
  mu <- exp(X %*% beta)

  ## Risk-set sums, Lagrange multiplier and cumulative baseline hazard
  dRbet <- sapply(1:sum(n), function(i) {
    sum(mu * (Time >= Time[i]))
  })
  Rbet.min <- min(dRbet[Status == 1])
  interval <- c(Rbet.min - sum(Status), Rbet.min - 1)
  lambet <- uniroot(getlambda, interval, tol = .Machine$double.eps^0.75,
                    dRbet = dRbet, delta = Status)$root

  baseF <- sapply(Time, function(tmj) {
    sum((Time <= tmj)[Status == 1] / (dRbet[Status == 1] - lambet))
  })

  ## Pseudo-response and residual vector
  baseF1 <- baseF
  baseF1[baseF1 == 0] <- 1e-8
  S1 <- (Status - mu * baseF)

  be <- beta
  mu = exp(X %*% beta)
  g1 <- rep(1, Kn)
  xxxx <- X
  gg1 <- g1

  ## Storage for the aggregated extended score, its covariance and its
  ## derivative; the dimensions double when a second basis matrix is used
  if (corstr == "independence") {
    VA1 <- matrix(0, dim(X)[2], dim(X)[2])
    G = matrix(0, dim(X)[2], 1)
    C = matrix(0, dim(X)[2], dim(X)[2])
  } else {
    VA1 <- matrix(0, 2 * dim(X)[2], dim(X)[2])
    G = matrix(0, 2 * dim(X)[2], 1)
    C = matrix(0, 2 * dim(X)[2], 2 * dim(X)[2])
  }

  for (i in 1:K) {
    ## Basis matrices of cluster i: the identity, plus the neighbour matrix of
    ## the working structure
    M1 <- diag(n[i])
    if (corstr == "exchangeable") {
      M2 <- matrix(1, n[i], n[i])
      diag(M2) <- 0
    } else if (corstr == "AR1") {
      M2 <- matrix(0, n[i], n[i])
      M2[1, 2] <- 1
      for (o in 2:(n[i] - 1)) {
        M2[o, o + 1] <- 1
        M2[o, o - 1] <- 1
      }
      M2[n[i], n[i] - 1] <- 1
    }

    ## Derivative of mu with respect to beta
    W1 = diag(baseF[id == i])
    D1 = diag(mu[id == i]) %*% X[id == i, ]

    ## Extended score and its derivative for the first basis matrix
    V1 = MASS::ginv(sqrt(diag(mu[id == i]))) %*% M1 %*% MASS::ginv(sqrt(diag(mu[id == i])))
    G_1 = t(D1) %*% V1 %*% S1[id == i]
    G11 = -t(D1) %*% V1 %*% W1 %*% D1

    ## Second basis matrix, for the dependent structures
    if (corstr != "independence") {
      V2 = MASS::ginv(sqrt(diag(mu[id == i]))) %*% M2 %*% MASS::ginv(sqrt(diag(mu[id == i])))
      G_1 = rbind(G_1, t(D1) %*% V2 %*% S1[id == i])
      G11 = rbind(G11, -t(D1) %*% V2 %*% W1 %*% D1)
    }

    G = G + G_1
    C = C + G_1 %*% t(G_1)
    VA1 <- VA1 + G11
  }

  ## Model-based part of the sandwich
  M = -t(VA1) %*% ginv(C) %*% VA1

  ## Empirical part of the sandwich, accumulated over the clusters
  fdv <- rep(0, dim(X)[2])
  fdm <- matrix(0, dim(X)[2], dim(X)[2])
  for (i in 1:K) {
    z22 <- X[id == i, ]
    mu22 <- mu[id == i]
    mu22m <- diag(mu22, n[i], n[i])
    baseF01 <- baseF[id == i]
    G2 <- diag(baseF01)
    c22 <- Status[id == i]
    g11 <- g1[id == i]
    C2 <- (c22) - mu22 * baseF01
    M1 <- diag(n[i])
    if (corstr == "exchangeable") {
      M2 <- matrix(1, n[i], n[i])
      diag(M2) <- 0
    } else if (corstr == "AR1") {
      M2 <- matrix(0, n[i], n[i])
      M2[1, 2] <- 1
      for (o in 2:n[i] - 1) {
        M2[o, o + 1] <- 1
        M2[o, o - 1] <- 1
      }
      M2[n[i], n[i] - 1] <- 1
    }
    ## Extended empirical term, one block per basis matrix
    if (corstr == "independence") {
      fdv0 = t(mu22m %*% z22) %*% MASS::ginv(sqrt(mu22m)) %*% M1 %*% MASS::ginv(sqrt(mu22m)) %*% C2
    } else {
      fdv0 = rbind(t(mu22m %*% z22) %*% MASS::ginv(sqrt(mu22m)) %*% M1 %*% MASS::ginv(sqrt(mu22m)) %*% C2,
                   t(mu22m %*% z22) %*% MASS::ginv(sqrt(mu22m)) %*% M2 %*% MASS::ginv(sqrt(mu22m)) %*% C2)
    }

    fdv <- t(VA1) %*% ginv(C) %*% fdv0
    fdm1 <- fdv %*% t(fdv)
    fdm <- fdm + fdm1
  }

  ## Sandwich variance and standard errors
  vcm <- ginv(M) %*% fdm %*% t(ginv(M))
  var_beta <- diag(as.matrix(vcm))
  sd_beta <- sqrt(var_beta)
  list(var_beta = var_beta, sd_beta = sd_beta)
}