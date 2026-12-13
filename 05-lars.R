###############################################################################
## 05-lars.R
##
## The proposed procedure: estimation of the working correlation structure of
## the marginal promotion time cure model by an eigenvector basis selected
## with LARS.
##
## Outline, for every simulated data set
##   1. residuals of the independence fit are turned into a sample correlation
##      matrix, and the inverse of that matrix, estimated with Kendall's tau;
##   2. the eigenvector basis of the sample correlation matrix gives, together
##      with the identity, the candidate basis matrices M_1, ..., M_m;
##   3. the coefficients of the basis expansion are estimated by a SCAD-type
##      adaptive penalty, solved with the LARS path over a grid of the
##      penalty parameter bda;
##   4. the pair (m, bda) minimising a BIC criterion is kept, the largest bda
##      being chosen among ties;
##   5. the resulting matrix is plugged into the GEE of 01-functions.R
##      (functions geq_BIC / vargee_BIC) as the inverse working correlation
##      matrix, and the estimates, sandwich variances, coverage probabilities
##      and mean squared errors are reported.
##
## The script reads the simulated data `data`, the independence fit `geebeta`
## and the estimated baseline `baseFF` from 02/03 and 04, and leaves the list
## `matrix_inverse_lars_res` with one estimated inverse correlation matrix per
## replication. It depends on 01-functions.R.
###############################################################################

library(MASS)
library(ncvreg)
library(msgps)
library(msaenet)
library(glmnet)
library(lars)

## Estimated inverse working correlation matrix of every replication
matrix_inverse_lars_res = list()

## Number of times each number m of eigenvector basis matrices is selected
count <- rep(0, (n - 1))
# count <- rep(0, 10)


for (lll in 1:replication) {
  #for (lll in 1:1) {

  print(lll)

  ## Data of the current replication
  t2 <- data$Y[lll, ]
  c1 <- data$delta[lll, ]
  xxx <- data$Z[[lll]]
  id <- rep((1:K), each = n)

  ## Number of clusters and the cluster size implied by id
  K <- length(unique(id))
  n <- length(id) / K

  ## Coefficients of the independence fit, used as starting values
  beta_independence = matrix(geebeta, nrow = replication, ncol = 3, byrow = FALSE)
  ## betainit is a column vector
  betainit = matrix(beta_independence[lll, ], ncol = 1)

  ## Residuals of the independence fit
  X1 = xxx
  baseF <- baseFF[[lll]]
  baseF1 <- baseF
  baseF1[baseF1 == 0] <- 1e-08
  indepence_y = c1 / baseF1

  mu <- exp(X1 %*% betainit)
  newY1 <- c1 / baseF1
  W1 <- diag(baseF)
  S1 = newY1 - mu

  ## Derivative of mu with respect to beta, stacked over the clusters
  D1 = diag(mu[id == 1]) %*% diag(rep(1, n)) %*% (X1[id == 1, ])
  for (i in 2:K)
  { D1 = rbind(D1, diag(mu[id == i]) %*% diag(rep(1, n)) %*% (X1[id == i, ])) }

  ## Square root of the inverse of the diagonal variance matrix, B = mu^(-1/2)
  B = sqrt(solve(diag(as.vector(mu))))
  B_diag = diag(B)

  ## Sample correlation matrix of the residuals, and its inverse
  mat_time = matrix(0, nrow = K, ncol = n)
  for (i in 1:n) {
    for (j in 1:K) {
      ## Residual of subject i in cluster j
      mat_time[j, i] = S1[id == j][i]
    }
  }
  cor_matrix = cor(mat_time, method = "kendall")
  cor_matrix_inverse = ginv(cor_matrix)


  ## -------------------------------------------------------------------------
  ## Functions used by the selection
  ## -------------------------------------------------------------------------

  ## Basis matrices: the identity of order n, followed by the m leading
  ## eigenvector outer products of the sample correlation matrix. The number
  ## of cluster members is n.
  eigen_vectors_multiply = function(cor_matrix, m, n) {

    eigen_result <- eigen(cor_matrix)

    eigen_values <- eigen_result$values
    eigen_vectors <- eigen_result$vectors

    ## Eigenvalues in decreasing order
    sorted_indices <- order(eigen_values, decreasing = TRUE)
    sorted_eigen_values <- eigen_values[sorted_indices]
    sorted_eigen_vectors <- eigen_vectors[, sorted_indices]

    ## The m leading eigenvectors
    selected_eigen_vectors <- sorted_eigen_vectors[, 1:m, drop = FALSE]

    ## Outer product of each selected eigenvector
    result_matrices <- lapply(1:m, function(i) selected_eigen_vectors[, i] %*% t(selected_eigen_vectors[, i]))

    ## The identity is placed first so that the expansion starts at the
    ## independence structure
    mid = c(list(diag(n)), result_matrices)
    return(mid)
  }


  ## Response of the basis expansion, stacked over the clusters: for cluster i
  ## it is D_i' B_i C^{-1} B_i diag(baseF_i) S1_i
  Y_variabel = function(K, D1, B_diag, cor_matrix_inverse, baseF1, S1) {
    Y = numeric(0)
    for (i in 1:K) {
      tem_y = (t(matrix((D1[id == i, ]), ncol = 3))) %*% (diag(B_diag[id == i])) %*% cor_matrix_inverse %*% (diag(B_diag[id == i])) %*% diag(baseF1[id == i]) %*% S1[id == i]
      Y = c(Y, tem_y)
    }
    return(matrix(Y, ncol = 1))
  }

  ## Design matrix of the basis expansion: column j holds the contribution of
  ## the basis matrix mid[[j]]
  X_variable = function(m, K, D1, B_diag, mid, baseF1, S1)
  {
    m = m + 1
    X = matrix(0, 3 * K, m)   ## three covariates; change the number here if
                              ## the model has a different number of covariate
                              ## coefficients
    for (j in 1:m) {
      x1_col = numeric(0)
      for (i in 1:K) {
        tem_x = (t(matrix((D1[id == i, ]), ncol = 3))) %*% (diag(B_diag[id == i])) %*% mid[[j]] %*% (diag(B_diag[id == i])) %*% diag(baseF1[id == i]) %*% S1[id == i]
        x1_col = c(x1_col, tem_x)
      }
      X[, j] = x1_col
    }
    return(X)
  }

  ## Working correlation matrix implied by a coefficient vector: the weighted
  ## sum of the basis matrices
  matrix_estimated = function(n, m, beta_eatimate, mid)
  {
    corr_matrix_estimated = matrix(0, ncol = n, nrow = n)
    m = m + 1
    ## m basis matrices plus the identity, which is stored as mid[[1]]
    for (i in 1:m) {
      corr_matrix_estimated = corr_matrix_estimated + beta_eatimate[i] * mid[[i]]
    }
    return(corr_matrix_estimated)
  }

  ## BIC criterion for a candidate (m, bda): a discrepancy between the
  ## sample inverse correlation matrix and the estimated one, plus a penalty
  ## for the number of non-zero basis coefficients
  BIC_lamada = function(K, beta_eatimate, cor_matrix_inverse, corr_matrix_estimated)

  {
    non_zero_count = length(which(unlist(list(beta_eatimate)) != 0))

    BIC = K * (norm(as.vector(cor_matrix_inverse - corr_matrix_estimated), type = "2")) / norm(as.vector(cor_matrix_inverse + corr_matrix_estimated), type = "2") + log(K) * non_zero_count
    return(list(BIC, corr_matrix_estimated))
  }


  ## -------------------------------------------------------------------------
  ## Search over m and bda
  ## -------------------------------------------------------------------------

  ## One row per candidate: m, bda, BIC
  result_k_bda = data.frame()
  for (m in 1:(n - 1)) {
    #for (m in 1:10) {

    mid = eigen_vectors_multiply(cor_matrix = cor_matrix, m = m, n = n)
    Y_1 = Y_variabel(K = K, D1 = D1, B_diag = B_diag, cor_matrix_inverse = cor_matrix_inverse, baseF1 = baseF1, S1 = S1)
    X_1 = X_variable(m = m, K = K, D1 = D1, B_diag = B_diag, mid = mid, baseF1 = baseF1, S1 = S1)

    ## Unpenalised least squares fit of the basis expansion (no intercept)
    ## b_star <- coef(lm(Y_1 ~ X_1))
    b_star <- coef(lm(Y_1 ~ X_1 - 1))


    for (bda in seq(0, 1, 0.002)) {

      ## Adaptive weights from the derivative of the SCAD penalty; the first
      ## coefficient, which belongs to the identity, is never penalised
      weights_adaptive <- sapply(1:(m + 1), function(k) {
        lambda = bda
        a <- 3.7
        b_k_star <- b_star[k]
        if (k == 1) {
          0
        } else if (abs(b_k_star) <= lambda) {
          lambda
        } else if (abs(b_k_star) <= a * lambda) {
          (a * lambda - abs(b_k_star)) / (a - 1)
        } else {
          0
        }

      })
      weights_adaptive <- as.numeric(weights_adaptive)

      ## Coefficients in U are left unpenalised, those in V are penalised;
      ## this is Algorithm 2 of Zou and Li (2008)
      for (i in 1:1) {

        ## Step 0: split the basis coefficients into U and V
        U <- which(weights_adaptive == 0)   # derivative equal to zero
        V <- which(weights_adaptive > 0)    # derivative strictly positive

        if (length(V) == 0) {
          ## All coefficients are shrunk to zero
          beta_new <- b_star
          break
        }

        ## Step 1b and 1c: project Y_1 and X_1 on the orthogonal complement of
        ## the columns in U, and rescale the columns in V

        if (length(U) > 0) {
          X_U <- X_1[, U, drop = FALSE]

          ## Projection matrix H_U = X_U (X_U' X_U)^{-1} X_U'
          if (ncol(X_U) > 0) {
            ## QR decomposition for numerical stability
            qr_U <- qr(X_U)
            Q_U <- qr.Q(qr_U)
            H_U <- tcrossprod(Q_U)   # Q_U %*% t(Q_U)

            ## Adjusted response and design
            y_star_star <- Y_1 - H_U %*% Y_1
            X_V_star <- X_1 - H_U %*% X_1
            X_V_star_star <- X_V_star[, V, drop = FALSE] * (bda / weights_adaptive[V])

          } else {
            y_star_star <- Y_1
            X_V_star_star <- X_1[, V, drop = FALSE] * (bda / weights_adaptive[V])
          }
        } else {
          y_star_star <- Y_1
          X_V_star_star <- X_1[, V, drop = FALSE] * (bda / weights_adaptive[V])
        }

        ## Step 2: solve the resulting lasso problem along the LARS path

        lars_fit <- lars(X_V_star_star, y_star_star,
                         type = "lasso",
                         intercept = FALSE,
                         normalize = FALSE)

        ## Coefficients at the point of the path that corresponds to bda:
        ## lars() returns the whole path, so the matching value is looked up
        beta_v_star <- coef(lars_fit, s = bda, mode = "lambda")


        ## Step 3: final coefficients
        if (length(V) > 0) {
          beta_new <- rep(0, m)

          ## Coefficients of the penalised block
          beta_new[V] <- beta_v_star * (bda / weights_adaptive[V])

          ## Coefficients of the unpenalised block, updated by least squares
          if (length(U) > 0) {
            if (length(V) > 0) {
              ## Residual after removing the fit of the penalised block
              y_resid <- Y_1 - X_V_star_star %*% beta_v_star

              if (length(U) > 0) {
                X_U_sub <- X_1[, U, drop = FALSE]
                if (ncol(X_U_sub) > 0) {
                  beta_u_hat <- solve(crossprod(X_U_sub), crossprod(X_U_sub, y_resid))
                  beta_new[U] <- beta_u_hat
                }
              }
            }
          }
        }
      }
      beta_new


      ## Correlation matrix implied by the coefficients, and its BIC
      corr_matrix_estimated = matrix_estimated(n = n, m = m, beta_eatimate = beta_new, mid = mid)
      bic_bda = BIC_lamada(K = K, beta_eatimate = beta_new, cor_matrix_inverse = cor_matrix_inverse, corr_matrix_estimated = corr_matrix_estimated)

      #print( bic_bda )
      pair = c(m, bda, bic_bda[[1]])
      result_k_bda = rbind(result_k_bda, pair)
    }
  }


  ## All candidates reaching the smallest BIC, the largest bda being kept
  ## among them
  min_value <- min(result_k_bda[, 3])
  optimal_set <- result_k_bda[result_k_bda[, 3] == min_value, ]
  best_idx <- which.max(optimal_set[, 2])
  bda <- optimal_set[best_idx, 2]
  m <- optimal_set[best_idx, 1]
  ## Selected number of eigenvector basis matrices
  print(m)

  count[m] <- count[m] + 1


  ## Refit with the selected m and bda, to store the estimated matrix
  mid = eigen_vectors_multiply(cor_matrix = cor_matrix, m = m, n = n)
  Y_1 = Y_variabel(K = K, D1 = D1, B_diag = B_diag, cor_matrix_inverse = cor_matrix_inverse, baseF1 = baseF1, S1 = S1)
  X_1 = X_variable(m = m, K = K, D1 = D1, B_diag = B_diag, mid = mid, baseF1 = baseF1, S1 = S1)
  b_star <- coef(lm(Y_1 ~ X_1 - 1))

  ## Adaptive weights at the selected bda
  weights_adaptive <- sapply(1:(m + 1), function(k) {
    lambda = bda
    a <- 3.7
    b_k_star <- b_star[k]
    if (k == 1) {
      0
    } else if (abs(b_k_star) <= lambda) {
      lambda
    } else if (abs(b_k_star) <= a * lambda) {
      (a * lambda - abs(b_k_star)) / (a - 1)
    } else {
      0
    }
  })

  weights_adaptive <- as.numeric(weights_adaptive)

  for (i in 1:1) {

    U <- which(weights_adaptive == 0)
    V <- which(weights_adaptive > 0)
    if (length(V) == 0) {
      beta_new <- b_star
      break
    }
    if (length(U) > 0) {
      X_U <- X_1[, U, drop = FALSE]

      if (ncol(X_U) > 0) {
        qr_U <- qr(X_U)
        Q_U <- qr.Q(qr_U)
        H_U <- tcrossprod(Q_U)   # Q_U %*% t(Q_U)
        y_star_star <- Y_1 - H_U %*% Y_1
        X_V_star <- X_1 - H_U %*% X_1
        X_V_star_star <- X_V_star[, V, drop = FALSE] * (bda / weights_adaptive[V])
      } else {
        y_star_star <- Y_1
        X_V_star_star <- X_1[, V, drop = FALSE] * (bda / weights_adaptive[V])
      }
    } else {
      y_star_star <- Y_1
      X_V_star_star <- X_1[, V, drop = FALSE] * (bda / weights_adaptive[V])
    }

    lars_fit <- lars(X_V_star_star, y_star_star,
                     type = "lasso",
                     intercept = FALSE,
                     normalize = FALSE)
    beta_v_star <- coef(lars_fit, s = bda, mode = "lambda")

    if (length(V) > 0) {
      beta_new <- rep(0, m)
      beta_new[V] <- beta_v_star * (bda / weights_adaptive[V])
      if (length(U) > 0) {
        if (length(V) > 0) {
          y_resid <- Y_1 - X_V_star_star %*% beta_v_star
          if (length(U) > 0) {
            X_U_sub <- X_1[, U, drop = FALSE]
            if (ncol(X_U_sub) > 0) {
              beta_u_hat <- solve(crossprod(X_U_sub), crossprod(X_U_sub, y_resid))
              beta_new[U] <- beta_u_hat
            }
          }
        }
      }
    }
  }
  beta_new

  ## Estimated inverse working correlation matrix of this replication
  corr_matrix_estimated = matrix_estimated(n = n, m = m, beta_eatimate = beta_new, mid = mid)
  matrix_inverse_lars_res[[lll]] = corr_matrix_estimated
}


## Frequency of each selected m
count


#matrix_inverse_lars_res = list()

#matrix_inverse_lars = list()

## ---------------------------------------------------------------------------
## GEE with the LARS-selected working correlation matrix
## ---------------------------------------------------------------------------
beta <- c(0, 0, 0)
id <- rep((1:K), each = n)
eps <- 1e-6
itermax <- 500

geebeta_LARS = matrix(0, replication, 3)

for (i in 1:replication) {
  print(i)
  GEB = geq_BIC(data$Y[i, ], data$delta[i, ], data$Z[[i]], beta, id, eps, matrix_inverse_lars_res[[i]], itermax)
  geebeta_LARS[i, ] = rbind(GEB$beta[1, ], GEB$beta[2, ], GEB$beta[3, ])
}

#### GEE_LARS variance
geevar_LARS = matrix(0, replication, 3)
geeCI1_LARS = matrix(0, replication, 2)
geeCI2_LARS = matrix(0, replication, 2)
geeCI3_LARS = matrix(0, replication, 2)

for (i in 1:replication) {
  beta <- geebeta_LARS[i, ]
  V = vargee_BIC(data$Y[i, ], data$delta[i, ], data$Z[[i]], id, beta, matrix_inverse_lars_res[[i]])
  geevar_LARS[i, ] = c(V$var_beta)
  geeCI1_LARS[i, ] = c(geebeta_LARS[i, 1] - 1.96 * (V$sd_beta[1]), geebeta_LARS[i, 1] + 1.96 * (V$sd_beta[1]))
  geeCI2_LARS[i, ] = c(geebeta_LARS[i, 2] - 1.96 * (V$sd_beta[2]), geebeta_LARS[i, 2] + 1.96 * (V$sd_beta[2]))
  geeCI3_LARS[i, ] = c(geebeta_LARS[i, 3] - 1.96 * (V$sd_beta[3]), geebeta_LARS[i, 3] + 1.96 * (V$sd_beta[3]))
}


## Bias
mean(geebeta_LARS[, 1]) - (-0.5)
mean(geebeta_LARS[, 2]) - 1
mean(geebeta_LARS[, 3]) - 1

### Variance: mean of the sandwich estimates, then empirical variance
mean(geevar_LARS[, 1])
mean(geevar_LARS[, 2])
mean(geevar_LARS[, 3])
var(geebeta_LARS[, 1])
var(geebeta_LARS[, 2])
var(geebeta_LARS[, 3])

## Coverage probability of the 95% confidence intervals
sum(geeCI1_LARS[, 1] < -0.5 & geeCI1_LARS[, 2] > -0.5) / replication
sum(geeCI2_LARS[, 1] < 1 & geeCI2_LARS[, 2] > 1) / replication
sum(geeCI3_LARS[, 1] < 1 & geeCI3_LARS[, 2] > 1) / replication


## Mean squared error
mse_LARS1 <- var(geebeta_LARS[, 1]) + (mean(geebeta_LARS[, 1]) - (-0.5))^2
mse_LARS2 <- var(geebeta_LARS[, 2]) + (mean(geebeta_LARS[, 2]) - 1)^2
mse_LARS3 <- var(geebeta_LARS[, 3]) + (mean(geebeta_LARS[, 3]) - 1)^2

mse_LARS1
mse_LARS2
mse_LARS3


library(MASS)

## ---------------------------------------------------------------------------
## Sensitivity to a ridge-type shift of the estimated matrix
##
## A multiple of the identity, j * I, is added to the estimated inverse
## working correlation matrix before the GEE fit, and the bias, variance,
## coverage and MSE of the coefficients are recorded for every j.
## ---------------------------------------------------------------------------

## Storage for the results of each j
results_list <- list()
j_values <- seq(0, 1, 0.05)   #(20)
j_index <- 1

for (j in j_values) {
  print(j)
  ## Shift matrix: an (n x n) multiple of the identity, n being the cluster
  ## size of the current scenario
  Mat <- matrix(0, nrow = 20, ncol = 20)
  diag(Mat) <- j

  ##### GEE_LARS
  beta <- c(0, 0, 0)
  id <- rep((1:K), each = n)
  eps <- 1e-6
  itermax <- 500

  geebeta_LARS <- matrix(0, replication, 3)

  for (i in 1:replication) {

    GEB <- geq_BIC(data$Y[i, ], data$delta[i, ], data$Z[[i]], beta, id, eps, (matrix_inverse_lars_res[[i]] + Mat), itermax)
    geebeta_LARS[i, ] <- rbind(GEB$beta[1, ], GEB$beta[2, ], GEB$beta[3, ])
  }

  #### GEE_LARS variance
  geevar_LARS <- matrix(0, replication, 3)
  geeCI1_LARS <- matrix(0, replication, 2)
  geeCI2_LARS <- matrix(0, replication, 2)
  geeCI3_LARS <- matrix(0, replication, 2)

  for (i in 1:replication) {
    beta <- geebeta_LARS[i, ]

    V <- vargee_BIC(data$Y[i, ], data$delta[i, ], data$Z[[i]], id, beta, (matrix_inverse_lars_res[[i]] + Mat))
    geevar_LARS[i, ] <- c(V$var_beta)
    geeCI1_LARS[i, ] <- c(geebeta_LARS[i, 1] - 1.96 * (V$sd_beta[1]),
                          geebeta_LARS[i, 1] + 1.96 * (V$sd_beta[1]))
    geeCI2_LARS[i, ] <- c(geebeta_LARS[i, 2] - 1.96 * (V$sd_beta[2]),
                          geebeta_LARS[i, 2] + 1.96 * (V$sd_beta[2]))
    geeCI3_LARS[i, ] <- c(geebeta_LARS[i, 3] - 1.96 * (V$sd_beta[3]),
                          geebeta_LARS[i, 3] + 1.96 * (V$sd_beta[3]))
  }

  ## Summary measures for the current j
  ## Bias
  bias1 <- mean(geebeta_LARS[, 1]) - (-0.5)
  bias2 <- mean(geebeta_LARS[, 2]) - 1
  bias3 <- mean(geebeta_LARS[, 3]) - 1

  ## Variance: mean of the sandwich estimates
  var_est1 <- mean(geevar_LARS[, 1])
  var_est2 <- mean(geevar_LARS[, 2])
  var_est3 <- mean(geevar_LARS[, 3])

  ## Variance: empirical
  var_emp1 <- var(geebeta_LARS[, 1])
  var_emp2 <- var(geebeta_LARS[, 2])
  var_emp3 <- var(geebeta_LARS[, 3])

  ## Coverage probability of the 95% confidence intervals
  cover1 <- sum(geeCI1_LARS[, 1] < (-0.5) & geeCI1_LARS[, 2] > (-0.5)) / replication
  cover2 <- sum(geeCI2_LARS[, 1] < 1 & geeCI2_LARS[, 2] > 1) / replication
  cover3 <- sum(geeCI3_LARS[, 1] < 1 & geeCI3_LARS[, 2] > 1) / replication

  ## Mean squared error
  mse_LARS1 <- var_emp1 + bias1^2
  mse_LARS2 <- var_emp2 + bias2^2
  mse_LARS3 <- var_emp3 + bias3^2

  ## Results of the current j
  results_list[[j_index]] <- list(
    j = j,
    ## average estimates
    beta_mean = c(mean(geebeta_LARS[, 1]), mean(geebeta_LARS[, 2]), mean(geebeta_LARS[, 3])),
    ## bias
    bias = c(bias1, bias2, bias3),
    ## variance estimates
    var_est = c(var_est1, var_est2, var_est3),
    ## empirical variances
    var_emp = c(var_emp1, var_emp2, var_emp3),
    ## coverage probabilities
    coverage = c(cover1, cover2, cover3),
    ## mean squared errors
    mse = c(mse_LARS1, mse_LARS2, mse_LARS3),
    ## all estimates of the current j
    all_beta1 = geebeta_LARS[, 1],
    all_beta2 = geebeta_LARS[, 2],
    all_beta3 = geebeta_LARS[, 3]
  )

  j_index <- j_index + 1

  ## Summary printed for the current j
  cat("\n===== j =", j, "=====\n")
  cat("Bias (beta1, beta2, beta3):", round(c(bias1, bias2, bias3), 4), "\n")
  cat("Estimated Variance:", round(c(var_est1, var_est2, var_est3), 4), "\n")
  cat("Empirical Variance:", round(c(var_emp1, var_emp2, var_emp3), 4), "\n")
  cat("Coverage Probability:", round(c(cover1, cover2, cover3), 4), "\n")
  cat("MSE:", round(c(mse_LARS1, mse_LARS2, mse_LARS3), 4), "\n")
}

## Results as a data frame, one row per j
results_df <- do.call(rbind, lapply(results_list, function(x) {
  data.frame(
    j = x$j,
    beta1_mean = x$beta_mean[1],
    beta2_mean = x$beta_mean[2],
    beta3_mean = x$beta_mean[3],
    bias1 = x$bias[1],
    bias2 = x$bias[2],
    bias3 = x$bias[3],
    var_est1 = x$var_est[1],
    var_est2 = x$var_est[2],
    var_est3 = x$var_est[3],
    var_emp1 = x$var_emp[1],
    var_emp2 = x$var_emp[2],
    var_emp3 = x$var_emp[3],
    coverage1 = x$coverage[1],
    coverage2 = x$coverage[2],
    coverage3 = x$coverage[3],
    mse1 = x$mse[1],
    mse2 = x$mse[2],
    mse3 = x$mse[3]
  )
}))

## Summary of the results
print(results_df)

## MSE of each coefficient as a function of j
par(mfrow = c(1, 3))
plot(results_df$j, results_df$mse1, type = "b",
     xlab = "j (正则化参数)", ylab = "MSE", main = "beta1的MSE", col = "blue")
plot(results_df$j, results_df$mse2, type = "b",
     xlab = "j (正则化参数)", ylab = "MSE", main = "beta2的MSE", col = "red")
plot(results_df$j, results_df$mse3, type = "b",
     xlab = "j (正则化参数)", ylab = "MSE", main = "beta3的MSE", col = "green")