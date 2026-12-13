###############################################################################
## 07-application-teeth.R
##
## Tooth-loss application (Section 5 of the paper): the `Teeth` data of the
## Dental Longitudinal Study, distributed with the R package MST.
##
## The script
##   1. builds the tooth-level covariate matrix XX from the `Teeth` records;
##   2. keeps the patients who contribute exactly ten teeth, so that the
##      cluster size is constant;
##   3. fits the marginal promotion time cure model by GEE under an
##      independence, an exchangeable and an AR(1) working correlation
##      structure, and by QIF under the exchangeable and the AR(1) structure;
##   4. estimates the working correlation structure with the LARS procedure of
##      05-lars.R and refits the GEE with the selected matrix, both as it is
##      and after adding a multiple of the identity;
##   5. prints the estimates together with the square roots of the sandwich
##      variances (the entries of Table 9).
##
## The script needs 01-functions.R (geq, vargee, qeq, varqif, geq_BIC,
## vargee_BIC) and the packages MST, MASS, lars and their dependencies.
## A single data set is analysed, so every result matrix has one row and the
## estimates are stored in row 1.
###############################################################################

library(MST)
library(dplyr)
library(survival)
library(npcure)
library(survminer)
library(MASS)

## ---------------------------------------------------------------------------
## Data preparation
## ---------------------------------------------------------------------------
data("Teeth")
Data <- Teeth

## Tooth-level covariates: the variables x1, ..., x21 of the data set are given
## readable names; the ones commented out are not used in the model
Data$mobil <- Data$x1
Data$mobil_bin <- ifelse(Data$mobil > 0, 1, 0)   # binary mobility
Data$bleed <- Data$x2
Data$plaque <- Data$x3
Data$pocket_mean <- Data$x4
Data$pocket_max <- Data$x5
Data$cal_mean <- Data$x6
Data$cal_max <- Data$x7
#Data$fm_mean <- Data$x8
#Data$fgm_max <- Data$x9
#Data$mg <- Data$x10
Data$filled <- Data$x11
#Data$new_decay <- Data$x12
#Data$recur_decay <- Data$x13
Data$dfs <- Data$x14
Data$crown <- Data$x15
Data$endo <- Data$x16
Data$implant <- Data$x17
Data$filled_tooth <- Data$x20
Data$caries <- Data$x21
####Data$furc_max <- Data$x22
## Furcation involvement as a binary variable:
## 0 = no furcation involvement, 1 = involvement of degree I, II or III
###Data$furc_bin <- ifelse(Data$furc_max>0,1,0)


## ---------------------------------------------------------------------------
## Balanced subset: patients contributing exactly ten teeth
## ---------------------------------------------------------------------------
## Number of teeth per patient
id_count <- table(Data$id)
## Patients with exactly ten teeth
keep_id <- names(id_count[id_count == 10])
## Balanced subset
Data_balanced <- Data[Data$id %in% keep_id, ]
## Number of clusters and the distribution of the cluster sizes
length(unique(Data_balanced$id))
table(table(Data_balanced$id))

teeth_analysis <- Data_balanced
teeth_analysis$id <- as.integer(factor(teeth_analysis$id))

## Step 2: keep only the tooth-level covariates. The patient-level summaries
## (*_ave, *_sum) are dropped because they duplicate the tooth-level
## measurements and would introduce collinearity into XX.


## Categorical covariates as indicators
teeth_analysis$crown_bin <- ifelse(teeth_analysis$crown == "No Crown", 0, 1)
teeth_analysis$endo_bin <- ifelse(teeth_analysis$endo == "No Endo Therapy", 0, 1)
teeth_analysis$implant_bin <- ifelse(teeth_analysis$implant == "No Implant", 0, 1)
teeth_analysis$filledtooth_bin <- ifelse(teeth_analysis$filled_tooth == "Filled", 1, 0)
teeth_analysis$caries_bin <- ifelse(teeth_analysis$caries == "Decayed", 1, 0)

# ========== Design matrix XX: an intercept plus 14 tooth-level covariates ==========
NN <- 15
XX <- matrix(1, nrow = length(teeth_analysis$id), ncol = NN)

XX[, 2] <- teeth_analysis$mobil_bin
XX[, 3] <- teeth_analysis$bleed
XX[, 4] <- teeth_analysis$plaque
XX[, 5] <- teeth_analysis$pocket_mean
XX[, 6] <- teeth_analysis$pocket_max
XX[, 7] <- teeth_analysis$cal_mean
XX[, 8] <- teeth_analysis$cal_max
XX[, 9] <- teeth_analysis$filled
XX[, 10] <- teeth_analysis$dfs
XX[, 11] <- teeth_analysis$crown_bin
XX[, 12] <- teeth_analysis$endo_bin
XX[, 13] <- teeth_analysis$implant_bin
XX[, 14] <- teeth_analysis$filledtooth_bin
XX[, 15] <- teeth_analysis$caries_bin


## ---------------------------------------------------------------------------
## GEE, independence working correlation
## ---------------------------------------------------------------------------
beta <- rep(0, NN)
eps <- 1e-6
corstr <- 'independence'
itermax <- 500
id <- teeth_analysis$id
geebeta = matrix(0, 1, NN)
baseFF <- list()

GE = geq(teeth_analysis$time, teeth_analysis$event, XX, beta, id, eps, corstr, itermax)
geebeta[1, ] = rbind(GE$beta[1:NN, ])
baseFF[[1]] = GE$baseFF


#### GEE variance
geevar = matrix(0, 1, NN)
beta <- geebeta[1, ]
V = vargee(teeth_analysis$time, teeth_analysis$event, XX, id, beta, corstr)
geevar[1, ] = c(V$var_beta)

## Estimates
geebeta
## Variances
geevar


## ---------------------------------------------------------------------------
## GEE, exchangeable working correlation
## ---------------------------------------------------------------------------
beta <- rep(0, NN)
id <- teeth_analysis$id
eps <- 1e-6
corstr <- 'exchangeable'
itermax <- 500

geebeta_EXC = matrix(0, 1, NN)
GE_EXC = geq(teeth_analysis$time, teeth_analysis$event, XX, beta, id, eps, corstr, itermax)
geebeta_EXC[1, ] = rbind(GE_EXC$beta[1:NN, ])

#### GEE variance
geevar_EXC = matrix(0, 1, NN)
beta <- geebeta_EXC[1, ]
V = vargee(teeth_analysis$time, teeth_analysis$event, XX, id, beta, corstr)
geevar_EXC[1, ] = c(V$var_beta)

geebeta_EXC
geevar_EXC


## ---------------------------------------------------------------------------
## QIF, exchangeable working correlation
## ---------------------------------------------------------------------------
beta <- rep(0, NN)
id <- teeth_analysis$id
eps <- 1e-6
corstr <- 'exchangeable'
itermax <- 500

qifbeta_EXC = matrix(0, 1, NN)
Qi_EXC = qeq(teeth_analysis$time, teeth_analysis$event, XX, beta, id, eps, corstr, itermax)
qifbeta_EXC[1, ] = rbind(Qi_EXC$beta[1:NN, ])


### QIF variance
qifvar_EXC = matrix(0, 1, NN)
beta <- qifbeta_EXC[1, ]
Vi = varqif(teeth_analysis$time, teeth_analysis$event, XX, id, beta, corstr)
qifvar_EXC[1, ] = c(Vi$var_beta)

qifbeta_EXC
qifvar_EXC


## ---------------------------------------------------------------------------
## GEE, AR(1) working correlation
## ---------------------------------------------------------------------------
beta <- rep(0, NN)
id <- teeth_analysis$id
eps <- 1e-6
corstr <- 'AR1'
itermax <- 500

geebeta_AR1 = matrix(0, 1, NN)
GE_AR1 = geq(teeth_analysis$time, teeth_analysis$event, XX, beta, id, eps, corstr, itermax)
geebeta_AR1[1, ] = rbind(GE_AR1$beta[1:NN, ])


#### GEE variance
geevar_AR1 = matrix(0, 1, NN)
beta <- geebeta_AR1[1, ]
V = vargee(teeth_analysis$time, teeth_analysis$event, XX, id, beta, corstr)
geevar_AR1[1, ] = c(V$var_beta)

geebeta_AR1
geevar_AR1

## ---------------------------------------------------------------------------
## QIF, AR(1) working correlation
## ---------------------------------------------------------------------------
beta <- rep(0, NN)
id <- teeth_analysis$id
eps <- 1e-6
corstr <- 'AR1'
itermax <- 500

qifbeta_AR1 = matrix(0, 1, NN)
Qi_AR1 = qeq(teeth_analysis$time, teeth_analysis$event, XX, beta, id, eps, corstr, itermax)
qifbeta_AR1[1, ] = rbind(Qi_AR1$beta[1:NN, ])


### QIF variance
qifvar_AR1 = matrix(0, 1, NN)
beta <- qifbeta_AR1[1, ]
Vi = varqif(teeth_analysis$time, teeth_analysis$event, XX, id, beta, corstr)
qifvar_AR1[1, ] = c(Vi$var_beta)



library(MASS)
library(ncvreg)
library(msgps)
library(msaenet)
library(glmnet)
library(lars)

## ---------------------------------------------------------------------------
## Estimation of the working correlation structure by LARS
## ---------------------------------------------------------------------------
matrix_inverse_lars_res = list()

## Number of times each number m of eigenvector basis matrices is selected
# count <- rep(0, (n-1))
count <- rep(0, 10)

## The application has a single data set
lll = 1

print(lll)

t2 <- teeth_analysis$time
c1 <- teeth_analysis$event
xxx <- XX
id <- teeth_analysis$id

## Number of clusters and the cluster size
K <- length(unique(id))
n <- length(id) / K


## Coefficients of the independence fit, used as starting values
beta_independence = matrix(geebeta, nrow = 1, ncol = NN, byrow = FALSE)
## betainit is a column vector
betainit = matrix(beta_independence[lll, ], ncol = 1)   # starting values from the independence fit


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


## Sample correlation matrix of the residuals
mat_time = matrix(0, nrow = K, ncol = n)
for (i in 1:n) {
  for (j in 1:K) {
    ## Residual of subject i in cluster j
    mat_time[j, i] = S1[id == j][i]
  }
}
cor_matrix = cor(mat_time, method = "kendall")


## Sample correlation matrix of the residuals, recomputed with the inverse
## used by the expansion below
mat_time = matrix(0, nrow = K, ncol = n)
for (i in 1:n) {
  for (j in 1:K) {
    ## Residual of subject i in cluster j
    mat_time[j, i] = S1[id == j][i]
  }
}
cor_matrix = cor(mat_time, method = "kendall")
cor_matrix_inverse = ginv(cor_matrix)


## ---------------------------------------------------------------------------
## Functions used by the selection
## ---------------------------------------------------------------------------

## Basis matrices: the identity of order n, followed by the m leading
## eigenvector outer products of the sample correlation matrix. The number of
## cluster members is n.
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


## Response of the basis expansion, stacked over the clusters
Y_variabel = function(K, D1, B_diag, cor_matrix_inverse, baseF1, S1) {
  Y = numeric(0)
  for (i in 1:K) {
    tem_y = (t(matrix((D1[id == i, ]), ncol = NN))) %*% (diag(B_diag[id == i])) %*% cor_matrix_inverse %*% (diag(B_diag[id == i])) %*% diag(baseF1[id == i]) %*% S1[id == i]
    Y = c(Y, tem_y)
  }
  return(matrix(Y, ncol = 1))
}

## ---------------------------------------------------------------------------
## Design matrix of the basis expansion: column j holds the contribution of
## the basis matrix mid[[j]]
X_variable = function(m, K, D1, B_diag, mid, baseF1, S1)
{
  m = m + 1
  X = matrix(0, NN * K, m)   ## NN covariates; change the number here if the
                             ## model has a different number of covariate
                             ## coefficients
  for (j in 1:m) {
    x1_col = numeric(0)
    for (i in 1:K) {
      tem_x = (t(matrix((D1[id == i, ]), ncol = NN))) %*% (diag(B_diag[id == i])) %*% mid[[j]] %*% (diag(B_diag[id == i])) %*% diag(baseF1[id == i]) %*% S1[id == i]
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

## BIC criterion for a candidate (m, bda): a discrepancy between the sample
## inverse correlation matrix and the estimated one, plus a penalty for the
## number of non-zero basis coefficients
BIC_lamada = function(K, beta_eatimate, cor_matrix_inverse, corr_matrix_estimated)

{
  non_zero_count = length(which(unlist(list(beta_eatimate)) != 0))

  BIC = K * (norm(as.vector(cor_matrix_inverse - corr_matrix_estimated), type = "2")) / norm(as.vector(cor_matrix_inverse + corr_matrix_estimated), type = "2") + log(K) * non_zero_count
  return(list(BIC, corr_matrix_estimated))
}


## ---------------------------------------------------------------------------
## Search over m and bda
## ---------------------------------------------------------------------------

## One row per candidate: m, bda, BIC
result_k_bda = data.frame()
for (m in 1:(n - 1)) {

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

    ## Coefficients in U are left unpenalised, those in V are penalised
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


## All candidates reaching the smallest BIC, the largest bda being kept among
## them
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

## Estimated inverse working correlation matrix
corr_matrix_estimated = matrix_estimated(n = n, m = m, beta_eatimate = beta_new, mid = mid)
matrix_inverse_lars_res[[lll]] = corr_matrix_estimated


## Frequency of each selected m
count


#matrix_inverse_lars_res = list()

#matrix_inverse_lars = list()

## ---------------------------------------------------------------------------
## GEE with the LARS-selected working correlation matrix
## ---------------------------------------------------------------------------
beta <- rep(0, NN)
id <- teeth_analysis$id
eps <- 1e-6
itermax <- 500
geebeta_LARS = matrix(0, 1, NN)

GEB = geq_BIC(teeth_analysis$time, teeth_analysis$event, XX, beta, id, eps, matrix_inverse_lars_res[[1]], itermax)
geebeta_LARS[1, ] = rbind(GEB$beta[1:NN, ])


#### GEE_LARS variance
geevar_LARS = matrix(0, 1, NN)
beta <- geebeta_LARS[1, ]
V = vargee_BIC(teeth_analysis$time, teeth_analysis$event, XX, id, beta, matrix_inverse_lars_res[[1]])
geevar_LARS[1, ] = c(V$var_beta)


geebeta_LARS
geevar_LARS


library(MASS)


## ---------------------------------------------------------------------------
## GEE with a shifted working correlation matrix, j * I added
## ---------------------------------------------------------------------------
Mat <- matrix(0, nrow = 10, ncol = 10)   ## order equal to the cluster size
diag(Mat) <- 1

##### GEE_LARS
beta <- rep(0, NN)
id <- teeth_analysis$id
eps <- 1e-6
itermax <- 500
geebeta_LARS1 <- matrix(0, 1, NN)

GEB1 = geq_BIC(teeth_analysis$time, teeth_analysis$event, XX, beta, id, eps, matrix_inverse_lars_res[[1]] + Mat, itermax)
geebeta_LARS1[1, ] = rbind(GEB1$beta[1:NN, ])

#### GEE_LARS variance
geevar_LARS1 = matrix(0, 1, NN)
beta <- geebeta_LARS1[1, ]
V = vargee_BIC(teeth_analysis$time, teeth_analysis$event, XX, id, beta, matrix_inverse_lars_res[[1]] + Mat)
geevar_LARS1[1, ] = c(V$var_beta)


geebeta_LARS1
geevar_LARS1

geebeta_LARS
geevar_LARS


## ---------------------------------------------------------------------------
## Estimates and standard errors (Table 9)
## ---------------------------------------------------------------------------
## Estimates
geebeta
geevar

geebeta_EXC
geevar_EXC
qifbeta_EXC
qifvar_EXC

geebeta_AR1
geevar_AR1
qifbeta_AR1
qifvar_AR1

geebeta_LARS
geevar_LARS

geebeta_LARS1
geevar_LARS1


## Estimates with the standard errors, obtained as the square roots of the
## sandwich variances
geebeta
sqrt(geevar)

geebeta_EXC
sqrt(geevar_EXC)
qifbeta_EXC
sqrt(qifvar_EXC)

geebeta_AR1
sqrt(geevar_AR1)
qifbeta_AR1
sqrt(qifvar_AR1)

geebeta_LARS
sqrt(geevar_LARS)

geebeta_LARS1
sqrt(geevar_LARS1)