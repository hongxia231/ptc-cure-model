getlambda <- function(lam,dRbet,delta){

  val <- sum(1/(dRbet[delta==1]-lam)) - 1
  return(val)

}








#' Title General estimation equations for the covariate coefficients estimation
#'
#' @description Estimation the covariate coefficients using the GEE approach.
#'
#' @param Time right censored data which is the follow up time.
#' @param Status right censored data which is the follow up time.
#' @param X a matrix of covariates that that may have effect on the failure times.
#' @param beta the initial value of the covariate coefficients.
#' @param id a vector which identifies the clusters. The length of \code{id} should be the same as the number of observations.
#' @param eps tolerance for convergence. Iteration stops once the relative change in deviance is less than \code{eps}.
#' @param corstr a character string specifying the correlation structure. The following are permitted: \code{independence}, \code{exchangeable} and \code{AR1}.
#' @param itermax specifies the maximum iteration number. If the convergence criterion is not met, the iteration will be stopped after \code{itermax} iterations and
#' the estimates will be based on the last iteration.
#'
#' @export geq

#'Time: 随访时间的右删失数据。
#'Status: 右删失数据对应的生存状态（例如，1表示事件发生，0表示删失）。
#'X: 一个协变量矩阵，包含可能影响生存时间的变量。
#'beta: 协变量系数的初始值。
#'id: 用于标识每个聚类（例如患者、组等）。id的长度应与Time和Status的长度一致。
#'eps: 收敛容忍度。如果偏差的相对变化小于eps，则停止迭代。
#'corstr: 相关结构的字符字符串，可以是independence（独立性）、exchangeable（可交换性）或AR1（一阶自回归）。
#'itermax: 最大迭代次数。如果在最大迭代次数内未达到收敛标准，则返回最后一次迭代的估计值。



geq <- function(Time, Status, X, beta, id, eps, corstr, itermax) {


  t11 <- sort(Time[Status==1])
  kk <- sum(Status)
  K <- length(unique(id))
  n <- as.vector(table(id))
  gbeta <- beta1 <-beta

  mu <- exp(X %*% gbeta )

#'t11: 存储事件发生的时间点，并按升序排列。
#'kk: 事件发生的次数。
#'K: 聚类的数量（每个id表示一个聚类）。
#'n: 各个聚类的大小。
#'gbeta: 当前的协变量系数（从beta开始）。
#'mu: 计算的预期值（即基于当前beta的生存率）。


  dRbet <- sapply(1:sum(n),function(i){
    sum( mu*(Time>=Time[i]) )
  })
#'计算每个观测值的累计生存率（dRbet），即计算从该时间点及以后所有事件的贡献。

  Rbet.min <- min(dRbet[Status==1])
  interval <- c(Rbet.min-sum(Status),Rbet.min-1)
  lambet <- uniroot(getlambda,interval,tol = .Machine$double.eps^0.75,
                    dRbet=dRbet,delta=Status)$root

#'Rbet.min: 计算 dRbet 中所有 Status == 1 的元素的最小值。
#这一步的目的是找到事件发生的最小累计生存率。
#'uniroot: 这是一个R中的函数，用于在给定区间内求解一个一元函数的零点（即使得函数值为零的点）。uniroot 函数的参数包括：
#'getlambda: 要求解零点的函数。
#'interval: 求解零点的区间。
#'tol: 求解的容忍度，指定计算零点时的精度。
#'dRbet: 传递给 getlambda 函数的额外参数，这里是每个观测值的累计生存率。
#'delta: 传递给 getlambda 函数的额外参数，这里是 Status 向量，表示每个观测值的生存状态。
#'uniroot 函数通过在 interval 区间内找到一个零点，使得 getlambda 函数的值接近零。最后，它返回这个零点值，并将其存储在 lambet 变量中。


  baseF <- sapply(Time,function(tmj){
    sum( (Time<=tmj)[Status==1]/(dRbet[Status==1]-lambet) )
  })
#计算每个时间点的基准生存函数（baseF），这是每个观察值在某一时间点的事件发生的概率。

  baseF1 <- baseF
  baseF1[baseF1==0] <- 1e-08

  newY1 <- Status/baseF1
  W1 <- diag( baseF )

  res <- as.vector((newY1 - mu)/sqrt(mu))
#计算每个观测值的标准化残差。

  rres <- 0
  pphi <- sum(res^2)/(sum(n) - dim(X)[2] )
  resm <- matrix(0, ncol = K, nrow = max(n))
  for (i in 1:K) {
    resm[1:n[i], i] <- res[id == i]
  }
  res <- resm
  res <- t(res)
  if(corstr=="independence"){
    rho <- 0
  }else if(corstr=="exchangeable"){
    for (i in 1:K) {
      if (n[i] == 1){
        rres <- rres + res[i, 1] }else {
          for (j in 1:(n[i] - 1)) rres <- rres + res[i, j] * sum(res[i, (j + 1):n[i]])
        }
    }
    rho <- (pphi^(-1)) * rres/(sum(n * (n - 1))/2 -dim(X)[2]  )

  }else if(corstr=="AR1"){
    for (i in 1:K) {
      if (n[i] == 1)
        rres <- rres + res[i, 1] else {
          for (j in 1:(n[i] - 1)) rres <- rres + res[i, j] * res[i, j+1]
        }
    }
    rho <- (pphi^(-1)) * rres/(sum((n - 1)) - dim(X)[2]  )

  }

  S1 <- (Status - mu*baseF)
  SK1 <- 1
  repeat{

    if(corstr=="independence"){
      QC <- diag(n[1])
    }else if(corstr=="exchangeable"){
      QC=matrix(rho,n[1],n[1])
      diag(QC)=1
    }else if(corstr=="AR1"){
      exponent <- abs(matrix(1:n[1] - 1, nrow = n[1], ncol = n[1], byrow = TRUE) - (1:n[1] - 1))
      QC=rho^exponent
    }

    W1=diag(baseF[id==1])
    D1=diag(mu[id==1])%*%X[id==1,]
    V1=ginv( sqrt(diag(mu[id==1])) )%*%(pphi^(-1)*ginv(QC))%*%ginv( sqrt(diag(mu[id==1])) )
    G=t(D1)%*%V1%*%S1[id==1]
    G1=-t(D1)%*%V1%*%W1%*%D1
#对应的两个广义估计方程，一个是G1是对beta求导，用于后面N-R迭代公式的（第一个个体）

    for(i in 2:K)
    {
      if(corstr=="independence"){
        QC <- diag(n[i])
      }else if(corstr=="exchangeable"){
        QC=matrix(rho,n[i],n[i])
        diag(QC)=1
      }else if(corstr=="AR1"){
        exponent <- abs(matrix(1:n[i] - 1, nrow = n[i], ncol = n[i], byrow = TRUE) - (1:n[i] - 1))
        QC=rho^exponent
      }

      W1=diag(baseF[id==i])
      D1=diag(mu[id==i])%*%(X[id==i,])
      V1=ginv( sqrt(diag(mu[id==i])) )%*%(pphi^(-1)*ginv(QC))%*%ginv( sqrt(diag(mu[id==i])) )

      G_1=t(D1)%*%V1%*%S1[id==i]
      G=G+G_1


      G11=-t(D1)%*%V1%*%W1%*%D1
      G1=G1+G11

    }


    gbeta=gbeta-ginv(G1)%*%G

    mu <- exp(X %*% gbeta )

    dRbet <- sapply(1:sum(n),function(i){
      sum( mu*(Time>=Time[i]) )
    })
    Rbet.min <- min(dRbet[Status==1])
    interval <- c(Rbet.min-sum(Status),Rbet.min-1)
    lambet <- uniroot(getlambda,interval,tol = .Machine$double.eps^0.75,
                      dRbet=dRbet,delta=Status)$root

    baseF <- sapply(Time,function(tmj){
      sum( (Time<=tmj)[Status==1]/(dRbet[Status==1]-lambet) )
    })

    S1 <- (Status - mu*baseF)

    if( any(abs( gbeta-beta1)>eps) & SK1 <= itermax ) {
      beta1 <- gbeta
      SK1 <- SK1 + 1
    }else break
  }
  convergence <- (SK1 <= itermax)
  list(beta = gbeta, rho = rho, convergence=convergence,baseFF=baseF)
}

getlambda <- function(lam,dRbet,delta){

  val <- sum(1/(dRbet[delta==1]-lam)) - 1
  return(val)

}


#' Title General estimation equations for the covariate coefficients estimation
#'
#' @description Estimation the covariate coefficients using the GEE approach.
#'
#' @param Time right censored data which is the follow up time.
#' @param Status right censored data which is the follow up time.
#' @param X a matrix of covariates that that may have effect on the failure times.
#' @param beta the initial value of the covariate coefficients.
#' @param id a vector which identifies the clusters. The length of \code{id} should be the same as the number of observations.
#' @param eps tolerance for convergence. Iteration stops once the relative change in deviance is less than \code{eps}.
#' @param corstr a character string specifying the correlation structure. The following are permitted: \code{independence}, \code{exchangeable} and \code{AR1}.
#' @param itermax specifies the maximum iteration number. If the convergence criterion is not met, the iteration will be stopped after \code{itermax} iterations and
#' the estimates will be based on the last iteration.
#'
#' @export geq




geq_BIC <- function(Time, Status, X, beta, id, eps, matrix_inverse_estimated, itermax) {


  t11 <- sort(Time[Status==1])
  kk <- sum(Status)
  K <- length(unique(id))
  n <- as.vector(table(id))
  gbeta <- beta1 <-beta

  mu <- exp(X %*% gbeta )


  dRbet <- sapply(1:sum(n),function(i){
    sum( mu*(Time>=Time[i]) )
  })

  Rbet.min <- min(dRbet[Status==1])
  interval <- c(Rbet.min-sum(Status),Rbet.min-1)
  lambet <- uniroot(getlambda,interval,tol = .Machine$double.eps^0.75,
                    dRbet=dRbet,delta=Status)$root

  baseF <- sapply(Time,function(tmj){
    sum( (Time<=tmj)[Status==1]/(dRbet[Status==1]-lambet) )
  })

  baseF1 <- baseF
  baseF1[baseF1==0] <- 1e-08

  newY1 <- Status/baseF1
  W1 <- diag( baseF )

  res <- as.vector((newY1 - mu)/sqrt(mu))
#计算每个观测值的标准化残差。

  pphi <- sum(res^2)/(sum(n) - dim(X)[2] )
 



  S1 <- (Status - mu*baseF)
  SK1 <- 1
  repeat{

 QC <- matrix_inverse_estimated


    W1=diag(baseF[id==1])
    D1=diag(mu[id==1])%*%X[id==1,]
    V1=ginv( sqrt(diag(mu[id==1])) )%*%(pphi^(-1)*QC)%*%ginv( sqrt(diag(mu[id==1])) )
    G=t(D1)%*%V1%*%S1[id==1]
    G1=-t(D1)%*%V1%*%W1%*%D1
#对应的两个广义估计方程，一个是G1是对beta求导，用于后面N-R迭代公式的（第一个个体）

    for(i in 2:K)
    {
    QC <- matrix_inverse_estimated


      W1=diag(baseF[id==i])
      D1=diag(mu[id==i])%*%(X[id==i,])
      V1=ginv( sqrt(diag(mu[id==i])) )%*%(pphi^(-1)*QC)%*%ginv( sqrt(diag(mu[id==i])) )

      G_1=t(D1)%*%V1%*%S1[id==i]
      G=G+G_1


      G11=-t(D1)%*%V1%*%W1%*%D1
      G1=G1+G11

    }


    gbeta=gbeta-ginv(G1)%*%G

    mu <- exp(X %*% gbeta )

    dRbet <- sapply(1:sum(n),function(i){
      sum( mu*(Time>=Time[i]) )
    })
    Rbet.min <- min(dRbet[Status==1])
    interval <- c(Rbet.min-sum(Status),Rbet.min-1)
    lambet <- uniroot(getlambda,interval,tol = .Machine$double.eps^0.75,
                      dRbet=dRbet,delta=Status)$root

    baseF <- sapply(Time,function(tmj){
      sum( (Time<=tmj)[Status==1]/(dRbet[Status==1]-lambet) )
    })

    S1 <- (Status - mu*baseF)

    if( any(abs( gbeta-beta1)>eps) & SK1 <= itermax ) {
      beta1 <- gbeta
      SK1 <- SK1 + 1
    }else break
  }
  convergence <- (SK1 <= itermax)
  list(beta = gbeta, convergence=convergence)
}

getlambda <- function(lam,dRbet,delta){

  val <- sum(1/(dRbet[delta==1]-lam)) - 1
  return(val)

}


#' Title  Estimate Variance of coefficients estimation from the GEE approach with a sandwich formula
#'
#' @description Calculate the variance estimates using the sandwich formula.
#'
#' @param Time right censored data which is the follow up time.
#' @param Status the censoring indicator, normally 0 = event of interest happens, and 0 = censoring
#' @param X a matrix of covariates that may have effect on the failure times.
#' @param id a vector which identifies the clusters. The length of \code{id} should be the same as the number of observations.
#' @param beta covariate coefficients estimation from GEE method.
#' @param corstr a character string specifying the correlation structure. The following are permitted: \code{independence}, \code{exchangeable} and \code{AR1}.
#'
#' @export vargee

vargee <- function(Time, Status, X, id, beta, corstr) {
  Kn<- length(id)
  K <- length(unique(id))
  n <- as.vector(table(id))

  mu <- exp(X %*% beta )

  dRbet <- sapply(1:sum(n),function(i){
    sum( mu*(Time>=Time[i]) )
  })
  Rbet.min <- min(dRbet[Status==1])
  interval <- c(Rbet.min-sum(Status),Rbet.min-1)
  lambet <- uniroot(getlambda,interval,tol = .Machine$double.eps^0.75,
                    dRbet=dRbet,delta=Status)$root

  baseF <- sapply(Time,function(tmj){
    sum( (Time<=tmj)[Status==1]/(dRbet[Status==1]-lambet) )
  })

  baseF1 <- baseF
  baseF1[baseF1==0] <- 1e-8
  S1 <- (Status - mu*baseF)

  Y1 <- Status/baseF1

  be <- beta
  g1 <- rep(1,Kn)
  S1=Y1-mu
  res <- as.vector((Y1 - mu)/sqrt(mu))
  rres <- 0
  pphi <- sum(res^2)/(sum(n) - dim(X)[2])

  resm <- matrix(0, ncol = K, nrow = max(n))
  for (i in 1:K) {
    resm[1:n[i], i] <- res[id == i]
  }
  res <- resm
  res <- t(res)
  if(corstr=="exchangeable"){
    for (i in 1:K) {
      if (n[i] == 1)
        rres <- rres + res[i, 1] else {
          for (j in 1:(n[i] - 1)) rres <- rres + res[i, j] * sum(res[i, (j + 1):n[i]])
        }
    }
    rho <- (pphi^(-1)) * rres/(sum(n * (n - 1))/2 -dim(X)[2] )
  }else if(corstr=="AR1"){
    for (i in 1:K) {
      if (n[i] == 1)
        rres <- rres + res[i, 1] else {
          for (j in 1:(n[i] - 1)) rres <- rres + res[i, j] * res[i, j+1]
        }
    }
    rho <- (pphi^(-1)) * rres/(sum((n - 1)) - dim(X)[2]  )
  }


  z2 <- X
  c2 <- Status
  mu2 <- exp(z2 %*% be)
  baseF0 <- baseF
  ABC1 <- rep(0, K)
  VA1 <- matrix(0, dim(z2)[2], dim(z2)[2])
  for (v in 1:dim(z2)[2]) {
    for (w1 in 1:dim(z2)[2]) {
      for (i in 1:K) {

        if(corstr=="independence"){
          QC <- diag(n[i])
        }else if(corstr=="exchangeable"){
          QC=matrix(rho,n[i],n[i])
          diag(QC)=1
        }else if(corstr=="AR1"){
          exponent <- abs(matrix(1:n[i] - 1, nrow = n[i], ncol = n[i], byrow = TRUE) - (1:n[i] - 1))
          QC=rho^exponent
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
        ABC1[i] <- A2 %*% (B2 %*%  C2 - D2 %*% G2 %*% E2)
      }
      VA1[v, w1] <- sum(ABC1) * (pphi^(-1))
      ABC1 <- rep(0, K)
    }
  }


  M <- -VA1

  fdv <- rep(0, dim(X)[2])
  fdm <- matrix(0,dim(X)[2], dim(X)[2] )
  for (i in 1:K) {
    z22 <- X[id == i, ]
    mu22 <- mu[id == i]
    g11 <- g1[id == i]
    mu22m <- diag(mu22, n[i], n[i])
    baseF01 <- baseF[id == i]

    c22 <- c2[id == i]
    C2 <- (c22) - mu22 * baseF01
    if(corstr=="independence"){
      Q1 <- diag(n[i])
    }else  if(corstr=="exchangeable"){
      Q1=matrix(rho,n[i],n[i])
      diag(Q1)=1
    }else if(corstr=="AR1"){
      exponent <- abs(matrix(1:n[i] - 1, nrow = n[i], ncol = n[i], byrow = TRUE) - (1:n[i] - 1))
      Q1=rho^exponent
    }
    fdv <- t(mu22m %*% z22) %*% ginv(sqrt(mu22m) %*% Q1 %*% sqrt(mu22m) * pphi) %*% C2
    fdm1 <- fdv %*% t(fdv)
    fdm <- fdm + fdm1
  }

  vcm <- ginv(M) %*% fdm %*% t(ginv(M))
  var_beta <- diag( as.matrix(vcm) )
  sd_beta <- sqrt(var_beta)
  list(var_beta = var_beta, sd_beta = sd_beta)
}

vargee_BIC <- function(Time, Status, X, id, beta, matrix_inverse_estimated) {
  Kn<- length(id)
  K <- length(unique(id))
  n <- as.vector(table(id))

  mu <- exp(X %*% beta )

  dRbet <- sapply(1:sum(n),function(i){
    sum( mu*(Time>=Time[i]) )
  })
  Rbet.min <- min(dRbet[Status==1])
  interval <- c(Rbet.min-sum(Status),Rbet.min-1)
  lambet <- uniroot(getlambda,interval,tol = .Machine$double.eps^0.75,
                    dRbet=dRbet,delta=Status)$root

  baseF <- sapply(Time,function(tmj){
    sum( (Time<=tmj)[Status==1]/(dRbet[Status==1]-lambet) )
  })

  baseF1 <- baseF
  baseF1[baseF1==0] <- 1e-8
  S1 <- (Status - mu*baseF)

  Y1 <- Status/baseF1

  be <- beta
  g1 <- rep(1,Kn)
  S1=Y1-mu
  res <- as.vector((Y1 - mu)/sqrt(mu))
  rres <- 0
  pphi <- sum(res^2)/(sum(n) - dim(X)[2])

  resm <- matrix(0, ncol = K, nrow = max(n))
  for (i in 1:K) {
    resm[1:n[i], i] <- res[id == i]
  }
  res <- resm
  res <- t(res)
 


  z2 <- X
  c2 <- Status
  mu2 <- exp(z2 %*% be)
  baseF0 <- baseF
  ABC1 <- rep(0, K)
  VA1 <- matrix(0, dim(z2)[2], dim(z2)[2])
  for (v in 1:dim(z2)[2]) {
    for (w1 in 1:dim(z2)[2]) {
      for (i in 1:K) {

       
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
        ABC1[i] <- A2 %*% (B2 %*%  C2 - D2 %*% G2 %*% E2)
      }
      VA1[v, w1] <- sum(ABC1) * (pphi^(-1))
      ABC1 <- rep(0, K)
    }
  }


  M <- -VA1

  fdv <- rep(0, dim(X)[2])
  fdm <- matrix(0,dim(X)[2], dim(X)[2] )
  for (i in 1:K) {
    z22 <- X[id == i, ]
    mu22 <- mu[id == i]
    g11 <- g1[id == i]
    mu22m <- diag(mu22, n[i], n[i])
    baseF01 <- baseF[id == i]

    c22 <- c2[id == i]
    C2 <- (c22) - mu22 * baseF01

      Q1 <- matrix_inverse_estimated


    fdv <- t(mu22m %*% z22) %*% ginv(sqrt(mu22m)) %*% Q1 %*% ginv(sqrt(mu22m) * pphi) %*% C2
    fdm1 <- fdv %*% t(fdv)
    fdm <- fdm + fdm1
  }

  vcm <- ginv(M) %*% fdm %*% t(ginv(M))
  var_beta <- diag( as.matrix(vcm) )
  sd_beta <- sqrt(var_beta)
  list(var_beta = var_beta, sd_beta = sd_beta)
}


#' Title Estimation the covariate coefficients using the QIF approach
#'
#' @description Estimation the covariate coefficients using the QIF approach.
#'
#' @param Time right censored data which is the follow up time.
#' @param Status right censored data which is the follow up time.
#' @param X a matrix of covariates that that may have effect on the failure times.
#' @param beta the initial value of the covariate coefficients.
#' @param id a vector which identifies the clusters. The length of \code{id} should be the same as the number of observations.
#' @param eps tolerance for convergence. The default is \code{eps = 1e-6}. Iteration stops once the relative change in deviance is less than \code{eps}.
#' @param corstr a character string specifying the correlation structure. The following are permitted: \code{independence}, \code{exchangeable} and \code{AR1}.
#' @param itermax specifies the maximum iteration number. If the convergence criterion is not met, the iteration will be stopped after \code{itermax} iterations and
#' the estimates will be based on the last iteration.
#'
#' @export qeq

qeq <- function(Time, Status, X, beta, id, eps, corstr, itermax) {


  t11 <- sort(Time[Status==1])
  kk <- sum(Status)
  K <- length(unique(id))
  n <- as.vector(table(id))
  qbeta <- beta1 <-beta

  mu <- exp(X %*% qbeta )

  dRbet <- sapply(1:sum(n),function(i){
    sum( mu*(Time>=Time[i]) )
  })
  Rbet.min <- min(dRbet[Status==1])
  interval <- c(Rbet.min-sum(Status),Rbet.min-1)
  lambet <- uniroot(getlambda,interval,tol = .Machine$double.eps^0.75,
                    dRbet=dRbet,delta=Status)$root

  baseF <- sapply(Time,function(tmj){
    sum( (Time<=tmj)[Status==1]/(dRbet[Status==1]-lambet) )
  })

  SK1 <- 1
  repeat{
    mu <- exp(X %*% qbeta )
    S1 <- Status - mu * baseF
    if(corstr=="independence"){
      G=matrix(0,dim(X)[2],1)
      C=matrix(0,dim(X)[2],dim(X)[2])
      G1=matrix(0,dim(X)[2],dim(X)[2])
    }else{
      G=matrix(0,2*dim(X)[2],1)
      C=matrix(0,2*dim(X)[2],2*dim(X)[2])
      G1=matrix(0,2*dim(X)[2],dim(X)[2])
    }
    for (i in 1:K) {
      M1 <-  diag(n[i])
      if(corstr=="exchangeable"){
        M2 <- matrix(1,n[i],n[i])
        diag(M2) <- 0
      }else if(corstr=="AR1"){
        M2 <- matrix(0,n[i],n[i])
        M2[1,2]<-1
        for(o in 2:(n[i]-1)){             #改
          M2[o,o+1] <-1
          M2[o,o-1] <-1
        }
        M2[n[i],n[i]-1]<-1
      }

      W1=diag(baseF[id==i])
      D1=diag(mu[id==i])%*%(as.matrix(X[id==i,]))

      V1=MASS::ginv( sqrt(diag(mu[id==i])) )%*%M1%*%MASS::ginv( sqrt(diag(mu[id==i])) )
      G_1=-t(D1)%*%V1%*%S1[id==i]
      VA1 <- t(D1)%*%V1%*%W1%*%D1
      if( corstr!="independence"){
        V2=MASS::ginv( sqrt(diag(mu[id==i])) )%*%M2%*%MASS::ginv( sqrt(diag(mu[id==i])) )
        G_1=rbind(G_1,t(D1)%*%V2%*%S1[id==i])
        VA1=rbind( VA1,-t(D1)%*%V2%*%W1%*%D1)
      }
      G=G+G_1
      C=C+G_1%*%t(G_1)
      G1<-G1 +  VA1
    }


    Q1=t(G1)%*%ginv(C)%*%G
    Q2=t(G1)%*%ginv(C)%*%G1


    qbeta=qbeta-ginv(Q2)%*%Q1

    mu <- exp(X %*% qbeta )

    dRbet <- sapply(1:sum(n),function(i){
      sum( mu*(Time>=Time[i]) )
    })
    Rbet.min <- min(dRbet[Status==1])
    interval <- c(Rbet.min-sum(Status),Rbet.min-1)
    lambet <- uniroot(getlambda,interval,tol = .Machine$double.eps^0.75,
                      dRbet=dRbet,delta=Status)$root

    baseF <- sapply(Time,function(tmj){
      sum( (Time<=tmj)[Status==1]/(dRbet[Status==1]-lambet) )
    })

    S1 <- (Status - mu*baseF)

    if( any(abs( qbeta-beta1)>eps) & SK1 <= itermax) {
      beta1 <- qbeta
      SK1 <- SK1 + 1
    }else break
  }

  convergence <- (SK1 <= itermax)
  list(beta = qbeta, convergence=convergence)
}

#' Title  Estimate Variance of coefficients estimation from the QIF approach with a sandwich formula
#'
#' @description Calculate the variance estimates using the sandwich formula.
#'
#' @param Time right censored data which is the follow up time.
#' @param Status the censoring indicator, normally 0 = event of interest happens, and 0 = censoring
#' @param X a matrix of covariates that may have effect on the failure times.
#' @param id a vector which identifies the clusters. The length of \code{id} should be the same as the number of observations.
#' @param beta covariate coefficients estimation from QIF method.
#' @param corstr a character string specifying the correlation structure. The following are permitted: \code{independence}, \code{exchangeable} and \code{AR1}.
#'
#' @export varqif

varqif <- function(Time, Status, X, id, beta, corstr) {
  Kn<- length(id)
  K <- length(unique(id))
  n <- as.vector(table(id))
  mu <- exp(X %*% beta )
  
  dRbet <- sapply(1:sum(n),function(i){
    sum( mu*(Time>=Time[i]) )
  })
  Rbet.min <- min(dRbet[Status==1])
  interval <- c(Rbet.min-sum(Status),Rbet.min-1)
  lambet <- uniroot(getlambda,interval,tol = .Machine$double.eps^0.75,
                    dRbet=dRbet,delta=Status)$root
  
  baseF <- sapply(Time,function(tmj){
    sum( (Time<=tmj)[Status==1]/(dRbet[Status==1]-lambet) )
  })
  baseF1 <- baseF
  baseF1[baseF1==0] <- 1e-8
  S1 <- (Status - mu*baseF)
  
  be <- beta
  mu=exp(X%*%beta)
  g1 <- rep(1,Kn)
  xxxx <- X
  gg1 <- g1
  
  
  if(corstr=="independence"){
    VA1 <- matrix(0, dim(X)[2], dim(X)[2])
    G=matrix(0,dim(X)[2],1)
    C=matrix(0,dim(X)[2],dim(X)[2])
  }else{
    VA1 <- matrix(0, 2*dim(X)[2], dim(X)[2])
    G=matrix(0,2*dim(X)[2],1)
    C=matrix(0,2*dim(X)[2],2*dim(X)[2])
  }
  
  
  for (i in 1:K) {
    M1 <-  diag(n[i])
    if(corstr=="exchangeable"){
      M2 <-	matrix(1,n[i],n[i])
      diag(M2) <- 0
    }else if(corstr=="AR1"){
      M2 <-	matrix(0,n[i],n[i])
      M2[1,2]<-1
      for(o in 2:(n[i]-1)){
        M2[o,o+1] <-1
        M2[o,o-1] <-1
      }
      M2[n[i],n[i]-1]<-1
    }
    
    W1=diag(baseF[id==i])
    D1=diag(mu[id==i])%*%X[id==i,]
    V1=MASS::ginv( sqrt(diag(mu[id==i])) )%*%M1%*%MASS::ginv( sqrt(diag(mu[id==i])) )
    G_1=t(D1)%*%V1%*%S1[id==i]
    G11=-t(D1)%*%V1%*%W1%*%D1
    
    if(corstr!="independence"){
      V2=MASS::ginv( sqrt(diag(mu[id==i])) )%*%M2%*%MASS::ginv( sqrt(diag(mu[id==i])) )
      G_1=rbind(G_1,t(D1)%*%V2%*%S1[id==i])
      G11=rbind(G11,-t(D1)%*%V2%*%W1%*%D1)
    }
    
    G=G+G_1
    C=C+G_1%*%t(G_1)
    VA1<-VA1+G11
  }
  
  M= -t(VA1)%*% ginv(C)%*%VA1
  
  fdv <- rep(0, dim(X)[2])
  fdm <- matrix(0,dim(X)[2], dim(X)[2] )
  for (i in 1:K) {
    z22 <- X[id == i, ]
    mu22 <- mu[id == i]
    mu22m <- diag(mu22, n[i], n[i])
    baseF01 <- baseF[id == i]
    G2 <- diag( baseF01)
    c22 <- Status[id == i]
    g11 <- g1[id == i]
    C2 <- (c22) - mu22 *baseF01
    M1 <- diag(n[i])
    if(corstr=="exchangeable"){
      M2 <- matrix(1,n[i],n[i])
      diag(M2) <- 0
    }else if(corstr=="AR1"){
      M2 <- matrix(0,n[i],n[i])
      M2[1,2]<-1
      for(o in 2:n[i]-1){
        M2[o,o+1] <-1
        M2[o,o-1] <-1
      }
      M2[n[i],n[i]-1]<-1
    }
    if(corstr=="independence"){
      fdv0= t(mu22m%*%z22)%*%MASS::ginv(sqrt(mu22m))%*%M1%*%MASS::ginv(sqrt(mu22m))%*%C2
    }else{
      fdv0= rbind(t(mu22m%*%z22)%*%MASS::ginv(sqrt(mu22m))%*%M1%*%MASS::ginv(sqrt(mu22m))%*%C2 ,
                  t(mu22m%*%z22)%*%MASS::ginv(sqrt(mu22m))%*%M2%*%MASS::ginv(sqrt(mu22m))%*%C2 )
    }
    
    fdv <- t(VA1)%*%ginv(C)%*%fdv0
    fdm1 <- fdv %*% t(fdv)
    fdm <- fdm + fdm1
  }
  vcm <- ginv(M) %*% fdm %*% t(ginv(M))
  var_beta <- diag( as.matrix(vcm)  )
  sd_beta <- sqrt(var_beta)
  list(var_beta = var_beta, sd_beta = sd_beta)
}

