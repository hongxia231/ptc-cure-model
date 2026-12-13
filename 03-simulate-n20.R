

remove(list = ls())

library(Matrix)
library(miscTools)
library(maxLik)  # solve MLE
library(nleqslv)
library("foreign")
library(numDeriv)  # Hessian matrix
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
#-----

Transform2 <- function(x) {
  
  
  r.num = nrow(x) 
  y = list()
  
  for(r in 1:r.num){
    y[[r]] = x[r,]
  }
  
  return(y)
}
#-------
GetSimltData = function(replication){
  
  
  GetRandom <- function() {
    
    
    repeat{
      
      mar_var<-1
      ar1_cor <- function(n, r) {
        exponent <- abs(matrix(1:n - 1, nrow = n, ncol = n, byrow = TRUE) - (1:n - 1))
        r^exponent
      }
      
  

     exc_block <- matrix(corr1, 5, 5)
     exc_block1 <- matrix(corr1, 10, 10)
     diag(exc_block) <- 1
 diag(exc_block1) <- 1
     ar_block <- toeplitz(corr1^(0:4)) 
     r1<- as.matrix(bdiag(exc_block,exc_block1, ar_block))


    exc_block <- matrix(corr2, 5, 5)
    exc_block1 <- matrix(corr2, 10, 10)
     diag(exc_block) <- 1
 diag(exc_block1) <- 1
     ar_block <- toeplitz(corr2^(0:4)) 
     r2<- as.matrix(bdiag(exc_block,exc_block1,  ar_block))


      rz=matrix(0.7,n,n);diag(rz) <- 1
      icr=matrix(0,K,n) 
      Z <- array(0,c(n,length(beta.true),K))
      
      for (g in 1:K)
      {
        
        repeat{  
          Zg <- matrix(1, nrow = n, ncol = length(beta.true))
          Z0 = 1
          
          
          mnorm1 <- mvrnorm(n=1,mu=rep(0,n),Sigma= rz   ) 
          Z1 <- as.numeric(mnorm1 >=0)#rbinom(n,1,0.5)
          mnorm2 <- mvrnorm(n=1,mu=rep(0,n),Sigma= rz   ) 
          Z2 <- pnorm(mnorm2,0,1) + nu#runif(n,0,1) + nu
          Zg[,1] <- Z0
          Zg[,2] <- Z1;Zg[,3] <- Z2
          p= exp(-exp(Zg %*% beta.true))  
          icr1=try(ep(mu=p, R=r1, n=n, nRep=1)$y[1,],silent=TRUE) 
          if(is(icr1,"try-error")==FALSE)  
            break
        } 
        
        attributes(icr1)$names<-NULL
        
        icr[g,]=icr1
        
        Z[,,g]=Zg
        
      }
      print(c("nu",nu,mean(icr)))
      if(abs(mean(icr)-CureR)<0.005) {
        print(c("nu",nu))
        break
      }
      
    }
    
    tt=matrix(0,K,n)
    
    for(i in 1:K)
    {    
      icr11 <-icr[i,]
      
      mnorm <- mvrnorm(n=1,mu=rep(0,n),Sigma=r2   ) 
      
      x=Z[,,i] 
      u = pnorm(mnorm,0,1) * (1 - exp(-exp(x %*% beta.true)) )
      
      
      for(m in 1:n){
        if (icr11[m] == 0) {
          tt[i,m]= uniroot(function(t) { 1-exp(-F_0(t) * exp(x[m,]%*%beta.true)) - u[m]}, c(0, tau))$root  
          if(tt[i,m]==0) tt[i,m]<-1e-8
        }else{tt[i,m]<- Inf }
      }
      
    }      
    
    
    t1=as.vector(t(tt))   
    xxx=apply( Z, 2, rbind) 
    repeat{
      censor <- runif(K*n, 1e-8, c0)
      t2 = pmin(t1,censor)
      c1 <- rep(0, times = K*n)
      c1[t1 <= censor] <- 1
      print(c(c0,1-mean(c1)))
      if(abs(1-mean(c1) - CenR) < 0.005){
        print(c("c0",c0))
        break
      }
    }  
    print(1-mean(c1))
    return(list(Y = t2, delta = c1, Z = xxx))
  }

  Y = matrix(0, nrow = replication, ncol = K*n)
  delta = matrix(0, nrow = replication, ncol = K*n)
  Z = vector("list",replication) 
  
  for(i in 1:replication){ 
    temp = GetRandom()
    Y[i,] = temp$Y
    delta[i,] = temp$delta
    Z[[i]] = temp$Z
  }
  
  
  RC = apply(delta,1,function(x) sum(x==0)/length(x))
  RC = mean(RC)  # right-censoring rate
  
  
  temp = NULL
  for(i in 1:replication){
    CR =  mean(exp(-exp(Z[[i]] %*% beta.true)))
    temp[i] = CR
  }
  CR = mean(temp)  # Cure rate
  
  print(replication)
  return(list(Y = Y, delta = delta, Z = Z, RC = RC, CR =CR))
}
##############################






## main progress

#1000组
beta.true <- matrix(c(-0.5,1,1))

#CureR <- 0.1; CenR <- 0.15;nu <- 0.7
#CureR <- 0.4; CenR <- 0.45;nu <- -0.5
CureR <- 0.85; CenR <- 0.87;nu <- -2.5

c0 <- 3
#(0,0) (0.2,0.4) (0.4,0.8)
corr1 <- 0.4
corr2 <- 0.8
K <- 100
n <- 20 #sample size
tau <- 1.5
replication <- 1000


F_0 = function(t){
  f =  (1-exp(-2*t)) / (1-exp(-2*tau)) * ifelse(0<=t&t<=tau,1,0)    
  return(f)
}

# Get Data
data = GetSimltData(replication)  # Y and delta is 400 * n, Z[[r]] is 400 * 3


data$CR;data$RC



#100，20，3bl,强，高




