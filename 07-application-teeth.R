#15
library(MST)
library(dplyr)
library(survival)
library(npcure)
library(survminer)
library(MASS)
# 加载数据
data("Teeth")
Data <- Teeth

# 牙齿层面变量（预处理代码不变）
Data$mobil <- Data$x1
Data$mobil_bin <- ifelse(Data$mobil > 0, 1, 0) # 原有的二分类转换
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
# 分叉受累二分类：0=无分叉病变，1=存在I/II/III度分叉受累
###Data$furc_bin <- ifelse(Data$furc_max>0,1,0)



##282,10
# 统计每个id的牙齿数量
id_count <- table(Data$id)
# 选出恰好10颗牙的患者ID
keep_id <- names(id_count[id_count == 10])
# 筛选平衡子集
Data_balanced <- Data[Data$id %in% keep_id, ]
# 查看聚类数量与每个患者牙齿数
length(unique(Data_balanced$id))
table(table(Data_balanced$id))


teeth_analysis<-Data_balanced
teeth_analysis$id <- as.integer(factor(teeth_analysis$id))

## 第二步：精简协变量（删掉全部`xxx_ave`/`xxx_sum`，避免共线性),患者层面汇总指标`bleed_ave、plaque_ave...`和单牙指标高度重复，直接全部剔除,只保留**牙齿水平变量 + 患者个体特征**，构造 XX 矩阵：


teeth_analysis$crown_bin <- ifelse(teeth_analysis$crown=="No Crown",0,1)
teeth_analysis$endo_bin <- ifelse(teeth_analysis$endo=="No Endo Therapy",0,1)
teeth_analysis$implant_bin <- ifelse(teeth_analysis$implant=="No Implant",0,1)
teeth_analysis$filledtooth_bin <- ifelse(teeth_analysis$filled_tooth=="Filled",1,0)
teeth_analysis$caries_bin <- ifelse(teeth_analysis$caries=="Decayed",1,0)

# ========== 构造XX：删除全部 *_ave/*_sum/*_pct，仅保留牙齿层面变量 ==========
NN <- 15
XX<- matrix(1, nrow =  length(teeth_analysis$id), ncol =NN)

XX[,2] <- teeth_analysis$mobil_bin
XX[,3] <- teeth_analysis$bleed
XX[,4] <- teeth_analysis$plaque
XX[,5] <- teeth_analysis$pocket_mean
XX[,6] <- teeth_analysis$pocket_max
XX[,7] <- teeth_analysis$cal_mean
XX[,8] <- teeth_analysis$cal_max
XX[,9] <- teeth_analysis$filled
XX[,10] <- teeth_analysis$dfs
XX[, 11] <- teeth_analysis$crown_bin
XX[, 12] <- teeth_analysis$endo_bin
XX[, 13] <- teeth_analysis$implant_bin
XX[, 14] <- teeth_analysis$filledtooth_bin
XX[, 15] <- teeth_analysis$caries_bin


####GEE
beta<-rep(0,NN)
eps<-1e-6
corstr<-'independence'
itermax<-500
id<- teeth_analysis$id
geebeta=matrix(0,1,NN)
baseFF<-list()

GE=geq(teeth_analysis$time,teeth_analysis$event, XX, beta,id, eps,corstr, itermax)
geebeta[1,]=rbind(GE$beta[1:NN, ])
baseFF[[1]]=GE$baseFF


####GEE方差
geevar=matrix(0,1,NN)
beta<-geebeta[1,]
V=vargee(teeth_analysis$time,teeth_analysis$event, XX, id, beta, corstr) 
geevar[1,]=c(V$var_beta)

#估计值
geebeta
#方差
geevar






#交换结构
beta<-rep(0,NN)
id<- teeth_analysis$id
eps<-1e-6
corstr<-'exchangeable'
itermax<-500

geebeta_EXC=matrix(0,1,NN)
GE_EXC=geq(teeth_analysis$time,teeth_analysis$event, XX, beta, id, eps,corstr, itermax)
geebeta_EXC[1,]=rbind(GE_EXC$beta[1:NN, ])

####GEE方差
geevar_EXC=matrix(0,1,NN)
beta<-geebeta_EXC[1,]
V=vargee(teeth_analysis$time,teeth_analysis$event, XX, id, beta, corstr) 
geevar_EXC[1,]=c(V$var_beta)

geebeta_EXC
geevar_EXC


#####QIF
beta<-rep(0,NN)
id<- teeth_analysis$id
eps<-1e-6
corstr<-'exchangeable'
itermax<-500

qifbeta_EXC=matrix(0,1,NN)
Qi_EXC=qeq(teeth_analysis$time,teeth_analysis$event, XX, beta, id, eps,corstr, itermax)
qifbeta_EXC[1,]=rbind(Qi_EXC$beta[1:NN, ])


###QIF方差
qifvar_EXC=matrix(0,1,NN)
beta<-qifbeta_EXC[1,]
Vi=varqif(teeth_analysis$time,teeth_analysis$event, XX, id, beta, corstr) 
qifvar_EXC[1,]=c(Vi$var_beta)

qifbeta_EXC
qifvar_EXC



####AR(1)结构
beta<-rep(0,NN)
id<- teeth_analysis$id
eps<-1e-6
corstr<-'AR1'
itermax<-500

geebeta_AR1=matrix(0,1,NN)
GE_AR1=geq(teeth_analysis$time,teeth_analysis$event, XX, beta, id, eps,corstr, itermax)
geebeta_AR1[i,]=rbind(GE_AR1$beta[1:NN, ])


####GEE方差
geevar_AR1=matrix(0,1,NN)
beta<-geebeta_AR1[1,]
V=vargee(teeth_analysis$time,teeth_analysis$event, XX, id, beta, corstr) 
geevar_AR1[1,]=c(V$var_beta)

geebeta_AR1
geevar_AR1

#####QIF
beta<-rep(0,NN)
id<- teeth_analysis$id
eps<-1e-6
corstr<-'AR1'
itermax<-500

qifbeta_AR1=matrix(0,1,NN)
Qi_AR1=qeq(teeth_analysis$time,teeth_analysis$event, XX,beta, id, eps,corstr, itermax)
qifbeta_AR1[1,]=rbind(Qi_AR1$beta[1:NN, ])


###QIF方差
qifvar_AR1=matrix(0,1,NN)     
beta<-qifbeta_AR1[1,]
Vi=varqif(teeth_analysis$time,teeth_analysis$event, XX, id, beta, corstr) 
qifvar_AR1[1,]=c(Vi$var_beta)



  library(MASS)
  library(ncvreg)
  library(msgps)
  library(msaenet)
library(glmnet)
library(lars)

matrix_inverse_lars_res = list()
matrix_inverse_smv =list()

# count <- rep(0, (n-1)) #####用于计算选取的第几个向量的个数
 count <- rep(0, 10) 

lll=1

 print(lll)
  
  t2<-teeth_analysis$time
  c1<-teeth_analysis$event
  xxx<-XX
  id<- teeth_analysis$id
  
  K <- length(unique(id))
   n<-length(id)/K


  beta_independence = matrix(geebeta,nrow =1 ,ncol = NN,byrow =FALSE)
  #这里的betainint为列向量
  betainit=matrix(beta_independence[lll,],ncol=1)#设定的beta值，需要在先使用在独立结构下的beta系数

 
  X1=xxx
baseF<-baseFF[[lll]]
baseF1 <- baseF
baseF1[baseF1==0] <- 1e-08
 indepence_y = c1/baseF1

 mu<-exp(X1%*%betainit)
newY1 <- c1/baseF1
 W1 <- diag( baseF )
S1=newY1-mu

#############mu关于beta求导
D1=diag(mu[id==1])%*%diag(rep(1,n))%*%(X1[id==1,])
 for(i in 2:K)
 { D1=rbind(D1,diag(mu[id==i])%*%diag(rep(1,n))%*%(X1[id==i,])) }

#########B的-1/2
 B =sqrt(solve(diag(as.vector(mu))))
  B_diag=diag(B)


  ##计算样本相关性矩阵的逆
  mat_time = matrix(0,nrow =K,ncol = n )
    for (i in 1:n) {
      for (j in 1:K) {
        #cluster2["id"==1][1]
        mat_time[j,i] = S1[id==j][i]
      }
    }
   cor_matrix=cor(mat_time,method = "kendall")
matrix_inverse_smv[[lll]] =  cor_matrix          #########################################S 对应响应变量

     
  ##计算样本相关性矩阵的逆
  mat_time = matrix(0,nrow =K,ncol = n )
    for (i in 1:n) {
      for (j in 1:K) {
        #cluster2["id"==1][1]
        mat_time[j,i] = S1[id==j][i]                                          #######修改残差
      }
    }
   cor_matrix=cor(mat_time,method = "kendall")
  cor_matrix_inverse = ginv(cor_matrix) 





  eigen_vectors_multiply = function(cor_matrix,m,n){
   
    #求解相关性矩阵的特征向量并构造相关的m个基矩阵
    # 计算特征值和特征向量
    # n为群内的个体数，下面需要添加维度为n的单位矩阵在result_matrices，方便后续的运算
    eigen_result <- eigen(cor_matrix)
    
    # 提取特征值和特征向量
    eigen_values <- eigen_result$values
    eigen_vectors <- eigen_result$vectors
    
    # 根据特征值的大小排序特征向量
    sorted_indices <- order(eigen_values, decreasing = TRUE)
    sorted_eigen_values <- eigen_values[sorted_indices]
    sorted_eigen_vectors <- eigen_vectors[, sorted_indices]
    
    # 选择前k个特征向量
    selected_eigen_vectors <- sorted_eigen_vectors[, 1:m, drop = FALSE]
    
    # 计算相乘得到的矩阵，%*%矩阵相乘，t是转置
    result_matrices <- lapply(1:m, function(i) selected_eigen_vectors[, i] %*% t(selected_eigen_vectors[, i]))
    
    # 输出结果
    #for (i in 1:k) {
    #print(result_matrices[[i]])
    #}
    mid = c(list(diag(n)),result_matrices)#这里的n表示群内个体数
    return(mid)
  }


  Y_variabel = function(K,D1,B_diag,cor_matrix_inverse,baseF1,S1){
    # 第 一个小k为特征及矩阵的个数
    # K为群的个数
    Y =numeric(0)
    for (i in 1:K){
     tem_y = (t(matrix((D1[id==i,]),ncol=NN))) %*% (diag(B_diag[id==i])) %*% cor_matrix_inverse %*%  (diag(B_diag[id==i])) %*% diag(baseF1[id==i]) %*% S1[id==i]
     Y = c(Y,tem_y)
    }
    return(matrix(Y,ncol = 1)) 
  }
  
  #----------------------------------------------#
  X_variable = function(m,K,D1,B_diag,mid,baseF1,S1)
  {
    m=m + 1
    X  = matrix(0,NN*K,m)############################################3个协变量，这里需要更改
    for (j in 1:m){
      x1_col = numeric(0)
      for(i in 1:K){
        tem_x = (t(matrix((D1[id==i,]),ncol=NN))) %*% (diag(B_diag[id==i])) %*% mid[[j]] %*% (diag(B_diag[id==i])) %*% diag(baseF1[id==i]) %*% S1[id==i]
        x1_col = c(x1_col,tem_x)
      }
      X[,j] = x1_col
    }
    return(X)
  }
  
  matrix_estimated = function(n,m,beta_eatimate,mid)
  {
    corr_matrix_estimated = matrix(0,ncol=n,nrow = n)
    m = m +1
    for (i in 1:m){#m+1,基矩阵个数的m，多一个
      corr_matrix_estimated = corr_matrix_estimated + beta_eatimate[i]*mid[[i]]
    }
    return(corr_matrix_estimated)
  }
  ######################################################
  
  BIC_lamada = function(K,beta_eatimate,cor_matrix_inverse,corr_matrix_estimated)
  
  {
    non_zero_count = length(which(unlist(list(beta_eatimate)) != 0))
   
    BIC = K*(norm(as.vector(cor_matrix_inverse-corr_matrix_estimated), type = "2"))/norm(as.vector(cor_matrix_inverse+corr_matrix_estimated), type = "2")+log(K)*non_zero_count
    return(list(BIC,corr_matrix_estimated))
  }
  




result_k_bda = data.frame()
 for (m in 1:(n-1)){


    mid = eigen_vectors_multiply(cor_matrix =cor_matrix,m = m,n = n)
    Y_1 =Y_variabel(K = K,D1 = D1,B_diag = B_diag,cor_matrix_inverse = cor_matrix_inverse,baseF1=baseF1,S1 = S1)
    X_1 = X_variable(m=m,K=K,D1 = D1,B_diag = B_diag,mid = mid,baseF1=baseF1,S1 = S1)


## b_star <- coef(lm(Y_1 ~ X_1))
b_star <- coef(lm(Y_1 ~ X_1 -1))


 # result_k_bda = data.frame()

    for (bda in seq(0,1,0.002)){

# 3. 计算自适应权重 (SCAD导数)                  #b_star[0]不做惩罚
weights_adaptive <- sapply(1:(m+1), function(k) {
lambda = bda
a <-3.7
b_k_star <- b_star[k]
if(k==1){
    0
  }else if (abs(b_k_star) <= lambda) {
        lambda
    } else if (abs(b_k_star) <= a * lambda) {
        (a * lambda - abs(b_k_star)) / (a - 1)
    } else {
        0 
    }

})
weights_adaptive <- as.numeric(weights_adaptive)

#集合U中的系数不做惩罚，只对V中系数进行惩罚
for(i in 1:1){

    # Step 0: 根据当前系数计算U和V集合
      U <- which(weights_adaptive == 0)  # 导数为0的索引
    V <- which(weights_adaptive > 0)   # 导数大于0的索引
    
        if (length(V) == 0) {
      # 所有系数都稀疏
      beta_new <- b_star 
      break
    }

# Step 1b & 1c: 计算投影和调整数据

    if (length(U) > 0) {
      X_U <- X_1[, U, drop = FALSE]
      
      # 计算投影矩阵 H_U = X_U (X_U^T X_U)^{-1} X_U^T
      if (ncol(X_U) > 0) {
        # 使用QR分解提高数值稳定性
        qr_U <- qr(X_U)
        Q_U <- qr.Q(qr_U)
        H_U <- tcrossprod(Q_U)  # Q_U %*% t(Q_U)
        
        # 调整y和X_V
        y_star_star <- Y_1 - H_U %*% Y_1
        X_V_star <- X_1 -  H_U %*% X_1
         X_V_star_star <- X_V_star[, V, drop = FALSE]* (bda / weights_adaptive[V])
    
      } else {
        y_star_star <- Y_1
        X_V_star_star <- X_1[, V, drop = FALSE]* (bda / weights_adaptive[V])
      }
    } else {
      y_star_star <- Y_1
      X_V_star_star <- X_1[, V, drop = FALSE]* (bda / weights_adaptive[V])
    }
    
 # Step 2: 应用LARS算法解决Lasso问题

 lars_fit <- lars(X_V_star_star, y_star_star, 
                     type = "lasso", 
                     intercept = FALSE, 
                     normalize = FALSE)

  # 找到对应lambda_lasso的系数
    # LARS返回的是解路径，需要找到对应lambda的点
    beta_v_star <- coef(lars_fit, s = bda, mode = "lambda")


 # Step 3: 计算最终系数估计
    if (length(V) > 0) {
      beta_new <- rep(0, m)
      
      # 对V集合中的变量
      beta_new[V] <- beta_v_star * (bda / weights_adaptive[V])
       
      # 对U集合中的变量（导数为0）
      if (length(U) > 0) {
        # 使用最小二乘更新
        if (length(V) > 0) {
          # 计算残差
          y_resid <- Y_1 - X_V_star_star %*% beta_v_star
          
          # 对U集合使用最小二乘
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


corr_matrix_estimated = matrix_estimated(n=n,m=m,beta_eatimate = beta_new,mid = mid)
     bic_bda = BIC_lamada(K = K ,beta_eatimate = beta_new,cor_matrix_inverse = cor_matrix_inverse,corr_matrix_estimated = corr_matrix_estimated)

#print( bic_bda )
  pair = c(m, bda,bic_bda[[1]])
     result_k_bda = rbind(result_k_bda, pair)
}
}


 # 找到所有达到最小BIC的配置
min_value <- min(result_k_bda[,3])
# 在这些等价的配置中，选择λ最大的
optimal_set <- result_k_bda[result_k_bda[,3] == min_value, ]
best_idx <- which.max(optimal_set[,2])
bda <- optimal_set[best_idx,2]
  m <- optimal_set[best_idx,1]
#m值
print(m)

count[m] <- count[m] +1


   mid = eigen_vectors_multiply(cor_matrix =cor_matrix,m = m,n = n)
    Y_1 =Y_variabel(K = K,D1 = D1,B_diag = B_diag,cor_matrix_inverse = cor_matrix_inverse,baseF1=baseF1,S1 = S1)
    X_1 = X_variable(m=m,K=K,D1 = D1,B_diag = B_diag,mid = mid,baseF1=baseF1,S1 = S1)
    b_star <- coef(lm(Y_1 ~ X_1 -1))

# 3. 计算自适应权重 (SCAD导数)                 
weights_adaptive <- sapply(1:(m+1), function(k) {
lambda = bda
a <-3.7
b_k_star <- b_star[k]
if(k==1){
    0
  }else if (abs(b_k_star) <= lambda) {
        lambda
    } else if (abs(b_k_star) <= a * lambda) {
        (a * lambda - abs(b_k_star)) / (a - 1)
    } else {
        0 
    }
})

weights_adaptive <- as.numeric(weights_adaptive)

for(i in 1:1){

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
        H_U <- tcrossprod(Q_U)  # Q_U %*% t(Q_U)
         y_star_star <- Y_1 - H_U %*% Y_1
        X_V_star <- X_1 -  H_U %*% X_1
         X_V_star_star <- X_V_star[, V, drop = FALSE]* (bda / weights_adaptive[V])    
      } else {
        y_star_star <- Y_1
        X_V_star_star <- X_1[, V, drop = FALSE]* (bda / weights_adaptive[V])
      }
    } else {
      y_star_star <- Y_1
      X_V_star_star <- X_1[, V, drop = FALSE]* (bda / weights_adaptive[V])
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

corr_matrix_estimated = matrix_estimated(n=n,m=m,beta_eatimate = beta_new,mid = mid)
matrix_inverse_lars_res[[lll]] =  corr_matrix_estimated


  count    #####计数



#matrix_inverse_lars_res = list()

#matrix_inverse_lars = list()

#####GEE_LARS
beta<-rep(0,NN)
id<- teeth_analysis$id
eps<-1e-6
itermax<-500
geebeta_LARS=matrix(0,1,NN)

GEB=geq_BIC(teeth_analysis$time,teeth_analysis$event, XX, beta, id, eps, matrix_inverse_lars_res[[1]], itermax)
geebeta_LARS[1,]=rbind(GEB$beta[1:NN, ])


####GEE_LARS方差
geevar_LARS=matrix(0,1,NN)
beta<-geebeta_LARS[1,]
V=vargee_BIC(teeth_analysis$time,teeth_analysis$event, XX, id, beta, matrix_inverse_lars_res[[1]]) 
geevar_LARS[1,]=c(V$var_beta)


geebeta_LARS
geevar_LARS
 





library(MASS)


  Mat <- matrix(0, nrow=10, ncol=10)   #####注意
  diag(Mat) <- 1
  
  ##### GEE_LARS
beta<-rep(0,NN)
  id<- teeth_analysis$id
  eps <- 1e-6
  itermax <- 500
  geebeta_LARS1 <- matrix(0, 1, NN)
  
GEB1=geq_BIC(teeth_analysis$time,teeth_analysis$event, XX, beta, id, eps, matrix_inverse_lars_res[[1]]+ Mat, itermax)
geebeta_LARS1[1,]=rbind(GEB1$beta[1:NN, ])

####GEE_LARS方差
geevar_LARS1=matrix(0,1,NN)
beta<-geebeta_LARS1[1,]
V=vargee_BIC(teeth_analysis$time,teeth_analysis$event, XX, id, beta, matrix_inverse_lars_res[[1]]+Mat) 
geevar_LARS1[1,]=c(V$var_beta)


geebeta_LARS1
geevar_LARS1
 
geebeta_LARS
geevar_LARS
 



#估计值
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







