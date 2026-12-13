

  library(MASS)
  library(ncvreg)
  library(msgps)
  library(msaenet)
library(glmnet)
library(lars)

matrix_inverse_lars_res = list()
#matrix_inverse_smv =list()
matrix_inverse_smv_res =list()

 count <- rep(0, (n-1)) #####用于计算选取的第几个向量的个数
# count <- rep(0, 10) 


for(lll in 1:replication){
#for(lll in 1:1){

 print(lll)
  
  t2<-data$Y[lll,]
  c1<-data$delta[lll,]
  xxx<-data$Z[[lll]]
  id<-rep((1:K),each=n)
  
  K<-length(unique(id))
  n<-length(id)/K

  beta_independence = matrix(geebeta,nrow =replication ,ncol = 3,byrow =FALSE)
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
        mat_time[j,i] = S1[id==j][i]                                          #######修改残差
      }
    }
   cor_matrix=cor(mat_time,method = "kendall")
  cor_matrix_inverse = ginv(cor_matrix) 

 matrix_inverse_smv_res[[lll]] =  ginv(cor_matrix) 



#####输出是列表，第一个是单位矩阵，后面是特征向量生成的对称矩阵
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
     tem_y = (t(matrix((D1[id==i,]),ncol=3))) %*% (diag(B_diag[id==i])) %*% cor_matrix_inverse %*%  (diag(B_diag[id==i])) %*% diag(baseF1[id==i]) %*% S1[id==i]
     Y = c(Y,tem_y)
    }
    return(matrix(Y,ncol = 1)) 
  }
  
  #----------------------------------------------#
  X_variable = function(m,K,D1,B_diag,mid,baseF1,S1)
  {
    m=m + 1
    X  = matrix(0,3*K,m)############################################3个协变量，这里需要更改
    for (j in 1:m){
      x1_col = numeric(0)
      for(i in 1:K){
        tem_x = (t(matrix((D1[id==i,]),ncol=3))) %*% (diag(B_diag[id==i])) %*% mid[[j]] %*% (diag(B_diag[id==i])) %*% diag(baseF1[id==i]) %*% S1[id==i]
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
    for (i in 1:m){#m+1,基矩阵个数的m，多一个单位阵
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
#for (m in 1:10){

    mid = eigen_vectors_multiply(cor_matrix =cor_matrix,m = m,n = n)
    Y_1 =Y_variabel(K = K,D1 = D1,B_diag = B_diag,cor_matrix_inverse = cor_matrix_inverse,baseF1=baseF1,S1 = S1)
    X_1 = X_variable(m=m,K=K,D1 = D1,B_diag = B_diag,mid = mid,baseF1=baseF1,S1 = S1)


## b_star <- coef(lm(Y_1 ~ X_1))
b_star <- coef(lm(Y_1 ~ X_1 -1))    #无截距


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

#集合U中的系数不做惩罚，只对V中系数进行惩罚，U中惩罚为0，V中不为0，(Zou and Li,2008)中算法2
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
}

  
count    #####计数





#matrix_inverse_lars_res = list()

#matrix_inverse_lars = list()

#####GEE_LARS
beta<-c(0,0,0)
id<-rep((1:K),each=n)
eps<-1e-6
itermax<-500

geebeta_LARS=matrix(0,replication,3)

for(i in 1:replication){
print(i)
GEB=geq_BIC(data$Y[i,],data$delta[i,], data$Z[[i]], beta, id, eps, matrix_inverse_lars_res[[i]], itermax)
geebeta_LARS[i,]=rbind(GEB$beta[1,],GEB$beta[2,],GEB$beta[3,])
}

####GEE_LARS方差
geevar_LARS=matrix(0,replication,3)
geeCI1_LARS=matrix(0,replication,2)
geeCI2_LARS=matrix(0,replication,2)
geeCI3_LARS=matrix(0,replication,2)
        
for(i in 1:replication){
beta<-geebeta_LARS[i,]
V=vargee_BIC(data$Y[i,], data$delta[i,], data$Z[[i]], id, beta, matrix_inverse_lars_res[[i]]) 
geevar_LARS[i,]=c(V$var_beta)
geeCI1_LARS[i,]=c(geebeta_LARS[i,1]-1.96*(V$sd_beta[1]), geebeta_LARS[i,1]+1.96*(V$sd_beta[1]))
geeCI2_LARS[i,]=c(geebeta_LARS[i,2]-1.96*(V$sd_beta[2]), geebeta_LARS[i,2]+1.96*(V$sd_beta[2]))
geeCI3_LARS[i,]=c(geebeta_LARS[i,3]-1.96*(V$sd_beta[3]), geebeta_LARS[i,3]+1.96*(V$sd_beta[3]))
}


#均值
mean(geebeta_LARS[,1])-(-0.5)
mean(geebeta_LARS[,2])-1
mean(geebeta_LARS[,3])-1

###方差
mean(geevar_LARS[,1])
mean(geevar_LARS[,2])
mean(geevar_LARS[,3])
var(geebeta_LARS[,1])
var(geebeta_LARS[,2])
var(geebeta_LARS[,3])

#覆盖概率
sum(geeCI1_LARS[,1]< -0.5 & geeCI1_LARS[,2]> -0.5)/replication
sum(geeCI2_LARS[,1]< 1 & geeCI2_LARS[,2]> 1)/replication
sum(geeCI3_LARS[,1]< 1 & geeCI3_LARS[,2]> 1)/replication


mse_LARS1 <- var(geebeta_LARS[,1]) + (mean(geebeta_LARS[,1])-(-0.5))^2
mse_LARS2 <- var(geebeta_LARS[,2]) + (mean(geebeta_LARS[,2])-1)^2
mse_LARS3 <- var(geebeta_LARS[,3]) + (mean(geebeta_LARS[,3])-1)^2

mse_LARS1
mse_LARS2
mse_LARS3 





















library(MASS)

# 创建存储结果的列表
results_list <- list()
j_values <- seq(0, 1, 0.05)   #(20)
j_index <- 1

for(j in j_values) {
      print(j)
  Mat <- matrix(0, nrow=20, ncol=20)
  diag(Mat) <- j
  
  ##### GEE_LARS
  beta <- c(0, 0, 0)
  id <- rep((1:K), each = n)
  eps <- 1e-6
  itermax <- 500
  
  geebeta_LARS <- matrix(0, replication, 3)
  
  for(i in 1:replication) {
    
    GEB <- geq_BIC(data$Y[i,], data$delta[i,], data$Z[[i]], beta, id, eps,( matrix_inverse_lars_res[[i]]++ Mat ), itermax)
    geebeta_LARS[i,] <- rbind(GEB$beta[1,], GEB$beta[2,], GEB$beta[3,])
  }
  
  #### GEE_LARS方差
  geevar_LARS <- matrix(0, replication, 3)
  geeCI1_LARS <- matrix(0, replication, 2)
  geeCI2_LARS <- matrix(0, replication, 2)
  geeCI3_LARS <- matrix(0, replication, 2)
  
  for(i in 1:replication) {
    beta <- geebeta_LARS[i,]
  
    V <- vargee_BIC(data$Y[i,], data$delta[i,], data$Z[[i]], id, beta, (matrix_inverse_lars_res[[i]]+Mat)) 
    geevar_LARS[i,] <- c(V$var_beta)
    geeCI1_LARS[i,] <- c(geebeta_LARS[i,1] - 1.96 * (V$sd_beta[1]), 
                         geebeta_LARS[i,1] + 1.96 * (V$sd_beta[1]))
    geeCI2_LARS[i,] <- c(geebeta_LARS[i,2] - 1.96 * (V$sd_beta[2]), 
                         geebeta_LARS[i,2] + 1.96 * (V$sd_beta[2]))
    geeCI3_LARS[i,] <- c(geebeta_LARS[i,3] - 1.96 * (V$sd_beta[3]), 
                         geebeta_LARS[i,3] + 1.96 * (V$sd_beta[3]))
  }
  
  # 计算各项指标
  # 偏差
  bias1 <- mean(geebeta_LARS[,1]) - (-0.5)
  bias2 <- mean(geebeta_LARS[,2]) - 1
  bias3 <- mean(geebeta_LARS[,3]) - 1
  
  # 方差
  var_est1 <- mean(geevar_LARS[,1])  # 估计方差
  var_est2 <- mean(geevar_LARS[,2])
  var_est3 <- mean(geevar_LARS[,3])
  
  var_emp1 <- var(geebeta_LARS[,1])  # 经验方差
  var_emp2 <- var(geebeta_LARS[,2])
  var_emp3 <- var(geebeta_LARS[,3])
  
  # 覆盖概率
  cover1 <- sum(geeCI1_LARS[,1] < (-0.5) & geeCI1_LARS[,2] > (-0.5)) / replication
  cover2 <- sum(geeCI2_LARS[,1] < 1 & geeCI2_LARS[,2] > 1) / replication
  cover3 <- sum(geeCI3_LARS[,1] < 1 & geeCI3_LARS[,2] > 1) / replication
  
  # MSE
  mse_LARS1 <- var_emp1 + bias1^2
  mse_LARS2 <- var_emp2 + bias2^2
  mse_LARS3 <- var_emp3 + bias3^2
  
  # 存储当前j值的结果
  results_list[[j_index]] <- list(
    j = j,
    # 参数估计均值
    beta_mean = c(mean(geebeta_LARS[,1]), mean(geebeta_LARS[,2]), mean(geebeta_LARS[,3])),
    # 偏差
    bias = c(bias1, bias2, bias3),
    # 估计方差
    var_est = c(var_est1, var_est2, var_est3),
    # 经验方差
    var_emp = c(var_emp1, var_emp2, var_emp3),
    # 覆盖概率
    coverage = c(cover1, cover2, cover3),
    # MSE
    mse = c(mse_LARS1, mse_LARS2, mse_LARS3),
    # 所有参数估计（可选）
    all_beta1 = geebeta_LARS[,1],
    all_beta2 = geebeta_LARS[,2],
    all_beta3 = geebeta_LARS[,3]
  )
  
  j_index <- j_index + 1
  
  # 打印当前结果摘要
  cat("\n===== j =", j, "=====\n")
  cat("Bias (beta1, beta2, beta3):", round(c(bias1, bias2, bias3), 4), "\n")
  cat("Estimated Variance:", round(c(var_est1, var_est2, var_est3), 4), "\n")
  cat("Empirical Variance:", round(c(var_emp1, var_emp2, var_emp3), 4), "\n")
  cat("Coverage Probability:", round(c(cover1, cover2, cover3), 4), "\n")
  cat("MSE:", round(c(mse_LARS1, mse_LARS2, mse_LARS3), 4), "\n")
}

# 将结果转换为数据框以便分析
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

# 查看结果摘要
print(results_df)

# 可选：绘制MSE随j变化的曲线
par(mfrow = c(1, 3))
plot(results_df$j, results_df$mse1, type = "b", 
     xlab = "j (正则化参数)", ylab = "MSE", main = "beta1的MSE", col = "blue")
plot(results_df$j, results_df$mse2, type = "b", 
     xlab = "j (正则化参数)", ylab = "MSE", main = "beta2的MSE", col = "red")
plot(results_df$j, results_df$mse3, type = "b", 
     xlab = "j (正则化参数)", ylab = "MSE", main = "beta3的MSE", col = "green")





#筛选
# j=0 的 mse1
mse1_j0 <- results_df$mse1[results_df$j == 0]

# 其他方法的 mse1
other_mse1 <- c(mse_geebeta1, mse_exc1, mse_qexc1, mse_ar1, mse_qar1, mse_SMV1)
max_other_mse1 <- max(other_mse1)

# 筛选满足条件
cond1 <- results_df$mse1 < mse1_j0
cond2 <- results_df$mse1 < max_other_mse1
candidate_df <- results_df[cond1 & cond2, ]

# 选 bias1 最小
if(nrow(candidate_df) > 0){
  optimal_row <- candidate_df[which.min(candidate_df$bias1), ]
  print(optimal_row)
} else {
  cat("没有满足条件的j\n")
#print(results_df[1,])
}


optimal_row$j
optimal_row$bias1
optimal_row$bias2
optimal_row$bias3
optimal_row$var_est1
optimal_row$var_est2
optimal_row$var_est3
optimal_row$var_emp1
optimal_row$var_emp2
optimal_row$var_emp3
optimal_row$coverage1
optimal_row$coverage2
optimal_row$coverage3
optimal_row$mse1
optimal_row$mse2
optimal_row$mse3































#总


#####GEE_LARS
beta<-c(0,0,0)
id<-rep((1:K),each=n)
eps<-1e-6
itermax<-500

geebeta_LARS=matrix(0,replication,3)

for(i in 1:replication){
print(i)
GEB=geq_BIC(data$Y[i,],data$delta[i,], data$Z[[i]], beta, id, eps, matrix_inverse_lars_res[[i]], itermax)
geebeta_LARS[i,]=rbind(GEB$beta[1,],GEB$beta[2,],GEB$beta[3,])
}

####GEE_LARS方差
geevar_LARS=matrix(0,replication,3)
geeCI1_LARS=matrix(0,replication,2)
geeCI2_LARS=matrix(0,replication,2)
geeCI3_LARS=matrix(0,replication,2)
        
for(i in 1:replication){
beta<-geebeta_LARS[i,]
V=vargee_BIC(data$Y[i,], data$delta[i,], data$Z[[i]], id, beta, matrix_inverse_lars_res[[i]]) 
geevar_LARS[i,]=c(V$var_beta)
geeCI1_LARS[i,]=c(geebeta_LARS[i,1]-1.96*(V$sd_beta[1]), geebeta_LARS[i,1]+1.96*(V$sd_beta[1]))
geeCI2_LARS[i,]=c(geebeta_LARS[i,2]-1.96*(V$sd_beta[2]), geebeta_LARS[i,2]+1.96*(V$sd_beta[2]))
geeCI3_LARS[i,]=c(geebeta_LARS[i,3]-1.96*(V$sd_beta[3]), geebeta_LARS[i,3]+1.96*(V$sd_beta[3]))
}


#均值
mean(geebeta_LARS[,1])-(-0.5)
mean(geebeta_LARS[,2])-1
mean(geebeta_LARS[,3])-1

###方差
mean(geevar_LARS[,1])
mean(geevar_LARS[,2])
mean(geevar_LARS[,3])
var(geebeta_LARS[,1])
var(geebeta_LARS[,2])
var(geebeta_LARS[,3])

#覆盖概率
sum(geeCI1_LARS[,1]< -0.5 & geeCI1_LARS[,2]> -0.5)/replication
sum(geeCI2_LARS[,1]< 1 & geeCI2_LARS[,2]> 1)/replication
sum(geeCI3_LARS[,1]< 1 & geeCI3_LARS[,2]> 1)/replication


mse_LARS1 <- var(geebeta_LARS[,1]) + (mean(geebeta_LARS[,1])-(-0.5))^2
mse_LARS2 <- var(geebeta_LARS[,2]) + (mean(geebeta_LARS[,2])-1)^2
mse_LARS3 <- var(geebeta_LARS[,3]) + (mean(geebeta_LARS[,3])-1)^2

mse_LARS1
mse_LARS2
mse_LARS3 





















library(MASS)

  Mat <- matrix(0, nrow=20, ncol=20)   #####注意
  diag(Mat) <- 1
    
  ##### GEE_LARS
  beta <- c(0, 0, 0)
  id <- rep((1:K), each = n)
  eps <- 1e-6
  itermax <- 500
  
  geebeta_LARS1 <- matrix(0, replication, 3)
  
  for(i in 1:replication) {
     GEB <- geq_BIC(data$Y[i,], data$delta[i,], data$Z[[i]], beta, id, eps,( matrix_inverse_lars_res[[i]]++ Mat ), itermax)
    geebeta_LARS1[i,] <- rbind(GEB$beta[1,], GEB$beta[2,], GEB$beta[3,])
  }
  
  #### GEE_LARS方差
  geevar_LARS1 <- matrix(0, replication, 3)
  geeCI1_LARS1 <- matrix(0, replication, 2)
  geeCI2_LARS1 <- matrix(0, replication, 2)
  geeCI3_LARS1 <- matrix(0, replication, 2)
  
  for(i in 1:replication) {
    beta <- geebeta_LARS1[i,]
  
    V <- vargee_BIC(data$Y[i,], data$delta[i,], data$Z[[i]], id, beta, (matrix_inverse_lars_res[[i]]+Mat)) 
    geevar_LARS1[i,] <- c(V$var_beta)
    geeCI1_LARS1[i,] <- c(geebeta_LARS1[i,1] - 1.96 * (V$sd_beta[1]), 
                         geebeta_LARS1[i,1] + 1.96 * (V$sd_beta[1]))
    geeCI2_LARS1[i,] <- c(geebeta_LARS1[i,2] - 1.96 * (V$sd_beta[2]), 
                         geebeta_LARS1[i,2] + 1.96 * (V$sd_beta[2]))
    geeCI3_LARS1[i,] <- c(geebeta_LARS1[i,3] - 1.96 * (V$sd_beta[3]), 
                         geebeta_LARS1[i,3] + 1.96 * (V$sd_beta[3]))
  }
  
  
#均值
mean(geebeta_LARS1[,1])-(-0.5)
mean(geebeta_LARS1[,2])-1
mean(geebeta_LARS1[,3])-1

###方差
mean(geevar_LARS1[,1])
mean(geevar_LARS1[,2])
mean(geevar_LARS1[,3])
var(geebeta_LARS1[,1])
var(geebeta_LARS1[,2])
var(geebeta_LARS1[,3])

#覆盖概率
sum(geeCI1_LARS1[,1]< -0.5 & geeCI1_LARS1[,2]> -0.5)/replication
sum(geeCI2_LARS1[,1]< 1 & geeCI2_LARS1[,2]> 1)/replication
sum(geeCI3_LARS1[,1]< 1 & geeCI3_LARS1[,2]> 1)/replication


mse_LARS11 <- var(geebeta_LARS1[,1]) + (mean(geebeta_LARS1[,1])-(-0.5))^2
mse_LARS21 <- var(geebeta_LARS1[,2]) + (mean(geebeta_LARS1[,2])-1)^2
mse_LARS31 <- var(geebeta_LARS1[,3]) + (mean(geebeta_LARS1[,3])-1)^2

mse_LARS11
mse_LARS21
mse_LARS31














