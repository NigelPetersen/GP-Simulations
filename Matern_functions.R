library(MASS)
library(dplyr)
library(ggplot2)

matern_kernel_evalutation <- function(kappa, s, tau2, x, y){
  nu <- s - 1/2
  #sigma2 <- gamma(nu)/(gamma(s)*(4*pi)^(d/2))
  arg <- kappa*abs(x-y)
  if(arg == 0){
    return(tau2)
  }
  
  scalar <- 2^(1-nu)/gamma(nu)
  # compute log first for stability
  log_val <- log(tau2*scalar) + nu*log(arg) - arg + 
    log(besselK(arg, nu, expon.scaled = T))
  
  return(exp(log_val))
}

matern_kernel_matrix <- function(kappa, s, tau2, data){
  n <- length(data) # this needs to change for multivariate data
  M <- matrix(0, n, n)
  for(i in 1:n){
    for(j in 1:i){
      M[i, j] <- matern_kernel_evalutation(kappa, s, tau2, data[i], data[j])
      M[j, i] <- M[i, j]
    }
  }
  
  return(M)
}

marginal_likelihood <- function(params, data, y, s){
  kappa <- params[1] 
  tau2 <- params[2]
  sigma2 <- params[3]
  K <- matern_kernel_matrix(kappa, s, tau2, data) # changing params in the function
  marg_cov <- K + (sigma2) * diag(nrow(K))
  log_det <- as.numeric(determinant(marg_cov, logarithm = T)$modulus)
  quad_form <- as.numeric(crossprod(y, solve(marg_cov, y)))
  return(log_det + quad_form)
}

posterior_mean <- function(y, K, sigma2){
  n <- length(y)
  x <- solve(K + sigma2*diag(n), y)
  return(K %*% x)
}

posterior_cov <- function(K, sigma2){
  n <- nrow(K)
  X <- solve(K + sigma2*diag(n), K)
  return(K - K %*% X)
}

interpol_posterior_moments <- function(kappa, tau2, sigma2, s, y, K, data, new_x){
  # creat k vector
  k <- c()
  for(i in 1:length(y)){
    k <- c(k, matern_kernel_evalutation(kappa, s, tau2, new_x, data[i]))
  }
  X_mean <- solve(K + sigma_sq*diag(nrow(K)), y)
  mean <- t(k) %*% X_mean
  X_var <- solve(K + sigma2*diag(nrow(K)), k)
  var <- tau2 - t(k) %*% X_var
  
  return(mean, var)
}

interpol_posterior_var <- function(kappa, tau2, sigma2, s, K, data, new_x){
  # creat k vector
  k <- c()
  for(i in 1:nrow(K)){
    k <- c(k, matern_kernel_evalutation(kappa, s, tau2, new_x, data[i]))
  }
  X <- solve(K + sigma2*diag(nrow(K)), k)
  return(tau2 - t(k)%*%X)
}


