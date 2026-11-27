library(MASS)
library(dplyr)
library(ggplot2)

s_global <- 2

matern_kernel_evalutation <- function(kappa, tau2, x, y, s=s_global){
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

matern_kernel_matrix <- function(kappa, tau2, data){
  n <- length(data) # this needs to change for multivariate data
  M <- matrix(0, n, n)
  for(i in 1:n){
    for(j in 1:i){
      M[i, j] <- matern_kernel_evalutation(kappa, tau2, data[i], data[j])
      M[j, i] <- M[i, j]
    }
  }
  
  return(M)
}

marginal_likelihood <- function(params, data, y, s){
  kappa <- params[1] 
  tau2 <- params[2]
  sigma2 <- params[3]
  K <- matern_kernel_matrix(kappa, tau2, data) # changing params in the function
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

interpol_matrix <- function(kappa, tau2, sigma2, data, K, new_points){
  return(5)
}

interpol_posterior_moments <- function(params, y, K, data, new_locations){
  kappa <- params[1]
  tau2 <- params[2] 
  sigma2 <- params[3]
  # create_matrices
  n < nrow(K)
  m <- length(new_locations)
  C_2star <- matern_kernel_matrix(kappa, tau2, new_locations)
  C_star <- matrix(0, m, n)
  for(i in 1:m){
    for(j in 1:n){
      C_star[i, j] <- matern_kernel_evalutation(kappa, tau2, new_locations[i],
                                                new_locations[j])
    }
  }
  X <- solve(sigma2*diag(n) + K, t(C_star))
  mean <- t(X) %*% y
  cov <- C_2star - t(X) %*% t(C_star)
  return(list(mean = mean, cov = cov))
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


test_function <- function(x){
  og <- x
  dub <- 2*x
  return(list(og = og, dub = dub))
}

