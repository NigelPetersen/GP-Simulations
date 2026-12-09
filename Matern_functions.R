library(MASS)
library(dplyr)
library(geoR)
library(ggplot2)
library(microbenchmark)
library(patchwork)

s_global <- 5
nu_global <- s_global - 1/2

matern_kernel_matrix <- function(kappa, tau2, data1, data2=data1, nu = nu_global){
  dist_matrix <- abs(outer(data1, data2, "-"))
  M <- matern(dist_matrix, 1/kappa, nu)
  return(tau2*M)
}

# requires computing the inverse
profiled_likelihood <- function(params, data, y, s){
  tau2 <- params[1]
  sigma2 <- params[2]
  K <- matern_kernel_matrix(kappa_global, tau2, data) # changing params in the function
  marg_cov <- K + (sigma2) * diag(nrow(K))
  log_det <- as.numeric(determinant(marg_cov, logarithm = T)$modulus)
  quad_form <- as.numeric(crossprod(y, solve(marg_cov, y)))
  return(log_det + quad_form)
}

# requires computing the inverse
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


# requires computing the inverse
posterior_moments <- function(params, sigma2, y, K, new_locations, data){
  kappa <- params[1]
  tau2 <- params[2] 
  sigma2 <- params[3]
  # create_matrices
  n <- nrow(K)
  m <- length(new_locations)
  C_2star <- matern_kernel_matrix(kappa, tau2, new_locations)
  C_star <- matern_kernel_matrix(kappa, tau2, new_locations, data)
  X <- solve(sigma2*diag(nrow(K)) + K, diag(nrow(K)))
  train_mean <- K %*% X %*% y
  train_cov <- K - K %*% X %*% K
  interpol_mean <- C_star %*% X %*% y
  interpol_cov <- C_2star - C_star %*% X %*% t(C_star)
  return(list(
    train_mean = train_mean,
    train_cov = train_cov,
    interpol_mean = interpol_mean,
    interpol_cov = interpol_cov
  ))
}

ergodic_param <- function(tau2, kappa, s){
  nu <- s - 1/2
  term2 <- kappa^(2*nu)
  return(tau2*term2)
}


################################################################################



