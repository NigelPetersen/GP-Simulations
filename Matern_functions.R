library(MASS)
library(dplyr)
library(geoR)
library(ggplot2)
library(microbenchmark)
library(patchwork)

s_global <- 2
nu_global <- s_global - 1/2

matern_kernel_evaluation <- function(kappa, tau2, x, y, s=s_global){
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

matern_kernel_matrix <- function(kappa, tau2, data1, data2=data1, nu = nu_global){
  dist_matrix <- abs(outer(data1, data2, "-"))
  M <- matern(dist_matrix, 1/kappa, nu_global)
  return(tau2*M)
}

old_matern_kernel_matrix <- function(kappa, tau2, data){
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

# To be replaced functions 
train_posterior_moments <- function(sigma2, y, K, data){
  X <- solve(sigma2*diag(nrow(K))+K, t(K))
  mean <- t(X)%*%y
  cov <- K - t(X)%*%K
  return(list(mean = mean, cov = cov))
}

interpol_posterior_moments <- function(params, y, K, new_locations, data){
  kappa <- params[1]
  tau2 <- params[2] 
  sigma2 <- params[3]
  # create_matrices
  n <- nrow(K)
  m <- length(new_locations)
  C_2star <- matern_kernel_matrix(kappa, tau2, new_locations)
  C_star <- matrix(0, m, n)
  for(i in 1:m){
    for(j in 1:n){
      C_star[i, j] <- matern_kernel_evalutation(kappa, tau2, new_locations[i],
                                                data[j])
    }
  }
  X <- solve(sigma2*diag(n) + K, t(C_star))
  mean <- t(X) %*% y
  cov <- C_2star - t(X) %*% t(C_star)
  return(list(mean = mean, cov = cov))
}


################################################################################

# testing matern kernel evaluation functions
sample_grid <- c(seq(0, 1, length.out = 8))
K_1 <- old_matern_kernel_matrix(kappa_global, tau2_global, sample_grid)
K_2 <- matern_kernel_matrix(kappa_global, tau2_global, sample_grid)

new_locations <- c(0.2, 0.5)

M_2 <- matern_kernel_matrix(kappa_global, tau2_global, new_locations, sample_grid)

M_1 <- matrix(0, 2, 8)
for(i in 1:2){
  for(j in 1:8){
    M_1[i, j] <- matern_kernel_evaluation(kappa_global, tau2_global,
                                        new_locations[i],
                                        sample_grid[j])
  }
}
M_1

microbenchmark::microbenchmark(
  {
    for(i in 1:2){
      for(j in 1:8){
        M_1[i, j] <- matern_kernel_evaluation(kappa_global, tau2_global,
                                              new_locations[i],
                                              sample_grid[j])
      }
    }
  }
)

microbenchmark::microbenchmark(
  matern_kernel_matrix(kappa_global, tau2_global, new_locations, sample_grid)
)




