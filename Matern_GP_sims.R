source("~//Github/GP-Simulations/Matern_functions.R")

set.seed(666)
kappa_global <- 5
s_global <- 3
sigma2_global <- 1
tau2_global <- 2
sample_size <- 500
alpha <- 0.05
q_alpha <- qnorm(1-alpha/2, lower.tail = T)


# generating data from the model
grid <- c(seq(0, 1, length.out = sample_size))
K_true <- matern_kernel_matrix(kappa_global, s_global, signal_variance, grid)
E_gauss <- eigen(K_true)
L_gauss <- with(E_gauss, vectors %*% sqrt(diag(round(values, 12))))
Z <- L_gauss %*% rnorm(sample_size)
y_obs <- rnorm(sample_size, Z, sqrt(noise_variance))

# computing MLEs of parameters

opt <- optim(par = c(kappa_global, 1, 1), fn = marginal_likelihood, data = grid, y = y_obs, 
             s = s_global, method = "L-BFGS-B", lower = c(1e-06, 1e-06))
