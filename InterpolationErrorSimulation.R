source("~//Github/GP-Simulations/Matern_functions.R")

set.seed(666)

# Global params

kappa_global <- 5
sigma2_global <- 1
tau2_global <- 2
sample_sizes <- c(100, 200, 300, 400, 500)
alpha <- 0.05
m <- 50
q_alpha <- qnorm(1-alpha/2, lower.tail = T)
params_true <- c(kappa_global, tau2_global, sigma2_global)
N <- sample_sizes[length(sample_sizes)]

# generating full true data

full_grid <- c(seq(0,1,length.out = N+m))
ind <- sample(c(seq(1, N+m)), m)
global_grid <- full_grid[-ind]
new_locations <- full_grid[ind] # fixed interpolation locations
K_true_full <- matern_kernel_matrix(kappa_global, tau2_global, full_grid)
E_gauss <- eigen(K_true_full)
L_gauss <- with(E_gauss, vectors %*% sqrt(diag(round(values, 12))))
Z <- L_gauss %*% rnorm(N+m)
Y <- rnorm(N+m, Z, sqrt(sigma2_global))

# obtaining quantities of interest for each sub-sample size
prev_sample_size <- 0
prev_ind <- c()
for(sample_size in sample_sizes){
  print(paste("sample_size is", sample_size))
  # generate subsample
  new_ind_size <- sample_size - prev_sample_size
  available_ind <- setdiff(c(seq(1, length(global_grid))), prev_ind)
  new_ind <- sample(available_ind, new_ind_size)
  sample_ind <- c(prev_ind, new_ind)
  grid <- global_grid[sample_ind]
  
  #constructing data
  y <- Y[c(sample_ind, ind)]
  y_obs <- Y[sample_ind]
  K_true <- K_true_full[sample_ind, sample_ind]
  
  # update sample indices
  prev_sample_size <- sample_size
  prev_id <- sample_ind
  
  # compute parameter estimates
  opt <- optim(par = c(1, 1, 1), fn = marginal_likelihood, data = grid, y = y_obs, 
               s = s_global, method = "L-BFGS-B", lower = c(1e-06, 1e-06))
  kappa_hat <- opt$par[1]
  tau2_hat <- opt$par[2]
  sigma2_hat <- opt$par[3]
  params_hat <- opt$par[1:3]
  
  # make predictions at new locations
  interpol_moments_true <- interpol_posterior_moments(params_true, y_obs, K_true, new_locations, grid)
  posterior_mean_true <- interpol_moments_true$mean
  posterior_cov_true <- interpol_moments_true$cov
  
  K_hat <- matern_kernel_matrix(kappa_hat, tau2_hat, grid)
  interpol_moments_hat <- interpol_posterior_moments(params_hat, y_obs, K_hat, new_locations, grid)
  posterior_mean_hat <- interpol_moments_hat$mean
  posterior_cov_hat <- interpol_moments_hat$cov
  
  # construct PIs for predictions
  PI_upper_true <- posterior_mean_true + q_alpha * sqrt(diag(posterior_cov_true))
  PI_lower_true <- posterior_mean_true - q_alpha * sqrt(diag(posterior_cov_true))
  
  PI_upper_hat <- posterior_mean_hat + q_alpha * sqrt(diag(posterior_cov_hat))
  PI_lower_hat <- posterior_mean_hat - q_alpha * sqrt(diag(posterior_cov_hat))
  
  # constructing data frames for plots
  train_data <- data.frame(x_obs = grid, y_obs = y_obs)
  latent_data <- data.frame(all_x = full_grid, all_f = Z)
  interpol_plot_data <- data.frame(x_new = new_locations, a_predictions = posterior_mean_hat, t_predictions = posterior_mean_true,
        lower_hat = PI_lower_hat, upper_hat = PI_upper_hat, 
        lower_true = PI_lower_true, upper_true = PI_upper_true)
  
  # producing plots
  
  custom_colors <- c("Latent GP" = "black", "Approximate Posterior" = "red", 
                     "True Posterior" = "blue")
  
  plot <- ggplot() + 
    geom_ribbon(data = interpol_plot_data, aes(x = x_new, ymin = lower_true, 
                                               ymax = upper_true, fill = "True Posterior"), alpha = 0.2)+
    geom_ribbon(data = interpol_plot_data, aes(x = x_new, ymin = lower_hat, 
                                               ymax = upper_hat, fill = "Approximate Posterior"), alpha = 0.2)+
    geom_line(data = latent_data, aes(x = all_x, y = all_f, color = "Latent GP"), linewidth = 1) + 
    geom_point(data = train_data, aes(x = x_obs, y = y_obs), shape = 21) +
    geom_point(data = interpol_plot_data, aes(x = x_new, y = t_predictions, color = "True Posterior")) +
    geom_point(data = interpol_plot_data, aes(x = x_new, y = a_predictions, color = "Approximate Posterior"))+
    theme_bw() + labs(x = "s", y = "f(s)",
                      title = bquote(
                        n == .(sample_size) * "," ~
                          m == .(m) * "," ~
                          s == .(s_global) * "," ~
                          kappa == .(kappa_global) * "," ~
                          hat(kappa) == .(round(kappa_hat, 3)) * "," ~
                          sigma^2 == .(sigma2_global) * "," ~
                          hat(sigma)^2 == .(round(sigma2_hat, 3)) * "," ~
                          tau^2 == .(tau2_global) * "," ~
                          hat(tau)^2 == .(round(tau2_hat, 3)) * "," ~
                          c == .(1/rcond(K_hat + sigma2_hat*diag(nrow(K_hat))))
                      )) +
    theme(plot.title = element_text(hjust = 0.5)) +
    scale_color_manual(name = "Curve", values = custom_colors) +
    scale_fill_manual(name = "Confidence Interval",  values = custom_colors)
    print(plot)
  
  # computing errors of interest
}


