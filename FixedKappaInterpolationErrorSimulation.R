source("~//Github/GP-Simulations/Matern_functions.R")
output_directory <- "C:/Users/nepeters/Documents/GitHub/GP-Simulations"

set.seed(666)

# Global params

kappa_global <- 10
sigma2_global <- 0.5
tau2_global <- 1
sample_sizes <- c(50, 100, 200, 300, 400, 500)
alpha <- 0.05
m <- 50
q_alpha <- qnorm(1-alpha/2, lower.tail = T)
params_true <- c(kappa_global, tau2_global, sigma2_global)
N <- sample_sizes[length(sample_sizes)]

mean_errors <- c()
var_errors <- c()
var_ratio <- c()
std_mean_error <- c()
PI_error <- c()
sizes <- c()

sigma2_error <- c()
tau2_error <- c()
kappa_error <- c()
ergodic_error <- c()
plots <- c()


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

for(sample_size in sample_sizes){
  print(paste("sample_size is", sample_size))
  # generate subsample
  new_ind_size <- sample_size - length(prev_ind)
  available_ind <- setdiff(candidate_ind, prev_ind)
  new_ind <- sample(available_ind, new_ind_size)
  sample_ind <- c(prev_ind, new_ind)
  grid <- full_grid[sample_ind]
  
  #constructing data
  y_obs <- Y[sample_ind]
  K_true <- K_true_full[sample_ind, sample_ind]
  
  # update sample indices
  prev_ind <- sample_ind
  
  # compute parameter estimates
  opt <- optim(par = c(1, 1), fn = profiled_likelihood, data = grid, y = y_obs, 
               s = s_global, method = "L-BFGS-B", lower = rep(1e-06, 2),
               upper = rep(Inf, 2))
  tau2_hat <- opt$par[1]
  sigma2_hat <- opt$par[2]
  params_hat <- c(kappa_global, opt$par[1:2])
  
  #make predictions at observed locations
  
  train_moments_true <- train_posterior_moments(sigma2_global, y_obs, K_true, grid)
  train_mean_true <- train_moments_true$mean
  train_cov_true <- train_moments_true$cov
  
  K_hat <- matern_kernel_matrix(kappa_global, tau2_hat, grid)
  train_moments_hat <- train_posterior_moments(sigma2_hat, y_obs, K_hat, grid)
  train_mean_hat <- train_moments_hat$mean
  train_cov_hat <- train_moments_hat$cov
  
  # moments_true <- posterior_moments(params_true, sigma2_global, y_obs, K_true, new_locations, grid)
  # train_mean_true <- moments_true$train_mean
  # train_cov_true <- moments_true$train_cov
  # posterior_mean_true <- moments_true$interpol_mean
  # posterior_cov_true <- moments_true$interpol_cov
  # 
  # K_hat <- matern_kernel_matrix(kappa_hat, tau2_hat, grid)
  # moments_hat <- posterior_moments(params_hat, sigma2_hat, y_obs, K_hat, new_locations, grid)
  # train_mean_hat <- moments_hat$train_mean
  # train_cov_hat <- moments_hat$train_cov
  # posterior_mean_hat <- moments_hat$interpol_mean
  # posterior_cov_hat <- moments_hat$interpol_cov
  
  K_hat <- matern_kernel_matrix(kappa_global, tau2_hat, grid)
  train_moments_hat <- train_posterior_moments(sigma2_hat, y_obs, K_hat, grid)
  train_mean_hat <- train_moments_hat$mean
  train_cov_hat <- train_moments_hat$cov
  
  # construct CIs
  
  CI_upper_true <- train_mean_true + q_alpha * sqrt(diag(train_cov_true))
  CI_lower_true <- train_mean_true - q_alpha * sqrt(diag(train_cov_true))
  
  CI_upper_hat <- train_mean_hat + q_alpha * sqrt(diag(train_cov_hat))
  CI_lower_hat <- train_mean_hat - q_alpha * sqrt(diag(train_cov_hat))
  
  # make predictions at new locations
  interpol_moments_true <- interpol_posterior_moments(params_true, y_obs, K_true, new_locations, grid)
  posterior_mean_true <- interpol_moments_true$mean
  posterior_cov_true <- interpol_moments_true$cov
  
  interpol_moments_hat <- interpol_posterior_moments(params_hat, y_obs, K_hat, new_locations, grid)
  posterior_mean_hat <- interpol_moments_hat$mean
  posterior_cov_hat <- interpol_moments_hat$cov
  
  # construct PIs for predictions
  PI_upper_true <- posterior_mean_true + q_alpha * sqrt(diag(posterior_cov_true))
  PI_lower_true <- posterior_mean_true - q_alpha * sqrt(diag(posterior_cov_true))
  
  PI_upper_hat <- posterior_mean_hat + q_alpha * sqrt(diag(posterior_cov_hat))
  PI_lower_hat <- posterior_mean_hat - q_alpha * sqrt(diag(posterior_cov_hat))
  
  # constructing data frames for plots
  train_data <- data.frame(x_obs = grid, y_obs = y_obs, a_predictions = train_mean_hat,
                           t_predictions = train_mean_true)
  latent_data <- data.frame(all_x = full_grid, all_f = Z)
  interpol_plot_data <- data.frame(x_new = new_locations, a_predictions = posterior_mean_hat, t_predictions = posterior_mean_true,
                                   lower_hat = PI_lower_hat, upper_hat = PI_upper_hat, 
                                   lower_true = PI_lower_true, upper_true = PI_upper_true)
  
  joint_data <- data.frame(all_x = c(new_locations, grid),
                           all_t_predictions = c(posterior_mean_true, train_mean_true),
                           all_a_predictions = c(posterior_mean_hat, train_mean_hat),
                           all_lower_true = c(PI_lower_true, CI_lower_true),
                           all_upper_true = c(PI_upper_true, CI_upper_true),
                           all_lower_hat = c(PI_lower_hat, CI_lower_hat),
                           all_upper_hat = c(PI_upper_hat, CI_upper_hat))
  joint_data <- joint_data |> arrange(all_x) 
  
  # producing plots
  
  custom_colors <- c("Latent GP" = "black", "Approximate Posterior" = "red", 
                     "True Posterior" = "blue")
  plot <- ggplot() + 
    geom_ribbon(data = joint_data, aes(x = all_x, ymin = all_lower_true, 
                                       ymax = all_upper_true, fill = "True Posterior"), alpha = 0.2)+
    geom_ribbon(data = joint_data, aes(x = all_x, ymin = all_lower_hat, 
                                       ymax = all_upper_hat, fill = "Approximate Posterior"), alpha = 0.2)+
    geom_line(data = latent_data, aes(x = all_x, y = all_f, color = "Latent GP"), linewidth = 1) + 
    geom_point(data = train_data, aes(x = x_obs, y = y_obs), shape = 21) +
    geom_point(data = interpol_plot_data, aes(x = x_new, y = t_predictions, color = "True Posterior")) +
    geom_point(data = interpol_plot_data, aes(x = x_new, y = a_predictions, color = "Approximate Posterior"))+
    geom_point(data = train_data, aes(x = x_obs, y = t_predictions, color = "True Posterior"), shape = 21) +
    geom_point(data = train_data, aes(x = x_obs, y = a_predictions, color = "Approximate Posterior"), shape = 21)+
    geom_line(data = joint_data, aes(x = all_x, y = all_a_predictions,
                                     color = "Approximate Posterior"), linetype = "dashed", linewidth = 0.7) +
    geom_line(data = joint_data, aes(x = all_x, y = all_t_predictions,
                                     color = "True Posterior"), linetype = "dashed", linewidth = 0.7) +
    theme_bw() + labs(x = "s", y = "f(s)",
                      title = bquote(
                        n == .(sample_size) * "," ~
                          m == .(m) * "," ~
                          s == .(s_global) * "," ~
                          kappa == .(kappa_global) * "," ~
                          # hat(kappa) == .(round(kappa_hat, 3)) * "," ~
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
  plots <- c(plots, plot)
  
  # plot <- ggplot() + 
  #   geom_ribbon(data = interpol_plot_data, aes(x = x_new, ymin = lower_true, 
  #                                              ymax = upper_true, fill = "True Posterior"), alpha = 0.2)+
  #   geom_ribbon(data = interpol_plot_data, aes(x = x_new, ymin = lower_hat, 
  #                                              ymax = upper_hat, fill = "Approximate Posterior"), alpha = 0.2)+
  #   geom_line(data = latent_data, aes(x = all_x, y = all_f, color = "Latent GP"), linewidth = 1) + 
  #   geom_point(data = train_data, aes(x = x_obs, y = y_obs), shape = 21) +
  #   geom_point(data = interpol_plot_data, aes(x = x_new, y = t_predictions, color = "True Posterior")) +
  #   geom_point(data = interpol_plot_data, aes(x = x_new, y = a_predictions, color = "Approximate Posterior"))+
  #   geom_line(data = interpol_plot_data, aes(x = x_new, y = a_predictions,
  #       color = "Approximate Posterior"), linetype = "dashed", linewidth = 0.7) +
  #   geom_line(data = interpol_plot_data, aes(x = x_new, y = t_predictions,
  #       color = "True Posterior"), linetype = "dashed", linewidth = 0.7) +
  #   theme_bw() + labs(x = "s", y = "f(s)",
  #                     title = bquote(
  #                       n == .(sample_size) * "," ~
  #                         m == .(m) * "," ~
  #                         s == .(s_global) * "," ~
  #                         kappa == .(kappa_global) * "," ~
  #                         hat(kappa) == .(round(kappa_hat, 3)) * "," ~
  #                         sigma^2 == .(sigma2_global) * "," ~
  #                         hat(sigma)^2 == .(round(sigma2_hat, 3)) * "," ~
  #                         tau^2 == .(tau2_global) * "," ~
  #                         hat(tau)^2 == .(round(tau2_hat, 3)) * "," ~
  #                         c == .(1/rcond(K_hat + sigma2_hat*diag(nrow(K_hat))))
  #                     )) +
  #   theme(plot.title = element_text(hjust = 0.5)) +
  #   scale_color_manual(name = "Curve", values = custom_colors) +
  #   scale_fill_manual(name = "Confidence Interval",  values = custom_colors)
  #   print(plot)
  #   plots <- c(plots, plot)
  
  # computing errors of interest
  sizes <- c(sizes, c(rep(sample_size, m)))
  
  new_mean_error <- abs(posterior_mean_true- posterior_mean_hat)
  mean_errors <- c(mean_errors, new_mean_error)
  print(paste("length of mean_errors is", length(mean_errors)))
  
  new_var_error <- abs(diag(posterior_cov_true) - diag(posterior_cov_hat))
  var_errors <- c(var_errors, new_var_error)
  print(paste("length of var_errors is", length(var_errors)))
  
  new_var_ratio <- diag(posterior_cov_true)/diag(posterior_cov_hat)
  var_ratio <- c(var_ratio, new_var_ratio)
  print(paste("length of var_ratio is", length(var_ratio)))
  
  new_std_mean_error <- abs(posterior_mean_true - posterior_mean_hat)/sqrt(diag(posterior_cov_hat))
  std_mean_error <- c(std_mean_error, new_std_mean_error)
  print(paste("length of std_mean_error is", length(std_mean_error)))
  
  new_PI_error <- pnorm((c(rep(q_alpha, m)) - new_std_mean_error)/sqrt(new_var_ratio)) - 
    pnorm((c(rep(-q_alpha, m)) - new_std_mean_error)/sqrt(new_var_ratio))
  PI_error <- c(PI_error, new_PI_error)
  print(paste("length of PI_error is", length(PI_error)))
  
  # (not of size m)
  sigma2_error <- c(sigma2_error, sigma2_hat)
  tau2_error <- c(tau2_error, tau2_hat)
  #kappa_error <- c(kappa_error, kappa_hat)
  ergodic_error <- c(ergodic_error, ergodic_param(tau2_hat, kappa_global, s_global))
  
}

interpol_error_df <- data.frame(mean_error = mean_errors, var_error = var_errors,
                                var_ratio = var_ratio, std_mean_error = std_mean_error,
                                PI_error = PI_error, sample_size = sizes,
                                point = c(rep(new_locations, length(sample_sizes))))

param_error_df <- data.frame(sigma2_hat = sigma2_error, 
                             sigma2 = c(rep(sigma2_global, length(sample_sizes))),
                             tau2_hat = tau2_error, tau2 = c(rep(tau2_global, length(sample_sizes))),
                             ergodic_param_hat = ergodic_error, sample_size = sample_sizes,
                             ergodic_param = c(rep(ergodic_param(tau2_global, kappa_global, s_global), length(sample_sizes))))

wrapped_plots <- wrap_plots(plots, ncol = 2) + plot_layout(guides= "collect")


# plotting the errors

interpol_error_df |> group_by(sample_size) |>
  summarise(max_error = max(mean_error)) |> ggplot() + 
  geom_line(aes(x = sample_size, y = max_error)) + 
  geom_point(aes(x = sample_size, y = max_error)) + 
  theme_bw() + 
  labs(x = "sample size", y = "absolute mean error",
       title = "Absolute Mean Error Decay") + 
  theme(plot.title = element_text(hjust = 0.5))

interpol_error_df |> group_by(sample_size) |>
  summarise(max_error = max(var_error)) |> ggplot() + 
  geom_line(aes(x = sample_size, y = max_error)) + 
  geom_point(aes(x = sample_size, y = max_error)) + 
  theme_bw() + 
  labs(x = "sample size", y = "absolute variance error",
       title = "Absolute Variance Error Decay") + 
  theme(plot.title = element_text(hjust = 0.5))

# weird
interpol_error_df |> mutate(sum_err_1 = sqrt(var_ratio) - 1) |>
  group_by(sample_size) |> summarise(max_error = max(sum_err_1)) |>
  ggplot() + 
  geom_line(aes(x = sample_size, y = max_error)) + 
  geom_point(aes(x = sample_size, y = max_error)) + 
  theme_bw() + 
  labs(x = "sample size", y = "Relative variance error",
       title = "Relative Variance Error Decay") + 
  theme(plot.title = element_text(hjust = 0.5))

interpol_error_df |> group_by(sample_size) |>
  summarise(max_error = max(std_mean_error)) |> ggplot() + 
  geom_line(aes(x = sample_size, y = max_error)) + 
  geom_point(aes(x = sample_size, y = max_error)) + 
  theme_bw() + 
  labs(x = "sample size", y = "standardized mean error",
       title = "Standardized Mean Error Decay") + 
  theme(plot.title = element_text(hjust = 0.5))

# weird
interpol_error_df |> mutate(coverage_dist = abs(PI_error - (1-alpha))) |>
  group_by(sample_size) |>
  summarise(max_error = min(coverage_dist)) |> ggplot() + 
  geom_line(aes(x = sample_size, y = max_error)) + 
  geom_point(aes(x = sample_size, y = max_error)) + 
  theme_bw() + 
  labs(x = "sample size", y = "coverage error",
       title = "Coverage Error Decay") + 
  theme(plot.title = element_text(hjust = 0.5))

interpol_error_df |> 
  mutate(sum_err = (sqrt(var_ratio) - 1)^2 + std_mean_error^2 ) |>
  group_by(sample_size) |> summarise(max_error = max(sum_err)) |>
  ggplot() + 
  geom_line(aes(x = sample_size, y = max_error)) + 
  geom_point(aes(x = sample_size, y = max_error)) + 
  theme_bw() + 
  labs(x = "sample size", y = "PI lower bound error",
       title = "Prediction Interval Lower Bound Error Decay") + 
  theme(plot.title = element_text(hjust = 0.5))


interpol_error_df |> group_by(sample_size) |>
  summarise(across(colnames(interpol_error_df)[c(1,2,3,4)], mean))

# naively estimating the rate of decay
get_log_ratios <- function(v){
  if(length(v) <= 1){
    return("v is not long enough")
  }
  
  log_ratios <- c()
  lim <- length(v) - 1
  for(i in 1:lim){
    log_ratios <- c(log_ratios, log2(v[i+1])/log2(v[i]) )
  }
  return(log_ratios)
}

max_mean_errors <- interpol_error_df |> group_by(sample_size) |> 
  summarise(max_error = max(mean_error)) |> pull(max_error)
get_log_ratios(max_mean_errors)

lm(log(max_mean_errors)~log(sample_sizes))


############################### EXPORTING ######################################

write.csv(interpol_error_df, 
          file.path(output_directory, "interpol_data_Matern(1,10,2,,0.5).csv"),
          row.names = F)
write.csv(param_error_df, 
          file.path(output_directory, "param_Matern(2,8,2,,0.5).csv"),
          row.names = F)
ggsave(filename = file.path(output_directory, "interpol_plot_Matern(2,8,2,,0.5).png"),
       plot = wrapped_plots,
       width = 8, height = 6)





