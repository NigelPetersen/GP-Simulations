source("~//Github/GP-Simulations/Matern_functions.R")

set.seed(666)
kappa_global <- 5
sigma2_global <- 1
tau2_global <- 2
sample_size <- 1200
alpha <- 0.05
m <- 100
# new_locations <- runif(m, 0, 1)
q_alpha <- qnorm(1-alpha/2, lower.tail = T)
params_true <- c(kappa_global, tau2_global, sigma2_global)
N <- sample_size + m


# generating data from the model
global_grid <- c(seq(0, 1, length.out = N))
ind <- sample(c(seq(1, N)), sample_size)
grid <- global_grid[ind]
new_locations <- global_grid[-ind]
K_true_global <- matern_kernel_matrix(kappa_global, tau2_global, global_grid)
E_gauss <- eigen(K_true_global)
L_gauss <- with(E_gauss, vectors %*% sqrt(diag(round(values, 12))))
Z <- L_gauss %*% rnorm(N)
y <- rnorm(N, Z, sqrt(sigma2_global))

y_obs <- y[ind]
K_true <- K_true_global[ind, ind]
# for plotting only
y_new <- y[-ind]
Z_obs <- Z[ind]
Z_new <- Z[-ind]


# computing MLEs of parameters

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

# plot everything

interpol_plot_data <- data.frame(x_new = new_locations, y_new = y_new, f_new = Z_new,
    a_predictions = posterior_mean_hat, t_predictions = posterior_mean_true,
    lower_hat = PI_lower_hat, upper_hat = PI_upper_hat, 
    lower_true = PI_lower_true, upper_true = PI_upper_true,
    interpol_points = new_locations)

train_data <- data.frame(x_obs = grid, y_obs = y_obs)
latent_data <- data.frame(all_x = global_grid, all_f = Z)

custom_colors <- c("Latent GP" = "black", "Approximate Posterior" = "red", 
                   "True Posterior" = "blue")

ggplot() + 
  geom_ribbon(data = interpol_plot_data, aes(x = x_new, ymin = lower_true, 
      ymax = upper_true, fill = "True Posterior"), alpha = 0.2)+
  geom_ribbon(data = interpol_plot_data, aes(x = x_new, ymin = lower_hat, 
      ymax = upper_hat, fill = "Approximate Posterior"), alpha = 0.2)+
  geom_line(data = latent_data, aes(x = all_x, y = all_f, color = "Latent GP"), linewidth = 1) + 
  geom_point(data = train_data, aes(x = x_obs, y = y_obs), shape = 21) +
  # geom_errorbar(data = interpol_plot_data, aes(x = x_new, ymin = lower_true, 
  #     ymax = upper_true, color = "True Posterior"), width = 0.005) +
  # geom_errorbar(data = interpol_plot_data, aes(x = x_new, ymin = lower_hat, 
  #     ymax = upper_hat, color = "Approximate Posterior")) + 
  geom_point(data = interpol_plot_data, aes(x = x_new, y = t_predictions, color = "True Posterior")) +
  geom_point(data = interpol_plot_data, aes(x = x_new, y = a_predictions, color = "Approximate Posterior"))+
  # geom_line(data = interpol_plot_data, aes(x = x_new, y = a_predictions, 
  #     color = "Approximate Posterior"), linetype = "dashed", linewidth = 1) + 
  # geom_line(data = interpol_plot_data, aes(x = x_new, y = t_predictions, 
  #     color = "True Posterior"), linetype = "dashed", linewidth = 1) + 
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


mean_errors <- abs(posterior_mean_true - posterior_mean_hat)
var_errors <- abs(diag(posterior_cov_true) - diag(posterior_cov_hat))
var_ratio <- diag(posterior_cov_true)/diag(posterior_cov_hat)
std_mean_errors <- mean_errors/sqrt(diag(posterior_cov_hat))

error_df <- data.frame(mean_errors = mean_errors, var_errors = var_errors,
                       var_ratio = var_ratio, std_mean_errors = std_mean_errors)
error_df



blah <- data.frame(mean_errors = 1, var_errors = 2, var_ratio = 3, std_mean_errors = 4)
rbind(error_df, blah)


# interpol_plot_data |> ggplot() + geom_ribbon(aes(x = x_new, ymin = lower_hat, ymax = upper_hat,
#                                         fill = "Approximate Posterior"), alpha = 0.2) +
#   geom_ribbon(aes(x = x_new, ymin = lower_true, ymax = upper_true, fill = "True Posterior"), alpha = 0.2) + 
#   geom_point(aes(x = x_new, y = y_new), shape = 21) + 
#   geom_point(aes(x = x_new, y = y_new)) +
#   geom_line(aes(x = all_x, y = all_f, color = "Latent GP"), linewidth = 1) +
#   geom_line(aes(x = x_new, y = a_predictions, color = "Approximate Posterior"), linetype = "dashed", linewidth = 1) +
#   geom_line(aes(x = x_new, y = t_predictions, color = "True Posterior"), linetype = "dashed", linewidth = 1) +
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
                                 




# make in sample predictions
K_hat <- matern_kernel_matrix(kappa_hat, s_global, tau2_hat, grid)
post_mean_hat <- posterior_mean(y_obs, K_hat, sigma2_hat)
post_cov_hat <- posterior_cov(K_hat, sigma2_hat)
approx_y_hat <- post_mean_hat

post_mean_true <- posterior_mean(y_obs, K_true, noise_variance)
post_cov_true <- posterior_cov(K_true, noise_variance)

# plot the observations, predictions and PIs
plot_data <- data.frame(x_obs = grid, f = Z, y_obs = y_obs, 
                        a_predictions = post_mean_hat, t_predictions = post_mean_true,
                        lower = post_mean_hat - q_alpha*sqrt(diag(post_cov_hat)),
                        upper = post_mean_hat + q_alpha*sqrt(diag(post_cov_hat)),
                        true_upper = post_mean_true + q_alpha*sqrt(diag(post_cov_true)),
                        true_lower = post_mean_true - q_alpha*sqrt(diag(post_cov_true))
)


custom_colors <- c("Latent GP" = "black", "Approximate Posterior" = "blue", 
                   "True Posterior" = "red")

plot_data |> ggplot() + geom_ribbon(aes(x = x_obs, ymin = lower, ymax = upper,
                                        fill = "Approximate Posterior"), alpha = 0.2) +
  geom_ribbon(aes(x = x_obs, ymin = true_lower, ymax = true_upper, fill = "True Posterior"), alpha = 0.2) + 
  geom_point(aes(x = x_obs, y = y_obs), shape = 21) + 
  geom_line(aes(x = x_obs, y = f, color = "Latent GP"), linewidth = 1) +
  geom_line(aes(x = x_obs, y = a_predictions, color = "Approximate Posterior"), linetype = "dashed", linewidth = 1) +
  geom_line(aes(x = x_obs, y = t_predictions, color = "True Posterior"), linetype = "dashed", linewidth = 1) +
  theme_bw() + labs(x = "s", y = "f(s)",
                    title = bquote(
                      n == .(sample_size) * "," ~
                        s == .(s_global) * "," ~
                        kappa == .(kappa_global) * "," ~
                        hat(kappa) == .(round(kappa_hat, 3)) * "," ~
                        sigma^2 == .(noise_variance) * "," ~
                        hat(sigma)^2 == .(round(sigma2_hat, 3)) * "," ~
                        tau^2 == .(signal_variance) * "," ~
                        hat(tau)^2 == .(round(tau2_hat, 3)) * "," ~
                        c == .(1/rcond(K_hat + sigma2_hat*diag(nrow(K_hat))))
                    )) +
  theme(plot.title = element_text(hjust = 0.5)) + 
  scale_color_manual(name = "Curve", values = custom_colors) + 
  scale_fill_manual(name = "Confidence Interval",  values = custom_colors) 







