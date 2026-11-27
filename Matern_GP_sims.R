source("~//Github/GP-Simulations/Matern_functions.R")

set.seed(666)
kappa_global <- 5
s_global <- 3
sigma2_global <- 1
tau2_global <- 2
sample_size <- 200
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

opt <- optim(par = c(1, 1, 1), fn = marginal_likelihood, data = grid, y = y_obs, 
             s = s_global, method = "L-BFGS-B", lower = c(1e-06, 1e-06))

kappa_hat <- opt$par[1]
sigma2_hat <- opt$par[2]
tau2_hat <- opt$par[3]
params_hat <- opt$par[1:3]

# make predictions at new locations

m <- 40
new_locations <- runif(m, 0, 1)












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







