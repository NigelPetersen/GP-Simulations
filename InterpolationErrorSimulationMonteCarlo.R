source("~//Github/GP-Simulations/Matern_functions.R")
output_directory <- "C:/Users/nepeters/Documents/GitHub/GP-Simulations"

# updates to make the code faster:
# - profiling the likelihood and doing two optimizations
# - warm start for monte carlo simulations
# - reusing factorizations at each sample size
# - geoR package may be better for constructing the kernel matrices

set.seed(666)

# Global params

kappa_global <- 10
sigma2_global <- 0.5
tau2_global <- 1
sample_sizes <- c(seq(100,500,100))
alpha <- 0.05
m <- 50
q_alpha <- qnorm(1-alpha/2, lower.tail = T)
params_true <- c(kappa_global, tau2_global, sigma2_global)
N <- sample_sizes[length(sample_sizes)]
B <- 500

full_grid <- seq(0, 1, length.out = N + m)
ind <- sample(seq_along(full_grid), m)
new_locations <- full_grid[ind]
candidate_ind <- setdiff(seq_along(full_grid), ind)
K_true_full <- matern_kernel_matrix(kappa_global, tau2_global, full_grid)

training_order <- sample(candidate_ind)
# Nested training sets
training_indices <- lapply(sample_sizes,
  function(n) training_order[seq_len(n)])
eig <- eigen(K_true_full, symmetric = TRUE)
L_gauss <- eig$vectors %*% diag(sqrt(pmax(eig$values, 0)))



results <- vector("list", B * length(sample_sizes))
counter <- 1
warm_starts <- matrix(
  rep(c(tau2_global, sigma2_global), length(sample_sizes)),
  nrow = length(sample_sizes),
  byrow = TRUE
)

for(b in seq_len(B)){
  cat("Monte Carlo replication:", b, "\n")
  Z <- as.vector(L_gauss %*% rnorm(N + m))
  Y <- Z + rnorm(N + m, sd = sqrt(sigma2_global))
  for (j in seq_along(sample_sizes)) {
    n <- sample_sizes[j]
    print(paste("sample size is", n))
    sample_ind <- training_indices[[j]]
    grid <- full_grid[sample_ind]
    y_obs <- Y[sample_ind]
    K_true <- K_true_full[sample_ind, sample_ind]
    
    opt <- optim(
      par = warm_starts[j, ],
      fn = profiled_likelihood,
      data = grid,
      y = y_obs,
      s = s_global,
      method = "L-BFGS-B",
      lower = rep(1e-6, 2),
      upper = rep(Inf, 2)
    )
    
    tau2_hat <- opt$par[1]
    sigma2_hat <- opt$par[2]
    
    if (opt$convergence == 0) {
      warm_starts[j, ] <- opt$par
    }
    
    # warning for failed optimization
    if(opt$convergence != 0){
      warning(paste("Optimizer did not converge:","replication", b, 
                    "sample size", n))
    }
    
    tau2_hat <- opt$par[1]
    sigma2_hat <- opt$par[2]
    params_hat <- c(kappa_global,tau2_hat,sigma2_hat)
    
    # Exact posterior moments
    moments_true <- posterior_moments(params_true, sigma2_globa,y_obs,K_true,new_locations, grid)
    
    mean_true <- as.vector(moments_true$interpol_mean)
    var_true <- diag(moments_true$interpol_cov)
    
    # Approximate posterior moments
    K_hat <- matern_kernel_matrix(kappa_global,tau2_hat,grid)
    moments_hat <- posterior_moments(params_hat,sigma2_hat,y_obs,K_hat,new_locations, grid)
    
    mean_hat <- as.vector(moments_hat$interpol_mean)
    var_hat <- diag(moments_hat$interpol_cov)
    
    results[[counter]] <- data.frame(replication = b, n = n, 
      location = new_locations, mean_true = mean_true, mean_hat = mean_hat,
      mean_error = mean_hat - mean_true, var_true = var_true,
      var_hat = var_hat, var_ratio = var_hat / var_true,
      standardized_mean_error = (mean_hat - mean_true)/sqrt(var_hat),
      latent_value = Z[ind],
      covered_hat =
        Z[ind] >= mean_hat - q_alpha * sqrt(var_hat) &
        Z[ind] <= mean_hat + q_alpha * sqrt(var_hat))
    
    counter <- counter + 1
  }
}

results <- bind_rows(results)

write.csv(results, 
          file.path(output_directory, "FullMCResults_Matern(1,10,3,,0.5).csv"),
          row.names = F)


ggplot(results, aes(x = mean_error)) +
  geom_histogram(bins = 30) +
  facet_wrap(~ n, scales = "fixed") +
  theme_bw() +
  labs(
    x = expression(hat(m)[n](s) - m[n](s)),
    y = "Count"
  )




# coverage_results <- results %>%
#   group_by(replication, n) %>%
#   summarise(
#     coverage = mean(covered_hat),
#     .groups = "drop"
#   )
# ggplot(coverage_results, aes(x = coverage)) +
#   geom_histogram(
#     binwidth = 0.05,
#     boundary = 0,
#     color = "black",
#     fill = "steelblue"
#   ) +
#   facet_wrap(~ n, scales = "fixed") +
#   geom_vline(
#     xintercept = 1 - alpha,
#     linetype = "dashed",
#     color = "red"
#   ) +
#   labs(
#     x = "Empirical coverage",
#     y = "Frequency",
#     title = "Distribution of empirical coverage across replications"
#   ) +
#   theme_bw()