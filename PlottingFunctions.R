library(ggplot2)
library(dplyr)
library(patchwork)

dir <- "~//Github/GP-Simulations/"
file1 <- "FullMCResults_Matern(2,8,2,,0.5).csv"
file2 <- "FullMCResults_Matern(1,10,3,,0.5).csv"
path1 <- 
path2 <- paste(dir, file2)

data_setting1 <- "Matern(2,8,2,,0.5)"
data_setting2 <- "Matern(1,10,3,,0.5)"

setting1_df <- read.csv(paste0(dir, file1))
setting2_df <- read.csv(paste0(dir, file2))

setting1 <- setting1_df |> 
  mutate(var_ratio = var_true/var_hat, mean_error = abs(mean_error),
         var_error = abs(var_hat - var_true),
         std_mean_error = abs(standardized_mean_error),
         CI_error_term = (sqrt(var_ratio)-1)^2 + std_mean_error^2) |>
  select(-c(standardized_mean_error))
setting2 <- setting2_df |>
  mutate(var_ratio = var_true/var_hat, mean_error = abs(mean_error),
         var_error = abs(var_hat - var_true),
         std_mean_error = abs(standardized_mean_error),
         CI_error_term = (sqrt(var_ratio)-1)^2 + std_mean_error^2) |>
  select(-c(standardized_mean_error))

plot_over_sample_size <- function(data, variable, title_var, data_setting){
  plot_data <- data |> group_by(n, location) |>
    summarise(avg_error = mean(!!sym(variable)))
  plot <- ggplot(plot_data, aes(x = location, y = avg_error,
                                color = factor(n), group = factor(n))) + 
    geom_point() + geom_line() + theme_bw() +
    labs(x = "Spatial Location", y = "Average Error",
         title = paste("Average", title_var, "Across Locations",
                       paste0("(", data_setting, ")")),
         color = "Sample Size") + 
    theme(plot.title = element_text(hjust = 0.5))
  return(plot)
}

plot_over_location <- function(data, variable, title_var, data_setting){
  plot_data <- data |> group_by(n, location) |>
    summarise(avg_error = mean(!!sym(variable)))
  plot <- ggplot(plot_data, aes(x = n, y = avg_error,
                                color = factor(location), group = factor(location))) + 
    geom_point() + geom_line() + theme_bw() +
    labs(x = "Sample Size", y = "Average Error",
         title = paste("Average", title_var, "Across Sample Size",
                       paste0("(", data_setting, ")")),
         color = "Spatial Location") + 
    theme(plot.title = element_text(hjust = 0.5))
  return(plot)
}

# Error 1: squared absolute mean error

decay_rate_plot <- function(data, variable, title_var, data_setting){
  new_data <- data |> filter(location != 0) |>
    select(replication, n, location, !!sym(variable))
  plt_1 <- plot_over_location(new_data, variable, title_var, data_setting)
  plot_data <- new_data |> group_by(location, replication) |>
    summarise(decay_rate = as.numeric(lm(log(!!sym(variable))~log(n))$coefficients[2]))
  avg <- plot_data |> group_by(location) |> summarise(a = mean(decay_rate)) |>
    summarise(est = mean(a)) |> pull(est)
  plt_2 <- plot_data |> ggplot() + 
    geom_histogram(aes(x = decay_rate, fill = factor(location)),
                   bins = 30, position = "identity",
                   alpha = 0.2) + 
    labs(x = "Estimated Decay Rate", y = "Frequency",
         fill = "Spatial Location",
         title = paste(title_var, "Decay Rate Distributions Across Locations",
                       paste0("(", data_setting, ")") )) + 
    geom_vline(xintercept = avg, linetype = "dashed",
               linewidth = 0.9) + 
    theme_bw() + 
    theme(plot.title = element_text(hjust = 0.5)) + 
    scale_x_continuous(breaks = c(-15,-10,-5,avg, 5,10,15),
                       labels = c("-15", "-10", "-5", as.character(round(avg, 3)),
                                  "5", "10", "15"))
  return(plt_1/plt_2)
}

decay_rate_plot(
  setting1,
  "var_error", "Absolute Variance Mean Error",
  data_setting1
)

decay_rate_plot(
  setting1 |> mutate(std_mean_error = std_mean_error^2),
  "std_mean_error", "Squared Standardized Mean Error",
  data_setting1
)

decay_rate_plot(
  setting1 |> mutate(mean_error = mean_error^2),
  "mean_error", "Squared Mean Error",
  data_setting1
)

decay_rate_plot(
  setting1 |> mutate(var_ratio = (sqrt(var_ratio)-1)^2),
  "var_ratio", "Root Variance Ratio Error",
  data_setting1
)

decay_rate_plot(setting1, "CI_error_term",
                "PI error term", data_setting1
)

decay_rate_plot(setting2, "CI_error_term",
                "PI error term", data_setting2
)
       
plot_over_location(setting2, "var_ratio", "Variance Ratio", data_setting2)    
plot_over_location(
  setting2 |> mutate(std_mean_error = std_mean_error^2), 
  "std_mean_error", "Standardized Mean error", data_setting2
  )
plot_over_sample_size(
  setting2 |> mutate(std_mean_error = std_mean_error^2), 
  "std_mean_error", "Standardized Mean error", data_setting2
)

