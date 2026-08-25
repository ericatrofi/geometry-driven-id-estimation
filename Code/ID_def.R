# Packages required (install once, see README): Rdimtools, MASS,
# intrinsicDimension, transport, ggplot2, dplyr, foreach, doParallel,
# doRNG, rsimsum, igraph, FNN
library("Rdimtools")
library("MASS")
library("intrinsicDimension")
library("transport")
library('ggplot2')
library("dplyr")
library('foreach')
library('doParallel')
library('doRNG')
library("rsimsum")
library(igraph)
library(FNN)

# Shared estimator functions (ID_est, ID_d_function, run_ID, ...) --
# no longer redefined locally below, see Code/ID_functions.R
source("Code/ID_functions.R")


set.seed(254)
registerDoRNG(254) # For reproducible parallel foreach loops

# Parallel cluster
cores <- parallel::detectCores()
cl <- makeCluster(max(cores - 4, 1))
registerDoParallel(cl)

# ===========================================================
# 1st EXPERIMENT - varying d
# ===========================================================
"This experiment analyses the robustness of the ID estimator
going into high dimensionality"

#values of d
d_values <- c(3,6,10,20,30,60)

# Isometric ambient embedding D = d+5: embed_in_D zero-pads to D
# columns then applies a random orthogonal rotation.
embed_in_D <- function(data, D, rotate = TRUE) {
  d <- ncol(data)
  if (D < d) stop("D must be >= d")
  if (D > d) data <- cbind(data, matrix(0, nrow(data), D - d))
  if (rotate && D > 1) {
    Q <- qr.Q(qr(matrix(rnorm(D * D), D, D)))
    data <- data %*% Q
  }
  data
}

run_normal_experiment <- function(d_values, N_tot, n_sim, alpha, D_offset = 5) {
  do.call(rbind, lapply(d_values, function(d) {
    D <- d + D_offset
    message(sprintf("Normal: d = %d, D = %d, N_tot = %d", d, D, N_tot))
    foreach(i = 1:n_sim, .combine = rbind,
            .export = c("ID_est", "embed_in_D", "d", "D", "N_tot", "alpha"),
            .packages = c("MASS", "transport")) %dorng% {
      data_i <- MASS::mvrnorm(N_tot, mu = rep(0, d), Sigma = diag(d))
      data_i <- embed_in_D(data_i, D)
      id <- tryCatch(ID_est(data_i, alpha), error = function(e) NA)
      data.frame(d = d, D = D, N_tot = N_tot, sim = i, ID_estimate = id)
    }
  }))
}

# n_sim = 1000, N_tot = 5000, alpha = 3, D = d+5. 
if (file.exists("Wasserstein_D_raw.rds")) {
  all_d_results <- readRDS("Wasserstein_D_raw.rds")
} else {
  set.seed(123); registerDoRNG(123)
  all_d_results <- run_normal_experiment(d_values, N_tot = 5000, n_sim = 1000, alpha = 3)
  saveRDS(all_d_results, "Wasserstein_D_raw.rds")
}

View(all_d_results)

#outliers ?
all_d_results %>%
group_by(d) %>%
filter(ID_estimate > 3*d | ID_estimate < 0)

#find the mean and MSE for each d ======================
d_summaries <- all_d_results %>%
  group_by(d) %>%
  summarise(
    mean = mean(ID_estimate),
    sd= sd(ID_estimate),
    RMSE = sqrt(mean((ID_estimate - d)^2)),
    lower_CI = mean - 1.96 * sd,
    upper_CI = mean + 1.96 * sd,
  ) %>%
  as.data.frame()
View(d_summaries)
#Plot of all results ==============================

ggplot(all_d_results, aes(x = d, y = ID_estimate)) +
  geom_point(aes(color = 'ID Estimate'), size = 1) +
  geom_point(aes(y = d, color = 'True d'), size = 1) +
  geom_line(aes(y = d, color = "True d")) +
  # Add the mean line from the summaries
  geom_line(data = d_summaries, aes(x = d, y = mean, color = "Mean ID"), size = 1) +
  geom_point(data = d_summaries, aes(x = d, y = mean, color = "Mean ID"), size = 2) +
  labs(
    title = "ID Estimate vs d of Normal Multivariate Data",
    x = "Intrinsic Dimension (d)",
    y = "ID Estimate"
  ) +
  scale_color_manual(
    name = "Values",
    values = c("True d" = "black", "ID Estimate" = "#51a8f5", "Mean ID" = "blue", "RMSE" = "red")
  ) +
  scale_y_continuous(
    breaks = d_values,
    labels = d_values
  ) +
  geom_line(data= d_summaries, aes(y = RMSE, color = "RMSE")) +
  geom_errorbar(
    data = d_summaries,
    aes(x = d, y = mean, ymin = lower_CI, ymax = upper_CI),
    width = 0.2, color = "blue", linewidth = 0.5
  ) +
  geom_ribbon(data = d_summaries, aes(x = d, y = mean, ymin = lower_CI, ymax = upper_CI), alpha = 0.5, fill = "lightblue", color = NA) +
  theme_bw()+
  theme(aspect.ratio = 1)

ggsave('d1_ID_Plot.png', path = "Images", width = 10, height = 6)

#Plot of the summaries ===================================
d_plot <- ggplot(d_summaries, aes(x = d)) +
  geom_point(aes(y = mean, color = "Mean Wasserstein"), size = 2) +
  labs(
    title = "(a)",
    x = "d",
    y = "ID Estimated",
  ) +
  #plot values 
  geom_point(aes(x = d, y= d)) +
  geom_line(aes(y = mean, color = "Wasserstein"), linewidth=1) +
  geom_line(aes(y = d, color = "True ID")) +
  geom_errorbar(
  aes(ymin = mean - 1.96 * sd, ymax = mean + 1.96 * sd),
  width = 0.8,
  color = "blue",
  linewidth = 0.8
) +
  geom_ribbon(aes(ymin = mean - 1.96*sd, ymax = mean + 1.96*sd),alpha = 0.5, fill = "lightblue" )+
  scale_color_manual(
    name = "Values",
    values = c("ID Estimate" = "blue", "RMSE" = "red", "True ID" = "black")
  ) +
  scale_x_continuous(
    breaks = as.numeric(unlist(d_values)),         
    labels = as.numeric(unlist(d_values))) +
  scale_y_continuous(
    breaks = as.numeric(unlist(d_values)),         
    labels = as.numeric(unlist(d_values))) +
  theme_bw()+
  theme(aspect.ratio = 1)+
  theme(legend.position = "none")

print(d_plot)
ggsave('d_ID_Plot2.png', plot = d_plot, path = "Images", width = 10, height = 6)

#fit the RMSE to a function of d ==========
fit <- lm(log10(RMSE) ~ log10(d), data = d_summaries)
summary(fit)
plot(log10(as.numeric(d_values)), fit$fitted.values, type = "b", col = "red",
     xlab = "d - log10scale ", ylab = "MSE -log10scale",
     main = "Fitted MSE vs Intrinsic Dimension")


d_RMSE_plot <- ggplot(d_summaries, aes(x = d, y = RMSE)) +
  geom_point(color = "red", size = 2) +
  geom_line(color = "red", size = 0.8) +
  labs(
    x = "d",
    y = "RMSE",
    title  = "(b)"
  ) +
  theme_bw() +
  scale_x_continuous(
    breaks = as.numeric(unlist(d_values)),         
    labels = as.numeric(unlist(d_values))) +
  scale_y_continuous(
    breaks = as.numeric(unlist(d_values)),         
    labels = as.numeric(unlist(d_values))) +
  theme(aspect.ratio = 1) 
print(d_RMSE_plot)

library(patchwork)
combined_ad_plot <- d_plot + d_RMSE_plot
print(combined_ad_plot)
ggsave("01_d_plot.png", plot = combined_ad_plot, path = "Images", width = 10, height = 6)
#==============================================================
#Scaling of RMSE with respect to d
log(d_summaries$RMSE)
log(as.numeric(d_values))
lm(log(RMSE) ~ log(d_values), data = d_summaries)
#Plot 
ggplot(d_summaries, aes(x = log10(d), y = log10(RMSE))) +
  geom_point(color = "red") +
  geom_line(color="red", linewidth=1.3) +
  geom_smooth(method = "lm", color = "black", linewidth=0.5) +
  labs(
       x = "d ~ log10 scale",
       y = "RMSE ~ log10 scale") +
  theme_bw()

ggsave("d_RMSE_plot.png", plot = d_plot, path = "Images", width = 10, height = 6)

#=============================================================
# Same test with Hyperballs and Hypercubes
#=============================================================
# Hypercube data generation====== 
set.seed(123)
registerDoRNG(123)
N1_grid <- expand.grid(N_tot = 5000, d = c(3,6 ,10,20, 30,60))  #grid with N_tot and d values
n_sim <- 100

HyperCubes_function <- function( grid, n_sim){
  foreach(i = 1:nrow(grid), .packages = 'MASS') %dopar% {
    row <- grid[i, ]
    lapply(1:n_sim, function(j)(
      cbind(replicate(row$d, runif(row$N_tot)), 0)
    ))
  }
}
HyperCubes = HyperCubes_function(N1_grid, n_sim)

#Estimate the ID on these datasets=====
HyperCube_results <- run_ID(alpha = 3, datasets = HyperCubes, N_grid = N1_grid)
saveRDS(HyperCube_results, "Hypercube_was_d.rds")
#Analysis======
d_HCube_summaries <- HyperCube_results %>%
  group_by(d) %>%
  summarise(
    mean_ID = mean(ID_estimate, na.rm = TRUE),
    MSE_ID = mean((ID_estimate - d)^2, na.rm = TRUE),
    RMSE_ID = sqrt(mean((ID_estimate - d)^2, na.rm = TRUE)),
    sd_ID = sd(ID_estimate, na.rm = TRUE),
    lower_CI = mean_ID - 1.96 * sd_ID,
    upper_CI = mean_ID + 1.96 * sd_ID,
  ) %>% 
  as.data.frame()

#Plots======
d_mean_Hcube <- ggplot(d_HCube_summaries, aes(x = d)) +
  geom_point(aes(y = mean_ID, color = "Mean ID"), size = 2) +
  labs(
    title = "Hypercube",
    x = "d",
    y = "ID Estimated",
  ) +
  #plot values 
  geom_point(aes(x = d, y= d)) +
  geom_line(aes(y = mean_ID, color = "ID Estimate"), linewidth=1) +
  geom_line(aes(y = d, color = "True ID")) +
  geom_errorbar(
  aes(ymin = lower_CI, ymax = upper_CI),
  width = 0.8,
  color = "blue",
  linewidth = 0.8
) +
  geom_ribbon(aes(ymin = lower_CI, ymax = upper_CI),alpha = 0.5, fill = "lightblue" )+
  scale_color_manual(
    name = "Values",
    values = c("ID Estimate" = "blue", "RMSE" = "red", "True ID" = "black")
  ) +
  scale_x_continuous(
    breaks = as.numeric(unlist(d_values)),         
    labels = as.numeric(unlist(d_values))) +
  scale_y_continuous(
    breaks = as.numeric(unlist(d_values)),         
    labels = as.numeric(unlist(d_values))) +
  theme_bw()+
  theme(aspect.ratio = 1)+
  theme(legend.position = "none")

#fit the RMSE to a function of d
fit <- lm(log10(RMSE_ID) ~ log10(d), data = d_HCube_summaries)
summary(fit)
plot(log10(as.numeric(d_values)), fit$fitted.values, type = "b", col = "red",
     xlab = "d - log10scale ", ylab = "MSE -log10scale",
     main = "Fitted MSE vs Intrinsic Dimension")


d_RMSE_Hcube <- ggplot(d_HCube_summaries, aes(x = d, y = RMSE_ID)) +
  geom_point(color = "red", size = 2) +
  geom_line(color = "red", size = 0.8) +
  labs(
    x = "d",
    y = "RMSE"
  ) +
  theme_bw() +
  scale_x_continuous(
    breaks = as.numeric(unlist(d_values)),         
    labels = as.numeric(unlist(d_values))) +
  scale_y_continuous(
    breaks = as.numeric(unlist(d_values)),         
    labels = as.numeric(unlist(d_values))) +
  theme(aspect.ratio = 1) 

d_mean_Hcube + d_RMSE_Hcube
ggsave("d_HyperCube_plot.png", path = "Images", width = 10, height = 6)
#Hyperballs ======= 

HyperBall_function <- function( grid, n_sim){
  foreach(i = 1:nrow(grid), .packages = 'MASS') %dopar% {
    row <- grid[i, ]
    lapply(1:n_sim, function(j)(
      intrinsicDimension::hyperBall(row$N_tot, d=row$d, n = (row$d +1), sd = 0)
    ))
  }
}
d_HyperBall = HyperBall_function(N1_grid, n_sim)
d_Hball_results <- run_ID(alpha = 3, datasets = d_HyperBall, N_grid = N1_grid)
saveRDS(d_Hball_results, "hball_was_d.rds")
#Analysis======
d_Hball_summaries <- d_Hball_results %>%
  group_by(d) %>%
  summarise(
    mean_ID = mean(ID_estimate, na.rm = TRUE),  
    RMSE_ID = sqrt(mean((ID_estimate - d)^2, na.rm = TRUE)),
    sd_ID = sd(ID_estimate, na.rm = TRUE),
    lower_CI = mean_ID - 1.96 * sd_ID,
    upper_CI = mean_ID + 1.96 * sd_ID,
  ) %>% 
  as.data.frame()

d_mean_Hball <- ggplot(d_Hball_summaries, aes(x = d)) +
  geom_point(aes(y = mean_ID, color = "Mean ID"), size = 2) +
  labs(
    title = "Hyperball",
    x = "d",
    y = "ID Estimated",
  ) +
  #plot values 
  geom_point(aes(x = d, y= d)) +
  geom_line(aes(y = mean_ID, color = "ID Estimate"), linewidth=1) +
  geom_line(aes(y = d, color = "True ID")) +
  geom_errorbar(
  aes(ymin = lower_CI, ymax = upper_CI),
  width = 0.8,
  color = "blue",
  linewidth = 0.8
) +
  geom_ribbon(aes(ymin = lower_CI, ymax = upper_CI),alpha = 0.5, fill = "lightblue" )+
  scale_color_manual(
    name = "Values",
    values = c("ID Estimate" = "blue", "RMSE" = "red", "True ID" = "black")
  ) +
  scale_x_continuous(
    breaks = as.numeric(unlist(d_values)),         
    labels = as.numeric(unlist(d_values))) +
  scale_y_continuous(
    breaks = as.numeric(unlist(d_values)),         
    labels = as.numeric(unlist(d_values))) +
  theme_bw()+
  theme(aspect.ratio = 1)+
  theme(legend.position = "none")

d_RMSE_Hball <- ggplot(d_Hball_summaries, aes(x = d, y = RMSE_ID)) +
  geom_point(color = "red", size = 2) +
  geom_line(color = "red", size = 0.8) +
  labs(
    x = "d",
    y = "RMSE"
  ) +
  theme_bw() +
  scale_x_continuous(
    breaks = as.numeric(unlist(d_values)),         
    labels = as.numeric(unlist(d_values))) +
  scale_y_continuous(
    breaks = as.numeric(unlist(d_values)),         
    labels = as.numeric(unlist(d_values))) +
  theme(aspect.ratio = 1) 

d_mean_Hball + d_RMSE_Hball
ggsave("d_HyperBall_plot.png", path = "Images", width = 10, height = 6)


# Table helper
# RMSE per group, long format, saved as both .csv and .tex.
library(knitr)
library(kableExtra)
save_wasserstein_table <- function(df, id_col, group_cols, caption, filename) {
  tab <- df %>%
    group_by(across(all_of(group_cols))) %>%
    summarise(
      Mean = mean(.data[[id_col]], na.rm = TRUE),
      SD   = sd(.data[[id_col]], na.rm = TRUE),
      RMSE = sqrt(mean((.data[[id_col]] - d)^2, na.rm = TRUE)),
      n    = sum(!is.na(.data[[id_col]])),
      .groups = "drop"
    ) %>%
    mutate(across(c(Mean, SD, RMSE), ~ round(.x, 3)))

  write.csv(tab, paste0(filename, ".csv"), row.names = FALSE)
  tex <- tab %>%
    kable(format = "latex", booktabs = TRUE, row.names = FALSE, caption = caption) %>%
    kable_styling(latex_options = c("hold_position", "scale_down"), font_size = 8)
  cat(as.character(tex), file = paste0(filename, ".tex"))
  tab
}

hcube_table <- save_wasserstein_table(
  HyperCube_results, id_col = "ID_estimate", group_cols = c("d", "N_tot"),
  caption = "Wasserstein: mean $\\pm$ sd and RMSE on HyperCube data ($N=5000$, $D=d+1$).",
  filename = "wasserstein_hypercube_table"
)

hball_table <- save_wasserstein_table(
  d_Hball_results, id_col = "ID_estimate", group_cols = c("d", "N_tot"),
  caption = "Wasserstein: mean $\\pm$ sd and RMSE on HyperBall data ($N=5000$, $D=d+1$).",
  filename = "wasserstein_hyperball_table"
)
#===========================================================
# 2nd EXPERIMENT 
#===========================================================
'Analysis of the asymptotic behavior of the ID estimator.
Fixed d, how MSE varies at the increase of n'
#Parameters (d values and N_tot values used to generate the results
# loaded below: d = 3,5,10,30; N_tot = 500...10000; n_sim = 1000; alpha = 3


run_asymptotic_experiment <- function(d_values, N_tot_values, n_sim, alpha, D_offset = 5) {
  grid <- expand.grid(d = d_values, N_tot = N_tot_values)
  do.call(rbind, lapply(seq_len(nrow(grid)), function(i) {
    d <- grid$d[i]; N_tot <- grid$N_tot[i]; D <- d + D_offset
    message(sprintf("Asymptotic-N: d = %d, D = %d, N_tot = %d", d, D, N_tot))
    foreach(j = 1:n_sim, .combine = rbind,
            .export = c("ID_est", "embed_in_D", "d", "D", "N_tot", "alpha"),
            .packages = c("MASS", "transport")) %dorng% {
      data_j <- MASS::mvrnorm(N_tot, mu = rep(0, d), Sigma = diag(d))
      data_j <- embed_in_D(data_j, D)
      id <- tryCatch(ID_est(data_j, alpha), error = function(e) NA)
      data.frame(d = d, D = D, N_tot = N_tot, sim = j, ID_estimate = id)
    }
  }))
}

# n_sim = 1000, d = 3,5,10,30, N_tot = 500...10000, alpha = 3, D = d+5.
if (file.exists("Wasserstein_asymptotic_raw.rds")) {
  all_N_asymptotic_results <- readRDS("Wasserstein_asymptotic_raw.rds")
} else {
  set.seed(234); registerDoRNG(234)
  all_N_asymptotic_results <- run_asymptotic_experiment(
    d_values = c(3, 5, 10, 30), N_tot_values = c(500, 1000, 2000, 3000, 5000, 7500, 10000),
    n_sim = 1000, alpha = 3
  )
  saveRDS(all_N_asymptotic_results, "Wasserstein_asymptotic_raw.rds")
}

View(all_N_asymptotic_results)

#===========================================================
# Data analysis
quantile(all_N_asymptotic_results$ID_estimate, c(0.95, 0.99))   #quantile of ID_estimate

filter(all_N_asymptotic_results, ID_estimate < 0 | ID_estimate > 4 * d) # Filter out negative estimates and outliers

# Data frame with summaries =======================================
n_summaries_df <- all_N_asymptotic_results %>%
  group_by(d,N_tot) %>%
  summarise(
    mean_ID = mean(ID_estimate, na.rm = TRUE),
    MSE_ID = mean((ID_estimate - d)^2, na.rm = TRUE),
    RMSE_ID = sqrt(mean((ID_estimate - d)^2, na.rm = TRUE)),
    sd_ID = sd(ID_estimate, na.rm = TRUE),
    lower_CI = mean_ID - 1.96 * sd_ID/ sqrt(n()), 
    upper_CI = mean_ID + 1.96 * sd_ID/ sqrt(n()),
  ) %>% 
  as.data.frame()
View(n_summaries_df)

## PLOT summaries ==================================
ggplot(n_summaries_df, aes(x=N_tot, y=mean_ID)) +
  facet_wrap(~d, scales = 'free', labeller = 'label_both', axis.labels = 'all' ) +
    geom_point(color = "#1F78B4", size = 2) +       
    geom_line( color = "#1F78B4", size = 1.4) +
    geom_errorbar(aes(ymin = lower_CI, ymax = upper_CI), width = 0.2, color="#1F78B4") +
    geom_ribbon(aes(ymin = lower_CI, ymax = upper_CI), alpha = 0.3, fill = "#56B4E9", color = NA) + 
    geom_hline(aes(yintercept = d), color = 'black',linetype = "dashed", linewidth = 0.8) +
  labs() +
scale_x_continuous(
      breaks = c(500, 1000, 2000, 3000, 5000,7500, 10000),
      labels = c(500, 1000, 2000, 3000, 5000, 7500, 10000)
    ) +
    scale_y_continuous(expand = expansion(mult = 0.3))+
    theme(aspect.ratio = 1) +
    labs( title = NULL,
        x = "N",
        y = "ID estimate") +
    theme_bw() 

ggsave("N_ID_plot1.png", path = "Images", width = 10, height = 10)
View(n_summaries_df)
ggplot(n_summaries_df, aes(x = N_tot, y = mean_ID, color = factor(d))) +
  geom_point(size = 2) +
  geom_line(size = 1) +
  geom_errorbar(aes(ymin = lower_CI, ymax = upper_CI), width = 0.2) +
  geom_ribbon(aes(ymin = lower_CI, ymax = upper_CI, fill = factor(d)), 
            alpha = 0.2, color = NA)+
  geom_hline(aes(yintercept = d, color = factor(d)), linetype = "dashed") +
  labs(
    title = "Mean ID estimate vs N for each d",
    x = "N",
    y = "ID estimate",
    color = "d",
    fill = "d"
  ) +
  theme(aspect.ratio = 1) +
  theme_bw()

ggsave("N_ID_plot2.png", path = "Images", width = 10, height = 6)

fit <- lm(RMSE_ID ~ N_tot, n_summaries_df)
summary(fit)
plot(fit)
#============================================================
# Scaling of RMSE with respect to N_tot =============

intercepts <- n_summaries_df %>%
  group_by(d) %>%
  arrange(N_tot) %>%
  slice(2) %>%
  mutate(intercept = log10(RMSE_ID)+ 0.5 * log10(N_tot)) %>%
  select(d, intercept)

fit <- lm(log10(RMSE_ID) ~ log10(N_tot), data = n_summaries_df)
summary(fit)

#Plot=====
ggplot(n_summaries_df, aes(x = N_tot, y = RMSE_ID)) +
  facet_wrap(~d, scales = 'fixed', labeller = label_bquote(cols = d == .(d))) +
  geom_point(color = "red") +
  geom_line(color='red',linewidth=0.5)+
  scale_x_log10(breaks = c(500, 1000, 2000, 3000, 5000,7500, 10000),
  labels = c("500", "1000", "2000", "3000", "5000","7500", "10000")) +
  scale_y_log10() +
  geom_abline(data = intercepts,
              aes(intercept = intercept, slope = -0.5),
              color = "black", linetype = "dashed", linewidth=0.5) +
  labs(
       x = "N - log10 scale",
       y = "RMSE - log10 scale") +
  theme_bw() 

ggsave("N_RMSE_plot.png", path = "Images", width = 10, height = 10)


#===========================================================================
#NOISE EXPERIMENT
#===========================================================================
#ADD NOISE  ===============================
alpha <- 3
n_sim <- 1000
N=5000
d= c(3,10)
D <- 50 #ambient dimension
mu <- rep(0, d)   # mean vector
sigma <- diag(d)  # covariance matrix
sigma_noise <- 10^(-(seq(4, 1, -1) ))#noise variance levels

Noise_grid <- expand.grid(sigma_noise = sigma_noise, d = d, N_tot = N)

#Results
set.seed(345)
registerDoRNG(345)

all_noise_results <- do.call(rbind, lapply(1:nrow(Noise_grid), function(i) {
  #parameters
  d_current <- Noise_grid$d[i]
  sigma_noise_current <- Noise_grid$sigma_noise[i]
  N_current <- Noise_grid$N_tot[i]
  mu <- rep(0, d_current)
  sigma <- diag(d_current)
  message("Running simulation for d = ", d_current, ", N = ", N_current, ", sigma_noise = ", sigma_noise_current)
  #Generate MC replicas and estimate the ID
  foreach(
    j = 1:n_sim, .combine = rbind, .export = c("addNoise", "ID_est", "D", "alpha"), 
    .packages = c("MASS", "transport")) %dorng% {
    # Generate multivariate data
    data_i <- mvrnorm(N_current, mu = mu, Sigma = sigma)
    # Add noise 
    dataNoise_i <- addNoise(data_i, D, sd = sqrt(sigma_noise_current))
    # Estimate ID
    ID_d <- tryCatch(ID_est(dataNoise_i, alpha, N_current, p = 1), error = function(e) NA)
    data.frame(d = d_current, N_tot = N_current, sigma_noise = sigma_noise_current, sim = j, ID_estimate = ID_d)
  }
}))

'to add noise, we first embed the dataset into a D dimension
the embedding is obtained by adding noise to ALL
the D coordinates.'



#summaries===========================
noise_summaries <- all_noise_results %>%
  group_by(d, sigma_noise,N_tot) %>%
  summarise(
    mean_ID = mean(ID_estimate, na.rm = TRUE),
    RMSE_ID = sqrt(mean((ID_estimate - d)^2, na.rm = TRUE)),
    sd_ID = sd(ID_estimate, na.rm = TRUE),
    lower = mean_ID - 1.96 * (sd_ID / sqrt(n())),
    upper = mean_ID + 1.96 * (sd_ID / sqrt(n())) ) %>%
  as.data.frame()
View(noise_summaries)
 
#Plots!==========================
ggplot(noise_summaries, aes(x = sigma_noise, y = mean_ID, color = factor(d), fill = factor(d))) +
  geom_line() +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.2, color = NA) +
  geom_hline(aes(yintercept = d, color = factor(d)), linetype = "dashed", size = 1) +
  scale_x_log10(
    breaks = noise_summaries$sigma_noise,
    labels = scales::trans_format("log10", scales::math_format(10^.x))
  ) +
  
  labs(
    x = expression(sigma[epsilon]),
    y = "ID estimated",
    color = "d",
    fill = "d"
  ) +
  facet_wrap(~d, scales = "free_y", labeller = label_bquote(cols = d == .(d))) +
  theme_bw(base_size = 14) +
  theme(aspect.ratio = 1,
    legend.position = "none",
    strip.text = element_text(size = 16, face = "bold")
  )

ggsave("Noise_ID_plot1.png", path = "Images", width = 10, height = 6)

stopCluster(cl)

save.image(file = "THESIS_environment.RData")
load("THESIS_environment.RData")

