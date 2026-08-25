#The 2nd asymptitotic experiment:
#================================================================
# 2nd EXPERIMENT =========
# ===============================================================
'Analysis of the asymptotic behavior of the ID estimator.
Fixed d, how MSE varies at the increase of n'
#Parameters ==========================
alpha <- 3
d <- 3
n_sim <- 1000  #nr of simulations
N_tot_values <- c(500, 1000, 2000, 3000, 5000,10000) #N = 2*(alpha +1)*n
set.seed(234)
registerDoRNG(234)

#parallel loop ID estimation for all N_tot values ===========================
d<-c(3,5,10,30)
N_tot_values<-c(500,1000,2000,3000,5000,10000)
N_d_grid <- expand.grid(d=d,N_tot = N_tot_values)

all_asymptotic_results <- do.call(rbind, lapply(N_tot_values, function(N_val) {
      #ID estimation funciton on n_sim datasets
      all_n_res<- ID_d_function( d, n_sim, N_tot=N_val, alpha, p=1)  
      return(all_n_res)
  }))

#apply to all combinations of d and N_tot====
all_N_asymptotic_results <- do.call(rbind,lapply(1:nrow(N_d_grid), function(i) {
  row <- N_d_grid[i, ]
 ID_d_function(row$d, n_sim=n_sim, N_tot = row$N_tot, alpha, p = 1)
}))


View(all_N_d_asymptotic_results)
save(all_N_d_asymptotic_results, file = "all_N_asymptotic_results.RData")

all_N_d_asymp_res <- all_N_d_asymptotic_results
#===========================================================
# Data analysis ============
quantile(all_N_d_asymp_res$ID_estimate, c(0.95, 0.99))   #quantile of ID_estimate

filter(all_N_d_asymp_res, ID_estimate < 0 | ID_estimate > 4 * d) # Filter out negative estimates and outliers

# Data frame with summaries =======================================
n_summaries_df <- all_N_d_asymp_res %>%
  group_by(d,N_tot) %>%
  summarise(
    mean_ID = mean(ID_estimate, na.rm = TRUE),
    MSE_ID = mean((ID_estimate - d)^2, na.rm = TRUE),
    RMSE_ID = sqrt(mean((ID_estimate - d)^2, na.rm = TRUE)),
    sd_ID = sd(ID_estimate, na.rm = TRUE),
    lower_CI = mean_ID - 1.96 * sd_ID,
    upper_CI = mean_ID + 1.96 * sd_ID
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
  labs()  +
    labs( title = NULL,
        x = "N",
        y = "ID estimate") +
    theme(aspect.ratio = 1) +
    theme_bw()

ggsave("N_ID_plot1.png", width = 10, height = 10)

ggplot(n_summaries_df, aes(x = N_tot, y = mean_ID, color = factor(d))) +
  geom_point(size = 2) +
  geom_line(size = 1) +
  geom_errorbar(aes(ymin = lower_CI, ymax = upper_CI), width = 0.2) +
  geom_ribbon(aes(ymin = lower_CI, ymax = upper_CI, fill = factor(d)), alpha = 0.2, color = NA) +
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

ggsave("N_ID_plot2.png", width = 10, height = 10)

fit <- lm(log(RMSE_ID) ~ log(N_tot), n_summaries_df)
summary(fit)

#============================================================
# Scaling of RMSE with respect to N_tot =============

intercepts <- n_summaries_df %>%
  group_by(d) %>%
  arrange(N_tot) %>%
  slice(2) %>%
  mutate(intercept = log10(RMSE_ID)+ 0.5*log10(N_tot)) %>%
  select(d, intercept)

  #or
intercepts2 <- n_summaries_df %>%
group_by(d) %>%
  do({
    fit <- lm(log10(RMSE_ID) ~ log10(N_tot), data = .)
    data.frame(
      d = unique(.$d),
      intercept = coef(fit)[1],
      slope = coef(fit)[2]
    )
  })

fit <- lm(log10(RMSE_ID) ~ log10(N_tot), data = n_summaries_df)
summary(fit)

#Plot=====
ggplot(n_summaries_df, aes(x = log10(N_tot), y = log10(RMSE_ID))) +
  facet_wrap(~d, scales = 'fixed', labeller = label_bquote(cols = d == .(d))) +
  geom_point(color = "red") +
  geom_line(color='red',linewidth=0.5)+
  geom_abline(data = intercepts,
              aes(intercept = intercept, slope = -0.5),
              color = "black", linetype = "dashed", linewidth=0.5) +
  labs(
       x = "N - log10 scale",
       y = "RMSE - log10 scale") +
  theme_bw()

ggsave("N_RMSE_plot.png", width = 10, height = 10)


#Table of intercepts and slopes===
# Crea la tabella con i risultati della regressione
regression_table <- intercepts2 %>%
  mutate(
    slope = round(slope, 4),
    intercept = round(intercept, 4),
    theoretical_slope = -0.5,
    slope_difference = round(slope - (-0.5), 4)
  ) %>%
  arrange(d)

View(regression_table)

write.csv(regression_table, "regression_results_table.csv", row.names = FALSE)


#hist of mean
hist_all <- small_N_res %>%
  ggplot(aes(x = ID_estimate)) +
  facet_grid(d ~ N_tot, scales = 'free', 
             labeller = labeller(d = label_both, N_tot = label_both)) +
  geom_histogram(binwidth = 2, fill = "#56B4E9", color = "black", alpha = 0.7) +
  geom_vline(aes(xintercept = d), color = "red", linetype = "dashed", linewidth = 1) +
  coord_cartesian(xlim = c(-10, 50)) +  # Limita per vedere meglio
  labs(
    title = "Distribution of ID Estimates for Small N (N < 500)",
    subtitle = "Red line shows true d value - Many outliers indicate estimator instability",
    x = "ID Estimate",
    y = "Frequency"
  ) +
  theme_bw() +
  theme(strip.text = element_text(size = 8))

print(hist_all)
hist_d5 <- small_N_res %>%
  filter(d == 5) %>%
  ggplot(aes(x = ID_estimate)) +
  facet_wrap(~ N_tot, scales = 'free', 
             labeller = label_bquote(N == .(N_tot))) +
  geom_histogram(binwidth = 1, fill = "#FF9999", color = "black", alpha = 0.8) +
  geom_vline(xintercept = 5, color = "darkred", linetype = "dashed", linewidth = 1.2) +
  coord_cartesian(xlim = c(-5, 25)) +
  labs(
    title = "ID Estimate Distribution for d = 5 with Small Sample Sizes",
    subtitle = "Heavy tails and outliers show estimator instability for N < 500",
    x = "ID Estimate",
    y = "Frequency"
  ) +
  theme_bw() +
  theme(
    plot.title = element_text(size = 14, face = "bold"),
    plot.subtitle = element_text(size = 12),
    strip.text = element_text(size = 12)
  )

print(hist_d5)

small_N_res %>%
  ggplot(aes(x = ID_estimate, fill = factor(N_tot))) +
  facet_wrap(~ d, scales = 'free', labeller = label_bquote(d == .(d))) +
  geom_density(alpha = 0.6) +
  geom_vline(aes(xintercept = d), color = "black", linetype = "dashed", linewidth = 1) +
  coord_cartesian(xlim = c(-10, 30)) +
  scale_fill_viridis_d(name = "N") +
  labs(
    x = "ID Estimate",
    y = "Density"
  ) +
  theme_bw()


#================================================================
library("MASS")
library("transport")
library("dplyr")
library("ggplot2")
library("foreach")
library("doParallel")
library("doRNG")
source("/Users/erica/Library/CloudStorage/OneDrive-USI/RESEARCH FOLDER/vscode101/RESEARCH/ID_functions.R")

load("/Users/erica/Library/CloudStorage/OneDrive-USI/RESEARCH FOLDER/THESIS/bootstrap_workspace.RData")
#===============================
#ID Estimation on N<500 datasets =======
set.seed(456)
registerDoRNG(456)
alpha <- 3
n_sim <- 500
d <- c(3,5,10,30)
N_tot_values <- c(50,100,200,300,400)
N_small_grid <- expand.grid(d=d,N_tot = N_tot_values)

small_N_res <- do.call(rbind,lapply(1:nrow(N_small_grid), function(i) {
  row <- N_small_grid[i, ]
  tryCatch(ID_d_function(row$d, n_sim=n_sim, N_tot = row$N_tot, alpha, p = 1))
}))

small_N_summaries <- small_N_res %>%
  group_by(d,N_tot) %>%
  summarise(
    mean_ID = mean(ID_estimate, na.rm = TRUE),
    MSE_ID = mean((ID_estimate - d)^2, na.rm = TRUE),
    RMSE_ID = sqrt(mean((ID_estimate - d)^2, na.rm = TRUE)),
    sd_ID = sd(ID_estimate, na.rm = TRUE),
    lower_CI = mean_ID - 1.96 * sd_ID/sqrt(n_sim),
    upper_CI = mean_ID + 1.96 * sd_ID/sqrt(n_sim)
  ) %>% 
  as.data.frame()

ggplot(small_N_summaries, aes(x=N_tot, y=mean_ID)) +
  facet_wrap(~d, scales = 'free', labeller = 'label_both', axis.labels = 'all' ) +
    geom_point(color = "#1F78B4", size = 2) +       
    geom_line( color = "#1F78B4", size = 1.4) +
    geom_errorbar(aes(ymin = lower_CI, ymax = upper_CI), width = 0.2, color="#1F78B4") +
    geom_hline(aes(yintercept = d), color = 'black',linetype = "dashed", linewidth = 0.8) +
  labs()  +
    labs( title = NULL,
        x = "N",
        y = "ID estimate") +
    theme(aspect.ratio = 1) +
    theme_bw()

#boxplot
N1 <- ggplot(small_N_res, aes(x=factor(N_tot), y=ID_estimate)) +
  facet_wrap(~d, scales = 'free', labeller = 'label_both', axis.labels = 'all' ) +
    geom_boxplot(outlier.colour = "#2f44ff", 
               outlier.shape = 1, 
               fill = "#d5d9ff", 
               alpha = 0.7) +
    geom_hline(aes(yintercept = d), linetype = "dashed", color = "black", linewidth = 0.5)+
    coord_cartesian(ylim = c(-5, 50)) + 
  
  labs()  +
    labs( title = NULL,
        x = "N",
        y = "ID estimate") +
    theme(aspect.ratio = 1) +
    theme_bw()
ggsave("N_boxplot.png", width = 10, height = 10)

intercepts <- small_N_summaries %>%
  group_by(d) %>%
  arrange(N_tot) %>%
  slice(2) %>%
  mutate(intercept = log10(RMSE_ID)+ 0.5*log10(N_tot)) %>%
  select(d, intercept)

# log RMSE log N
N2 <- ggplot(small_N_summaries, aes(x = log10(N_tot), y = log10(RMSE_ID))) +
  facet_wrap(~d, scales = 'fixed', labeller = label_bquote(cols = d == .(d))) +
  geom_point(color = "red") +
  geom_line(color='red',linewidth=0.5)+
  geom_abline(data = intercepts,
              aes(intercept = intercept, slope = -0.5),
              color = "black", linetype = "dashed", linewidth=0.5) +
  labs(
       x = "N - log10 scale",
       y = "RMSE - log10 scale") +
  theme_bw()

ggsave('N_small_RMSE.png', width = 10, height = 10)
#patchwork
N1 + N2
ggsave('N_small_box_RMSE.png', width = 20, height = 10)

#============================================================
#Resampling solution ========
'expand the dataset by resampling with replacement to a larger sample size,
then calculate the ID estimator to the expanded dataset'

d <- 10
n_sim = 1
N_start <- 100  #initial sample size
B_vals <- c(1,10,50,100) #number of bootstrap samples

data_bootstrap_results <- do.call(rbind,lapply(N_start, function(N_start_val) {
      #ID estimation function on n_sim datasets
    all_sim_results <- foreach(i = 1:n_sim, .combine = rbind, 
                            .export = c("ID_est", "alpha"),
                            .packages = c("MASS", "transport")) %dopar% {
    # generate initial dataset
    d = 10
    start_data <- mvrnorm(N_start_val, mu = rep(0, d), Sigma = diag(d))
    results <- data.frame()
    # Number of bootstrap sampled from the original dataset
    for (B in B_vals) {
      ID_estimations <- numeric(B)
        if (B == 1) {
            # if no bootstrap
            sample_data <- start_data
        } else {
            # bootstrap with resampling
            bootstrapp_est <- replicate(B,{
            indices_boot <- sample(1:nrow(start_data), size = nrow(start_data), replace = TRUE)
            sample_data <- start_data[indices_boot, , drop = FALSE]
        
        ID_estimates[B] <- tryCatch(
          ID_est(sample_data, alpha, nrow(sample_data), p = 1),
          error = function(e) NA
        )
      })
      ID_mean <- mean(ID_estimations, na.rm = TRUE)
      results <- rbind(results, data.frame(ID_estimate = ID_estimates, B = B, N= nrow(sample_data)))
    }
    }
    return(results)
  
}
return(all_sim_results)
}))



alpha<- 3
d <- 5
N_start <- 200  #initial sample size
N_add <- 100  #number of additional points to add at each step
N_max <- 500 #maximum sample size
n_sim <- 100


N_targets <- seq(N_start, N_max, by=N_add)
resample_function <- function(d, alpha, N_start, N_targets, n_sim) {
  mu_i <- rep(0, d)
  sigma_i <- diag(d)
  message("Running Resampling: d = ", d, ", N = ", N_start)
  all_results <- foreach(i = 1:n_sim, .combine = rbind, 
                        .export = c("ID_est", "alpha"), 
                        .packages = c("MASS", "transport")) %dorng% {
    
    # original dataset
    data_original <- mvrnorm(N_start, mu = mu_i, Sigma = sigma_i)
    results <- data.frame()
    for(N_target in N_targets) {
      if(N_target == N_start) {
        # Use the original dataset
        data_current <- data_original 
      } else {
        N_to_add <- N_target - nrow(data_original)
        # sample points with replacement to add to the original dataset
        indices_boot <- sample(1:nrow(data_original), size = N_to_add, replace = TRUE)
        data_add <- data_original[indices_boot, , drop = FALSE]
        data_current <- rbind(data_original, data_add)
      }
     # ID estimate
      ID_estimate <- tryCatch(
        ID_est(data_current, alpha, nrow(data_current), p = 1),
        error = function(e) NA
      )
      results <- rbind(results, data.frame(
        sim = i, d = d, N_current = N_target, ID_estimate = ID_estimate
      ))
    }
    return(results)
  }
  return(all_results)
}

resampling_df <- resample_function(d, alpha ,N_start = 200, N_targets = N_targets, n_sim =50 )


#Resampling for N=100 datasets =======
set.seed(456) 
registerDoRNG(456)

ensemble_id_estimate <- function(data, alpha, n_subsamples = 100, subsample_size = 0.8) {
  n <- nrow(data)
  subsample_n <- floor(n * subsample_size)
  estimates <- numeric(n_subsamples)
  
  for (i in 1:n_subsamples) {
    # Random subsample
    indices <- sample(1:n, subsample_n, replace = FALSE)
    subsample_data <- data[indices, ]
    
    estimates[i] <- tryCatch(
      ID_est(subsample_data, alpha, subsample_n, p = 1),
      error = function(e) NA
    )
  }
  
  list(
    mean_estimate = mean(estimates, na.rm = TRUE),
    median_estimate = median(estimates, na.rm = TRUE),
    sd_estimate = sd(estimates, na.rm = TRUE),
    all_estimates = estimates
  )
}

# Data analysis =======================================
#boxplot
ggplot(resampling_df, aes(x=factor(N_current), y=ID_estimate)) +
  facet_wrap(~d, scales = 'free', labeller = 'label_both', axis.labels = 'all' ) +
    geom_boxplot(outlier.colour = "#2f44ff", 
               outlier.shape = 1, 
               fill = "#d5d9ff", 
               alpha = 0.7) +
    geom_hline(aes(yintercept = d), linetype = "dashed", color = "black", linewidth = 0.5)+
    coord_cartesian(ylim = c(-5, 50)) +   
    theme(aspect.ratio = 1) +
    theme_bw() 

ggplot(resamp_summaries, aes(x = N_current, y = mean_ID, color = factor(d))) +
  geom_point() +
  geom_line() +
  geom_hline(aes(yintercept = d, color = factor(d)), linetype = "dashed") +
  labs(
    title = "ID Estimate Distribution vs N for each d",
    x = "N",
    y = "ID estimate",
    color = "d"
  ) +
  theme_bw() +
  theme(aspect.ratio = 1)

resamp_summaries <- resampling_df %>%
  group_by(d,N_current) %>%
  summarise(
    mean_ID = mean(ID_estimate, na.rm = TRUE),
    MSE_ID = mean((ID_estimate - d)^2, na.rm = TRUE),
    RMSE_ID = sqrt(mean((ID_estimate - d)^2, na.rm = TRUE)),
    sd_ID = sd(ID_estimate, na.rm = TRUE),
    lower_CI = mean_ID - 1.96 * sd_ID/sqrt(n_sim),
    upper_CI = mean_ID + 1.96 * sd_ID/sqrt(n_sim)
  ) %>% 
  as.data.frame()
View(resamp_summaries)

#log RMSE log N
intercepts_resamp <- resamp_summaries %>%
  group_by(d) %>%
  arrange(N_current) %>%
  slice(2) %>%
  mutate(intercept = log10(RMSE_ID)+ 0.5*log10(N_current)) %>%
  select(d, intercept)


ggplot(resamp_summaries, aes(x = log10(N_current), y = log10(RMSE_ID))) +
  facet_wrap(~d, scales = 'fixed', labeller = label_bquote(cols = d == .(d))) +
  geom_point(color = "red") +
  geom_line(color='red',linewidth=0.5)+
  geom_abline(data = intercepts_resamp,
              aes(intercept = intercept, slope = -0.5),
              color = "black", linetype = "dashed", linewidth=0.5) +
  labs(
       x = "N - log10 scale",
       y = "RMSE - log10 scale") +
  theme_bw() +
  theme (aspect.ratio = 1)



save.image(file = "bootstrap_workspace.RData")




#========


# INCREMENTAL RESAMPLING
# Goal: Find minimum resample size needed for stable ID estimates
incremental_resample <- function(d, alpha, N_start, N_max, N_step, n_sim) {
  mu_i <- rep(0, d)
  sigma_i <- diag(d)
  
  # Sequence of target sizes: N_start, N_start+100, N_start+200, ...
  N_targets <- seq(N_start, N_max, by = N_step)
  
  message("Running Incremental Resampling: d = ", d, ", N_start = ", N_start, 
          ", N_max = ", N_max, ", step = ", N_step)
  
  all_results <- foreach(i = 1:n_sim, .combine = rbind, 
                        .export = c("ID_est", "alpha", "d"), 
                        .packages = c("MASS", "transport")) %dorng% {
    
    # Generate ORIGINAL small dataset
    data_original <- mvrnorm(N_start, mu = mu_i, Sigma = sigma_i)
    results <- data.frame()
    
    # INCREMENTAL RESAMPLING: add N_step points at each iteration
    for(N_target in N_targets) {
      
      if(N_target == N_start) {
        # First iteration: use original dataset only
        data_current <- data_original
        N_resampled <- 0  # No resampled points yet
      } else {
        # How many points to ADD (always from original dataset)
        N_to_add <- N_target - N_start
        
        # Resample from ORIGINAL dataset (not accumulated data!)
        indices_boot <- sample(1:nrow(data_original), size = N_to_add, replace = TRUE)
        data_resampled <- data_original[indices_boot, , drop = FALSE]
        
        # Combine original + resampled
        data_current <- rbind(data_original, data_resampled)
        N_resampled <- N_to_add
      }
      
      # Estimate ID on current dataset
      ID_estimate <- tryCatch(
        ID_est(data_current, alpha, nrow(data_current), p = 1),
        error = function(e) NA
      )
      
      # Store results
      results <- rbind(results, data.frame(
        sim = i,
        d = d,
        N_original = N_start,
        N_resampled = N_resampled,
        N_total = nrow(data_current),
        ID_estimate = ID_estimate
      ))
    }
    return(results)
  }
  return(all_results)
}

# EXECUTE THE FUNCTION
d <- 5
alpha <- 3
N_start <- 200    # Small original dataset
N_max <- 1000     # Maximum total size
N_step <- 100     # Add 100 points at each step
n_sim <- 500      # Number of simulations

resample_results <- incremental_resample(d, alpha, N_start, N_max, N_step, n_sim)

# ANALYZE RESULTS: Find where estimates become stable
stability_analysis <- resample_results %>%
  group_by(N_resampled) %>%
  summarise(
    mean_ID = mean(ID_estimate, na.rm = TRUE),
    sd_ID = sd(ID_estimate, na.rm = TRUE),
    RMSE = sqrt(mean((ID_estimate - d)^2, na.rm = TRUE)),
    CV = sd_ID / mean_ID,  # Coefficient of Variation
    within_10_percent = mean(abs(ID_estimate - d) / d < 0.1, na.rm = TRUE) * 100,
    n_valid = sum(!is.na(ID_estimate)),
    .groups = "drop"
  )

View(stability_analysis)

# FIND MINIMUM RESAMPLED SIZE FOR STABLE ESTIMATES
# Definition of "stable": CV < 0.1 or RMSE < threshold
stable_threshold_CV <- 0.1
stable_threshold_RMSE <- 0.5

min_stable_size <- stability_analysis %>%
  filter(CV < stable_threshold_CV | RMSE < stable_threshold_RMSE) %>%
  slice(1) %>%
  pull(N_resampled)

message("Minimum resampled points for stable estimates: ", min_stable_size)

# PLOT: Stability vs Resampled Size
ggplot(stability_analysis, aes(x = N_resampled)) +
  geom_line(aes(y = RMSE), color = "red", size = 1) +
  geom_point(aes(y = RMSE), color = "red", size = 2) +
  geom_hline(yintercept = stable_threshold_RMSE, linetype = "dashed", color = "darkred") +
  geom_vline(xintercept = min_stable_size, linetype = "dotted", color = "blue", size = 1) +
  annotate("text", x = min_stable_size + 50, y = max(stability_analysis$RMSE) * 0.9,
           label = paste("Min stable:", min_stable_size), hjust = 0) +
  labs(
    title = paste("Stability of ID Estimates with Resampling (d =", d, ")"),
    subtitle = paste("Original dataset:", N_start, "points"),
    x = "Number of Resampled Points Added",
    y = "RMSE"
  ) +
  theme_bw()

# PLOT: Boxplot of ID estimates at each resampling level
ggplot(resample_results, aes(x = factor(N_total), y = ID_estimate)) +
  geom_boxplot(fill = "#d5d9ff", outlier.color = "red") +
  geom_hline(yintercept = d, linetype = "dashed", color = "darkgreen", size = 1) +
  coord_cartesian(ylim = c(0, d * 2)) +
  labs(
    x = "Number of Resampled Points Added",
    y = "ID Estimate"
  ) +
  theme_bw()

##################################################
# boot version
library(boot)

ID_est_boot <- function(data, indices, alpha) {
  d <- data[indices, , drop = FALSE]
  N_tot <- nrow(d)
  ID_est(d, alpha = alpha, N_tot = N_tot)
}


Bootstrap_func_boot <- function(data, alpha = NULL, B = 200) {
  boot_result <- boot(
    data = data,
    statistic = ID_est_boot,
    R = B,
    alpha = alpha,
    parallel = "multicore", 
    ncpus = detectCores() - 1
  )

  ci <- boot.ci(boot_result, type = "perc")
  
  list(
    mean = mean(boot_result$t, na.rm = TRUE),
    sd = sd(boot_result$t, na.rm = TRUE),
    ci = ci$percent[4:5],  # Lower e upper
    boot_obj = boot_result  # Per BCa se vuoi
  )
}

for (row in 1:nrow(coverage_gr)) {
  d_val <- coverage_gr$d[row]
  N_tot <- coverage_gr$N_tot[row]
  
  cat(sprintf("Running d = %d, N = %d...\n", d_val, N_tot))
  
  results_row <- list()
  
  for (i in 1:n_sim) {
    data <- generate_datasets(type = "Normal", N_tot = N_tot, d = d_val, Noise = Noise)
    
    estimate <- ID_est(data, alpha = alpha, N_tot = N_tot)
    boot_res <- Bootstrap_func_boot(data, alpha = alpha, B = B)  # ← PARALLELO

    results_row[[i]] <- data.frame(
      sim = i,
      d = d_val,
      N_tot = N_tot,
      estimate = estimate,
      boot_mean = boot_res$mean,
      boot_sd = boot_res$sd,
      ci_lower = boot_res$ci[1],
      ci_upper = boot_res$ci[2],
      covers = (boot_res$ci[1] <= d_val) & (d_val <= boot_res$ci[2])
    )
    
    if (i %% 5 == 0) cat(sprintf("  Sim %d/%d done\n", i, n_sim))
  }
  
  results_all[[row]] <- do.call(rbind, results_row)
}


results_df <- do.call(rbind, results_all)
  ' ALL coverage results are FALSE'