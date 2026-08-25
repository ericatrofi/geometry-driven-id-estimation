source("Code/ID_functions.R")

library(foreach)
library(doParallel)
library(doRNG)
library(dplyr)
library(ggplot2)

# === PARAMETRI ===
d_values <- c(5)
N_values <- c(2000, 5000, 10000)
n_sim <- 100
B <- 300
alpha <- 3
Noise <- 0

# 1st version 
Bootstrap_func <- function(data,  alpha = NULL, B = 100) {
  N_tot <- nrow(data)
  id_boot <- numeric(B)
  id_boot <- replicate(B, {
    boot_idx <- sample(1:N_tot, size = N_tot, replace = TRUE)
    ID_est(data[boot_idx, , drop = FALSE], alpha = alpha, N_tot = N_tot)
  })
  list(
    mean = mean(id_boot, na.rm = TRUE),
    sd = sd(id_boot, na.rm = TRUE),
    ci = quantile(id_boot, probs = c(0.025, 0.975), na.rm = TRUE)
  )
}

# Parallelized version 
Bootstrap_func_parallel <- function(data, alpha = NULL, B = 100) {
  N_tot <- nrow(data)
  
  # Parallelizza su B
  id_boot <- foreach(b = 1:B, .combine = c,
                     .packages = c("transport"),
                     .export = c("ID_est", "generate_datasets")) %dopar% {
    boot_idx <- sample(1:N_tot, size = N_tot, replace = TRUE)
    ID_est(data[boot_idx, , drop = FALSE], alpha = alpha, N_tot = N_tot)
  }
  print(head(id_boot, 10))
  # Check: summary statistico
  print(summary(id_boot))
  # Check: quantili estremi
  print(quantile(id_boot, probs = c(0.01, 0.05, 0.5, 0.95, 0.99), na.rm = TRUE))
  list(
    mean = mean(id_boot, na.rm = TRUE),
    sd = sd(id_boot, na.rm = TRUE),
    ci = quantile(id_boot, probs = c(0.025, 0.975), na.rm = TRUE)
  )

}
data <- generate_datasets(type = "Normal", N_tot = 2000, d = 5, Noise = 0)
ID_est (data, alpha = 3, p = 1, N_tot = 2000)
Bootstrap_func_parallel(data, alpha = 3, B = 300)
Bootstrap_func(data , alpha = 3, B = 500)

# version that usses unique points in the bootstrap sample 
Bootstrap_func <- function(data, alpha = NULL, B = 100) {
  N_tot <- nrow(data)
  id_boot <- foreach(b = 1:B, .combine = c,
                     .packages = c("transport"),
                     .export = c("ID_est", "generate_datasets")) %dopar% {
    boot_idx <- sample(1:N_tot, size = N_tot, replace = TRUE)
    unique_idx <- unique(boot_idx)
    data_boot <- data[unique_idx, , drop = FALSE]
    N_unique <- length(unique_idx)
    ID_est(data_boot, alpha = alpha, N_tot = N_unique)
  }
  list(
    mean = mean(id_boot, na.rm = TRUE),
    sd = sd(id_boot, na.rm = TRUE),
    ci = quantile(id_boot, probs = c(0.025, 0.975), na.rm = TRUE)
  )
}

# === SETUP PARALLELO ===
n_cores <- detectCores() - 2
cl <- makeCluster(n_cores)
registerDoParallel(cl)

# test veloce con diversi N 
d_values <- c(5) 
N_values <- 5000
n_sim <- 10 
coverage_gr <- expand.grid(d = d_values, N_tot = N_values)

set.seed(123)
registerDoRNG(123)

# === SIMULAZIONE ===
results_all <- list()
start_time <- Sys.time()

for (row in 1:nrow(coverage_gr)) {
  d_val <- coverage_gr$d[row]
  N_tot <- coverage_gr$N_tot[row]
  
  cat(sprintf("Running d = %d, N = %d...\n", d_val, N_tot))
  
  results_row <- vector("list", n_sim)
  
  for (i in 1:n_sim) {
    data <- generate_datasets(type = "Normal", N_tot = N_tot, d = d_val, Noise = Noise)
    
    estimate <- ID_est(data, alpha = alpha, N_tot = N_tot)
    boot_res <- Bootstrap_func(data, alpha = alpha, B = B)  # ← PARALLELO
    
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

end_time <- Sys.time()
cat("Total simulation time:", difftime(end_time, start_time, units = "mins"), "min\n")

stopCluster(cl)

# === COMBINA RISULTATI ===
results_df <- do.call(rbind, results_all)
saveRDS(results_df, "bootstrap_results_raw.rds")

# === COVERAGE SUMMARY ===
coverage_summary <- results_df %>%
  group_by(d, N_tot) %>%
  summarise(
    coverage = mean(covers),
    mean_estimate = mean(estimate),
    bias = mean(estimate) - first(d),
    mean_ci_width = mean(ci_upper - ci_lower),
    .groups = "drop"
  )

print(coverage_summary)
cat("\nCoverage:", mean(results_df$covers), "\n")


# === PLOT ===
ggplot(coverage_summary, aes(x = factor(N_tot), y = coverage, fill = factor(d))) +
  geom_bar(stat = "identity", position = "dodge") +
  geom_hline(yintercept = 0.95, linetype = "dashed", color = "red") +
  labs(x = "Sample Size (N)", y = "Coverage", fill = "d") +
  scale_y_continuous(limits = c(0, 1), labels = scales::percent) +
  theme_bw()

ggsave("coverage_plot.png", width = 8, height = 5)


sum(results_df$covers) / nrow(results_df)
save.image(file = "THESIS_Bootstrap.RData")

stopCluster(cl)
