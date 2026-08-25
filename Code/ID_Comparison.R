#########################################
# Estimator functions + Python/pyFCI setup -- generate_datasets,
# estimators_function, abide_comparison, run_global_FCI_py, compute_FCI_py
# etc. all live in Code/ID_functions.R (this file used to keep its own
# local copies of generate_datasets/estimators_function, and called
# abide_comparison without it being defined or sourced anywhere).
source("Code/ID_functions.R")
setup_pyfci()

# MC RUNS ###########################
run_comparison <- function(grid, n_sim, k_adaptive = FALSE, estimators, alpha = NULL, k = NULL, centers = NULL) {
  results <- do.call(rbind, lapply(1:nrow(grid), function(i) {
    message("Running grid point ", i, " out of ", nrow(grid))

    row <- grid[i, ]
    D <- if ("D" %in% names(row)) row$D else row$d
    

    sim_res <- foreach(sim = 1:n_sim, .combine = rbind,
      .packages = c("MASS", "FNN", "intrinsicDimension", "transport", "gsl" , "minpack.lm"),
      .export = c("generate_datasets", "estimators_function", "ID_est", 
                  "abids_all", "addNoise",
                  "compute_ABID_ID", "abid", "alpha", "k", "centers",
                   "alpha", "k", "estimators")) %dorng% {

      # generate data
      data <- generate_datasets(
        type = row$type,
        d = row$d,
        D = D,
        N_tot = row$N_tot,
        Noise = ifelse("Noise" %in% names(row), row$Noise, 0)
      )
      
      # knn 
      nn_result <- FNN::get.knn(data, k = max(k, 10))
      nn_indices <- nn_result$nn.index

      # estimates
      estimates <- estimators_function(data, alpha = alpha, k = k, centers = centers, nn = nn_indices, estimators = estimators)
      cbind(row, sim = sim, estimates)
    }
    sim_res
  }))
  return(results)
}

# ===========================================
# 1st experiment - high dimensionality ======

d_values <- c(3, 6, 10, 20, 30, 60) #values of d
n_sim <- 100
N_tot <- 5000
alpha = 3
k = 100
d_grid = expand.grid (d = d_values, N_tot = N_tot , type = 'Normal')
set.seed(123)
registerDoRNG(123)

compar_d <- run_comparison(grid = d_grid, n_sim = n_sim , alpha = alpha, k = k, estimators = c("Wasserstein", "ABID", "RABID"))
saveRDS(compar_d, "compar_d.rds")

# add ABIDE results
abide_d <- abide_comparison(grid = d_grid, n_sim = n_sim , n_iter = 5)
compar_d <- compar_d %>%
  left_join(abide_d, by = c("d", "N_tot", "type", "sim"))

# add global FCI results
fci_global_d <- run_global_FCI_py(d_grid, n_sim = n_sim, samples = 1000)
saveRDS(fci_global_d, "fci_global_d.rds")

compar_d <- compar_d %>%
  left_join(
    fci_global_d %>%
      select(d, N_tot, type, sim, FCI_global, FCI_x0, FCI_rmse),
    by = c("d", "N_tot", "type", "sim")
  )
saveRDS(compar_d, "compar_d_final.rds")

compar_d_df <- compar_d %>%
  group_by ( d, N_tot, type) %>% 
  summarise (
  Wass_mean = mean (Wasserstein, na.rm = TRUE),
  Wass_sd = sd( Wasserstein, na.rm = TRUE),
  glob_FCI_mean = mean (FCI_global, na.rm = TRUE),
  glob_FCI_sd = sd(FCI_global, na.rm = TRUE),
  ABID_mean = mean (ABID , na.rm = TRUE ),
  ABID_sd = sd( ABID , na.rm = TRUE ),
  RABID_mean = mean (RABID , na.rm = TRUE ),
  RABID_sd = sd (RABID , na.rm = TRUE ),
  ABIDE_mean = mean (ABIDE_id , na.rm = TRUE ),
  ABIDE_sd = sd (ABIDE_id , na.rm = TRUE ),
  .groups = 'drop')
# plots

ggplot(compar_d_df, aes(x = d)) +
  geom_line(aes(y = d), color = 'black', linetype = "dashed", size = 1) +
  geom_line(aes(y = Wass_mean, color = "Wasserstein"), size = 0.6) +
  geom_point(aes(y = Wass_mean, color = "Wasserstein"), size = 1) +
  geom_line(aes(y = glob_FCI_mean, color = "FCI"), size = 0.6) +
  geom_point(aes(y = glob_FCI_mean, color = "FCI") , size = 1 ) +
  geom_line(aes(y = ABID_mean, color = "ABID"), size = 0.6) +
  geom_point(aes(y = ABID_mean, color = "ABID"), size = 1) +
  geom_line(aes(y = RABID_mean, color = "RABID"), size = 0.6) +
  geom_point(aes(y = RABID_mean, color = "RABID"), size = 1) +
  geom_line(aes(y = ABIDE_mean, color = "ABIDE"), size = 0.6) +
  geom_point(aes(y = ABIDE_mean, color = "ABIDE"), size = 1) +
  labs(
    x = "d ",
    y = "ID Estimated ",
    color = ' Estimator '
  ) +
  scale_color_discrete() +
  theme_bw() + 
scale_x_continuous(
    breaks = d_values,         
    labels = d_values) +
  scale_y_continuous(
    breaks = d_values,         
    labels = d_values) +
  theme(aspect.ratio = 1)

ggsave("compar_d100.png", path = "Images", width = 10, height = 6)

# ===============================================
# 2nd experiment - varying sample size ==========

N_tot_values <- c(500, 1000, 2000, 3000, 5000, 7500, 10000)
d = 5 
n_sim <- 100
alpha = 3
k = 100
N_grid = expand.grid (d = d, N_tot = N_tot_values , type = 'Normal')


compar_N <- run_comparison(grid = N_grid, n_sim = n_sim , alpha, k, estimators = c("Wasserstein",  "ABID", "RABID"))
saveRDS(compar_N, "compar_N.rds")

abid_N <- abide_comparison(grid = N_grid, n_sim = n_sim , n_iter = 5)
compar_N <- compar_N %>%
  left_join(abid_N, by = c("d", "N_tot", "type", "sim"))

fci_global_N <- run_global_FCI_py(N_grid, n_sim = n_sim, samples = 1000)
saveRDS(fci_global_N, "fci_global_N.rds")

compar_N <- compar_N %>%
  left_join(
    fci_global_N %>%
      select(d, N_tot, type, sim, FCI_global, FCI_x0, FCI_rmse),
    by = c("d", "N_tot", "type", "sim")
  )
saveRDS(compar_N, "compar_N_final.rds")

compar_N_df <- compar_N %>%
  group_by ( d, N_tot, type) %>% 
  summarise (
  Wass_mean = mean (Wasserstein, na.rm = TRUE),
  Wass_sd = sd( Wasserstein, na.rm = TRUE),
  glob_FCI_mean = mean (FCI_global, na.rm = TRUE),
  glob_FCI_sd = sd(FCI_global, na.rm = TRUE),
  ABID_mean = mean (ABID , na.rm = TRUE ),
  ABID_sd = sd( ABID , na.rm = TRUE ),
  RABID_mean = mean (RABID , na.rm = TRUE ),
  RABID_sd = sd (RABID , na.rm = TRUE ),
  ABIDE_mean = mean (ABIDE_id , na.rm = TRUE ),
  ABIDE_sd = sd (ABIDE_id , na.rm = TRUE ),
  .groups = 'drop')
compar_N_long <- compar_N_df %>%
  pivot_longer(
    cols = c(Wass_mean, glob_FCI_mean, ABID_mean, RABID_mean,
             Wass_sd, glob_FCI_sd, ABID_sd, RABID_sd, ABIDE_mean, ABIDE_sd),
    names_to = c("Estimator", ".value"),
    names_pattern = "(.*)_(mean|sd)"
  )

ggplot(compar_N_long, aes(x = N_tot, y = mean, color = Estimator)) +
  geom_line(size = 0.6) +
  geom_point(size = 1) +
  geom_errorbar(aes(ymin = mean - 1.96 * sd / sqrt(n_sim), ymax = mean + 1.96 * sd / sqrt(n_sim)), width = 200, linewidth = 0.5) +
  geom_hline(aes(yintercept = d), color = "black", linetype = "dashed", size = 1, inherit.aes = FALSE) +
  labs(
    x = "N",
    y = "ID Estimate",
    color = "Estimator"
  ) +
  scale_x_continuous(breaks = N_tot_values, labels = N_tot_values) +
  scale_y_continuous(breaks = c(3.5,4,4.5,5,5.5,6), labels = c(3.5,4,4.5,5,5.5,6)) +
  theme_bw() +
  theme(aspect.ratio = 1)
ggsave("compar_N100.png", path = "Images", width = 10, height = 6)


# ==============================================
# 3rd simulation - varying noise ============
N_tot = 5000
d = c( 5, 10 )

n_sim = 100
alpha = 3
k = 100
sigma_noise <- 10^(-(seq(4, 1, -1) ))
s_grid = expand.grid ( d = d,  N_tot = N_tot , Noise  = sigma_noise, type = 'Normal')


s_grid$D <- s_grid$d + 5  # ambient dimension, same "+5" margin as the other d-sweeps
set.seed(123)
registerDoRNG(123)

compar_noise2 <- run_comparison(grid = s_grid, n_sim = n_sim , alpha, k, estimators = c("Wasserstein", "ABID", "RABID"))

abid_noise <- abide_comparison(grid = s_grid, n_sim = n_sim , n_iter = 5)
compar_noise2 <- compar_noise2 %>%
  left_join(abid_noise, by = c("d", "N_tot", "type", "D", "Noise", "sim"))

fci_global_noise <- run_global_FCI_py(s_grid, n_sim = n_sim, samples = 1000)

compar_noise2 <- compar_noise2 %>%
  left_join(
    fci_global_noise %>%
      select(d, N_tot, type, D, Noise, sim, FCI_global, FCI_x0, FCI_rmse),
    by = c("d", "N_tot", "type", "D", "Noise", "sim")
  )
saveRDS(compar_noise2, "compar_noise2.rds")

#summaries===========================
compar_noise_df2 <- compar_noise2 %>%
  group_by ( d, N_tot, type, D, Noise) %>% 
  summarise (
  Wass_mean = mean (Wasserstein, na.rm = TRUE),
  Wass_sd = sd( Wasserstein, na.rm = TRUE),
  glob_FCI_mean = mean (FCI_global, na.rm = TRUE),
  glob_FCI_sd = sd(FCI_global, na.rm = TRUE),
  ABID_mean = mean (ABID , na.rm = TRUE ),
  ABID_sd = sd( ABID , na.rm = TRUE ),
  RABID_mean = mean (RABID , na.rm = TRUE ),
  RABID_sd = sd (RABID , na.rm = TRUE ),
  ABIDE_mean = mean (ABIDE_id , na.rm = TRUE ),
  ABIDE_sd = sd (ABIDE_id , na.rm = TRUE ),
  .groups = 'drop') 

compar_noise_long2 <- compar_noise_df2 %>%
  pivot_longer(
    cols = c(Wass_mean, glob_FCI_mean, ABID_mean, RABID_mean,
             Wass_sd, glob_FCI_sd, ABID_sd, RABID_sd, ABIDE_mean, ABIDE_sd),
    names_to = c("Estimator", ".value"),
    names_pattern = "(.*)_(mean|sd)"
  )

#Plots!==========================


ggplot(compar_noise_long2, aes(x = Noise, y = mean, color = Estimator, fill = Estimator)) +
  geom_line(size = 0.6) +
  geom_point(size = 1) +
  geom_errorbar(aes(ymin = mean - 1.96 * sd / sqrt(n_sim), ymax = mean + 1.96 * sd / sqrt(n_sim)), 
                width = 0.1 , linewidth = 0.1) +
  geom_hline(aes(yintercept = d), color = "black", linetype = "dashed", size = 1, inherit.aes = FALSE) +
  labs(
    x = expression(sigma[epsilon]),
    y = "ID Estimate",
    color = "Estimator",
    fill = "Estimator"
  ) +
  facet_wrap(~d, scales = 'free_y', labeller = label_bquote(cols = d == .(d))) +
  scale_x_log10(
    breaks = sigma_noise,
    labels = scales::trans_format("log10", scales::math_format(10^.x))
  ) +
  theme_bw() +
  theme(aspect.ratio = 1)

ggsave("compar_noise100.png", path = "Images", width = 10, height = 6)




#=========================================================
# Additional experiment: hypercubes, spheres, swissroll
# Comparison: Wasserstein, ABID, ABIDE, FCI (global) only

d <- c(3, 10, 30)
N <- 5000
D <- 2 * d
type <- c('HyperCube', 'Hypersphere')

extra_grid <- merge(
  data.frame(d = d, D = D),             
  expand.grid(N_tot = N, type = type)
)
# add SwissRoll separately (D=3)
extra_grid <- rbind(extra_grid, data.frame(d = 2, D = 3, N_tot = 5000, type = 'SwissRoll')) 
n_sim <- 100    # come nel 1st/2nd esperimento
alpha <- 3
k <- 100
set.seed(123)
registerDoRNG(123)

# Wasserstein + ABID
compar_extra <- run_comparison(grid = extra_grid, n_sim = n_sim, alpha = alpha, k = k,
                                estimators = c("Wasserstein", "ABID"))
saveRDS(compar_extra, "compar_extra.rds")

# ABIDE
registerDoRNG(123)
abide_extra <- abide_comparison(grid = extra_grid, n_sim = n_sim, n_iter = 5)
compar_extra <- compar_extra %>%
  left_join(abide_extra, by = c("d", "N_tot", "type", "D", "sim"))

# FCI globale
registerDoRNG(123)
fci_global_extra <- run_global_FCI_py(extra_grid, n_sim = n_sim, samples = 1000)
saveRDS(fci_global_extra, "fci_global_extra.rds")

compar_extra <- compar_extra %>%
  left_join(
    fci_global_extra %>% select(d, N_tot, type, D, sim, FCI_global, FCI_x0, FCI_rmse),
    by = c("d", "N_tot", "type", "D", "sim")
  )
saveRDS(compar_extra, "compar_extra_final.rds")

# summaries
compar_extra_df <- compar_extra %>%
  group_by(type, d, N_tot, D) %>%
  summarise(
    Wasserstein_mean = mean(Wasserstein, na.rm = TRUE),
    Wasserstein_sd   = sd(Wasserstein, na.rm = TRUE),
    Wasserstein_RMSE = sqrt(mean((Wasserstein - d)^2, na.rm = TRUE)),
    ABID_mean  = mean(ABID, na.rm = TRUE),
    ABID_sd    = sd(ABID, na.rm = TRUE),
    ABID_RMSE  = sqrt(mean((ABID - d)^2, na.rm = TRUE)),
    ABIDE_mean = mean(ABIDE_id, na.rm = TRUE),
    ABIDE_sd   = sd(ABIDE_id, na.rm = TRUE),
    ABIDE_RMSE = sqrt(mean((ABIDE_id - d)^2, na.rm = TRUE)),
    FCI_mean   = mean(FCI_global, na.rm = TRUE),
    FCI_sd     = sd(FCI_global, na.rm = TRUE),
    FCI_RMSE   = sqrt(mean((FCI_global - d)^2, na.rm = TRUE)),
    .groups = "drop"
  )

write.csv(compar_extra_df, "compar_extra_summary.csv", row.names = FALSE)

library(knitr)
library(kableExtra)

compar_extra_table <- compar_extra_df %>%
  select(type, d, N_tot, D,
         Wasserstein_mean, Wasserstein_RMSE,
         ABID_mean, ABID_RMSE,
         ABIDE_mean, ABIDE_RMSE,
         FCI_mean, FCI_RMSE) %>%
         mutate(across(where(is.numeric), ~ round(.x, 2)))
tex_tab <- compar_extra_table %>%
  kable(
    format = "latex", booktabs = TRUE, row.names = FALSE,
    col.names = c("Type", "d", "N", "D", rep(c("Mean", "RMSE"), 4)),
    caption = "Comparison of ID estimators (Wasserstein, ABID, ABIDE, FCI) on HyperCube, Hypersphere and Swiss roll data."
  ) %>%
  add_header_above(c(" " = 4, "Wasserstein" = 2, "ABID" = 2, "ABIDE" = 2, "FCI" = 2)) %>%
  kable_styling(latex_options = c("hold_position", "scale_down"), font_size = 8)

cat(as.character(tex_tab), file = "compar_extra_table.tex")

# plot
# SwissRoll has a single (d, D) point in the grid (true d = 2 regardless
# of the requested d) -- it has nothing for geom_line() to connect and
# looks bad as a single dot next to two full d-sweeps. Swap it for the
# Gaussian d-sweep (compar_d_df, 1st experiment above): flat/well-behaved
# baseline next to the two curved manifolds where ABID/ABIDE collapse --
# makes the "it's curvature, not the estimators" point visually.
normal_for_plot <- compar_d_df %>%
  filter(type == "Normal") %>%
  transmute(
    type = "Gaussian",
    d, N_tot, D = d,
    Wasserstein_mean = Wass_mean,     Wasserstein_sd = Wass_sd,
    ABID_mean         = ABID_mean,    ABID_sd        = ABID_sd,
    ABIDE_mean        = ABIDE_mean,   ABIDE_sd       = ABIDE_sd,
    FCI_mean          = glob_FCI_mean, FCI_sd        = glob_FCI_sd
  )

compar_extra_df3 <- compar_extra_df %>%
  filter(type != "SwissRoll") %>%
  select(type, d, N_tot, D,
         Wasserstein_mean, Wasserstein_sd, ABID_mean, ABID_sd,
         ABIDE_mean, ABIDE_sd, FCI_mean, FCI_sd) %>%
  bind_rows(normal_for_plot)

# banda = IC 95% della MEDIA Monte Carlo: mean +/- 1.96 * sd / sqrt(n_sim)
# n_sim = 100 sia per compar_extra che per compar_d (1st experiment) --
# NON N_tot (quello e' la dimensione di un singolo dataset, gia' dentro sd)
n_sim_extra <- 100

p_extra <- ggplot(compar_extra_df3, aes(x = d)) +
  geom_ribbon(aes(ymin = Wasserstein_mean - 1.96 * Wasserstein_sd / sqrt(n_sim_extra),
                   ymax = Wasserstein_mean + 1.96 * Wasserstein_sd / sqrt(n_sim_extra),
                   fill = "Wasserstein"), alpha = 0.15, color = NA) +
  geom_ribbon(aes(ymin = ABID_mean - 1.96 * ABID_sd / sqrt(n_sim_extra),
                   ymax = ABID_mean + 1.96 * ABID_sd / sqrt(n_sim_extra),
                   fill = "ABID"), alpha = 0.15, color = NA) +
  geom_ribbon(aes(ymin = ABIDE_mean - 1.96 * ABIDE_sd / sqrt(n_sim_extra),
                   ymax = ABIDE_mean + 1.96 * ABIDE_sd / sqrt(n_sim_extra),
                   fill = "ABIDE"), alpha = 0.15, color = NA) +
  geom_ribbon(aes(ymin = FCI_mean - 1.96 * FCI_sd / sqrt(n_sim_extra),
                   ymax = FCI_mean + 1.96 * FCI_sd / sqrt(n_sim_extra),
                   fill = "FCI"), alpha = 0.15, color = NA) +
  geom_line(aes(y = d), color = "black", linetype = "dashed", size = 1) +
  geom_line(aes(y = Wasserstein_mean, color = "Wasserstein"), size = 0.6) +
  geom_point(aes(y = Wasserstein_mean, color = "Wasserstein"), size = 1) +
  geom_line(aes(y = ABID_mean, color = "ABID"), size = 0.6) +
  geom_point(aes(y = ABID_mean, color = "ABID"), size = 1) +
  geom_line(aes(y = ABIDE_mean, color = "ABIDE"), size = 0.6) +
  geom_point(aes(y = ABIDE_mean, color = "ABIDE"), size = 1) +
  geom_line(aes(y = FCI_mean, color = "FCI"), size = 0.6) +
  geom_point(aes(y = FCI_mean, color = "FCI"), size = 1) +
  facet_wrap(~ type, scales = "free") +
  labs(x = "d", y = "ID Estimated", color = NULL, fill = NULL) +
  scale_color_discrete() +
  scale_fill_discrete() +
  theme_bw() +
  theme(aspect.ratio = 1) +
  theme(legend.position = "bottom") +
  theme(
    plot.background  = element_rect(fill = "transparent", color = NA),
    panel.background = element_rect(fill = "white", color = NA),
    legend.background = element_rect(fill = "transparent", color = NA),
    legend.key        = element_rect(fill = "transparent", color = NA)
  )

print(p_extra)
ggsave("compar_extra.png", plot = p_extra, path = "Images", width = 10, height = 6, bg = "transparent")

# ================================================================
# Hypersphere completion, in two steps.
#
# Step 1 (d=3,10,30): compar_extra_DEF.rds only has Wasserstein, ABID,
# ABIDE, global FCI -- RABID/local FCI/geodesic Wasserstein (same grid
# as extra_grid, n_sim=100) are computed here (not a separate script
# anymore) if hypersphere_missing.rds doesn't already exist.
#
# Step 2 (d=60): adds the point used in the thesis but missing from
# Step 1's grid, regenerating it here if not already present -- same
# estimators/parameters as Step 1 (k=100, kwass=30, lambda=0.05,
# centers=30).
# ================================================================
if (!file.exists("hypersphere_missing.rds")) {
  d_values_missing <- c(3, 10, 30)
  grid_missing <- data.frame(type = "Hypersphere", d = d_values_missing,
                              D = 2 * d_values_missing, N_tot = 5000)

  cores <- parallel::detectCores()
  cl <- makeCluster(max(cores - 4, 1))
  registerDoParallel(cl)
  set.seed(123)
  registerDoRNG(123)
  n_sim_missing <- 100
  k_missing <- 100; kwass_missing <- 30; lambda_missing <- 0.05

  all_missing <- list()
  for (i in 1:nrow(grid_missing)) {
    message("Hypersphere missing -- grid point ", i, " / ", nrow(grid_missing),
            " (d = ", grid_missing$d[i], ")")
    row <- grid_missing[i, ]

    datasets <- foreach(sim = 1:n_sim_missing, .combine = list, .multicombine = TRUE,
      .packages = c("intrinsicDimension")) %dorng% {
      intrinsicDimension::hyperSphere(Ns = row$N_tot, d = row$d, n = row$D, sd = 0)
    }

    sim_results <- lapply(seq_along(datasets), function(sim) {
      data <- datasets[[sim]]
      nn <- FNN::get.knn(data, k = k_missing)$nn.index
      knn_geo <- FNN::get.knn(data, k = kwass_missing)

      data.frame(
        sim = sim,
        RABID           = tryCatch(compute_ABID_ID(data, k = k_missing, nn = nn, raw = TRUE), error = function(e) NA_real_),
        FCI_local       = tryCatch(compute_local_FCI_fixed_k(data, k = k_missing, centers = 30), error = function(e) NA_real_),
        Wasserstein_geo = tryCatch(ID_est_graph(data, alpha = 3, p = 1, k = kwass_missing, knn = knn_geo, lambda = lambda_missing), error = function(e) NA_real_)
      )
    })
    sim_df <- do.call(rbind, sim_results)
    all_missing[[i]] <- data.frame(row[rep(1, nrow(sim_df)), , drop = FALSE], sim_df,
                                    row.names = NULL, check.names = FALSE)
  }
  stopCluster(cl)

  hyp_missing <- do.call(rbind, all_missing)
  rownames(hyp_missing) <- NULL
  saveRDS(hyp_missing, "hypersphere_missing.rds")
  write.csv(hyp_missing, "hypersphere_missing.csv", row.names = FALSE)
  message("Generated hypersphere_missing.rds/.csv (RABID, FCI_local, Wasserstein_geo)")
} else {
  hyp_missing <- readRDS("hypersphere_missing.rds")  # RABID, FCI_local, Wasserstein_geo
}
hyp_old <- readRDS("compar_extra_DEF.rds") %>% filter(type == "Hypersphere")

compar_extra_hypersphere <- hyp_old %>%
  left_join(hyp_missing %>% select(d, D, N_tot, sim, RABID, FCI_local, Wasserstein_geo),
            by = c("d", "D", "N_tot", "sim"))

if (!60 %in% compar_extra_hypersphere$d) {
  d_new <- 60; D_new <- 120; N_tot_new <- 5000
  n_sim_new <- 100
  k_new <- 100; kwass_new <- 30; lambda_new <- 0.05

  cores <- parallel::detectCores()
  cl <- makeCluster(max(cores - 4, 1))
  registerDoParallel(cl)
  set.seed(999)
  registerDoRNG(999)

  message("Generating ", n_sim_new, " Hypersphere datasets at d=", d_new, "...")
  datasets <- foreach(sim = 1:n_sim_new, .combine = list, .multicombine = TRUE,
    .packages = c("intrinsicDimension")) %dorng% {
    intrinsicDimension::hyperSphere(Ns = N_tot_new, d = d_new, n = D_new, sd = 0)
  }
  stopCluster(cl)

  hyp_d60_rows <- lapply(seq_along(datasets), function(sim) {
    data <- datasets[[sim]]
    nn <- FNN::get.knn(data, k = k_new)$nn.index
    knn_geo <- FNN::get.knn(data, k = kwass_new)

    abide_res <- tryCatch(compute_ABIDE(data, n_iter = 5), error = function(e) NULL)

    data.frame(
      type = "Hypersphere", d = d_new, D = D_new, N_tot = N_tot_new, sim = sim,
      Wasserstein     = tryCatch(ID_est(data, alpha = 3, p = 1), error = function(e) NA_real_),
      Wasserstein_geo = tryCatch(ID_est_graph(data, alpha = 3, p = 1, k = kwass_new, knn = knn_geo, lambda = lambda_new), error = function(e) NA_real_),
      ABID            = tryCatch(compute_ABID_ID(data, k = k_new, nn = nn, raw = FALSE), error = function(e) NA_real_),
      RABID           = tryCatch(compute_ABID_ID(data, k = k_new, nn = nn, raw = TRUE), error = function(e) NA_real_),
      ABIDE_id        = if (is.null(abide_res)) NA_real_ else abide_res$id[length(abide_res$id)],
      FCI_global      = tryCatch(compute_FCI_py(data, samples = 1000, use_MC = TRUE), error = function(e) NA_real_),
      FCI_local       = tryCatch(compute_local_FCI_fixed_k(data, k = k_new, centers = 30), error = function(e) NA_real_)
    )
  })
  hyp_d60 <- do.call(rbind, hyp_d60_rows)
  saveRDS(hyp_d60, "hypersphere_d60_addition.rds")

  # compar_extra_hypersphere has extra columns (ABIDE_id_err,
  # ABIDE_k_star, FCI_x0, FCI_rmse) not recomputed here -- bind_rows()
  # fills them with NA for the new rows instead of failing on the
  # column mismatch.
  compar_extra_hypersphere <- bind_rows(compar_extra_hypersphere, hyp_d60)
}

saveRDS(compar_extra_hypersphere, "compar_extra_hypersphere.rds")
write.csv(compar_extra_hypersphere, "compar_extra_hypersphere.csv", row.names = FALSE)
message("Saved: compar_extra_hypersphere.rds/.csv (all 7 estimators, Hypersphere)")

