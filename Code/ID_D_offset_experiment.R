# ================================================================
# D = d + 5 -- re-run of the Normal/Gaussian ID_def.R experiments
# with a genuine ambient embedding
# ================================================================
# In ID_def.R, the two Gaussian ("Normal") experiments -- the d-sweep
# in "Robustness in High Dimensionality" and the N-sweep in "Asymptotic
# Behavior" -- implicitly used ambient dimension D == d (mvrnorm has no
# embedding step at all). This script reruns just those two experiments
# with a genuine D = d + 5 embedding instead: pad with (D - d) zero
# columns, then apply a random orthogonal rotation so the d-dimensional
# subspace isn't trivially axis-aligned in R^D. Since W1(Pn, P'n) is
# computed from Euclidean pairwise distances, embedding is (in theory)
# an isometry: it should not change ID_est at all if the estimator's
# sample complexity really is independent of the ambient dimension, as
# claimed in the Block et al. paper -- this doubles as a sanity check
# of that claim, not just a "more realistic" simulation setting.
#
# HyperCube and HyperBall are intentionally NOT touched here -- they
# keep their existing D = d+1 embedding from ID_def.R. Only "the
# normals" get D = d+5, per instructions.
#
# The NOISE experiment in ID_def.R (D <- 50, addNoise with sigma_noise)
# is intentionally left untouched here -- per instructions it already
# does what it should.
#
# Self-contained: does not source ID_def.R / ID_functions.R (both mix
# function defs with long-running / interactive top-level code: View(),
# install.packages(), absolute-path load()s). ID_est is redefined here
# byte-for-byte matching ID_def.R's original (no floor on n, no floor
# on W) so this experiment isolates D as the only variable that changes.
#
# STATUS: thesis-scale (n_sim = 1000, N_tot up to 10000) -- this is a
# real ~1h+ run, not a quick draft. Run with caffeinate / on AC power.
# ================================================================

library(MASS)
library(transport)
library(intrinsicDimension)
library(dplyr)
library(ggplot2)
library(foreach)
library(doParallel)
library(doRNG)

out_dir_img  <- "Images"
out_dir_root <- "."

D_OFFSET <- 5   # the "+5" the thesis now wants instead of D == d (or d+1)

# ---------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------

# Embed N x d data into R^D (D >= d): zero-pad, then rotate by a random
# orthogonal D x D matrix so the subspace isn't axis-aligned.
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

ID_est <- function(data, alpha, N_tot = NULL, p=1) {
    N_tot <- nrow(data) #total sample size
    n = floor(N_tot / (2 * (alpha + 1))) #sample size for Pn and P'n
  # 1. Split the data into four samples
    sample1 <- data[1:n, ] # Pn
    sample2 <- data[(n + 1):(2 * n), ] # P'_n
    sample3 <- data[(2 * n + 1):(2 * n + alpha * n), ] # P_alpha_n
    sample4 <- data[(2 * n + alpha * n + 1):(2 * n + 2 * alpha * n), ]
  #2. wasserstein distances
    W1 <- transport::wasserstein(pp(sample1), pp(sample2), p=p)
    W2 <- transport::wasserstein(pp(sample3), pp(sample4), p=p)

      W1 <- max(W1, 1e-12)
      W2 <- max(W2, 1e-12)
  # 3. estimate the intrinsic dimension
    d_est <- log(alpha) / (log(W1) - log(W2))     

  #return ID results
    return(d_est)
}

summarise_ID <- function(res) {
  res %>%
    group_by(d, D, N_tot) %>%
    summarise(
      mean_ID = mean(ID_estimate, na.rm = TRUE),
      sd_ID   = sd(ID_estimate, na.rm = TRUE),
      RMSE    = sqrt(mean((ID_estimate - d)^2, na.rm = TRUE)),
      n_valid = sum(!is.na(ID_estimate)),
      lower_CI = mean_ID - 1.96 * sd_ID / sqrt(n_valid),
      upper_CI = mean_ID + 1.96 * sd_ID / sqrt(n_valid),
      .groups = "drop"
    )
}

# ---------------------------------------------------------------
# Parallel cluster (set up once, torn down at the very end)
# ---------------------------------------------------------------
cores <- detectCores()
cl    <- makeCluster(max(1, cores - 4))
registerDoParallel(cl)
message(sprintf("Registered %d parallel workers.", getDoParWorkers()))

# =================================================================
# EXPERIMENT 1 -- Normal (mvrnorm), across d, now embedded in D = d+5
#                 (was: ambient == d)
# =================================================================
run_normal_experiment <- function(d_values, N_tot, n_sim, alpha, D_offset = D_OFFSET) {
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

# =================================================================
# EXPERIMENT 2 -- asymptotic behavior in N, fixed d grid,
#                 embedded in D = d+5 (was: ambient == d)
# =================================================================
run_asymptotic_experiment <- function(d_values, N_tot_values, n_sim, alpha, D_offset = D_OFFSET) {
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

# =================================================================
# DRAFT PARAMETERS -- small, just to validate the pipeline.
# Original (thesis-scale) grids from ID_def.R are commented below
# each block; swap them in once we've agreed on the real numbers.
# =================================================================
alpha <- 3
set.seed(123)
registerDoRNG(123)

# --- Experiment 1: Normal ---
d_values_normal <- c(3, 6, 10, 20, 30, 60)   # ID_def.R: same d_values
N_tot_normal     <- 5000
n_sim_normal     <- 1000                      # matches ID_def.R original / Fig. 01_d_plot
normal_res <- run_normal_experiment(d_values_normal, N_tot_normal, n_sim_normal, alpha)
normal_summary <- summarise_ID(normal_res)
saveRDS(normal_res, file.path(out_dir_root, "Wasserstein_D_raw.rds"))
write.csv(normal_summary, file.path(out_dir_root, "Wasserstein_D_summary.csv"), row.names = FALSE)

# --- Experiment 2: asymptotic in N ---
d_values_asym  <- c(3, 5, 10, 30)             # ID_def.R: same d
N_tot_values   <- c(500, 1000, 2000, 3000, 5000, 7500, 10000)  # ID_def.R original also had 7500, 10000
n_sim_asym     <- 1000                         # matches ID_def.R original
asym_res <- run_asymptotic_experiment(d_values_asym, N_tot_values, n_sim_asym, alpha)
asym_summary <- summarise_ID(asym_res)
saveRDS(asym_res, file.path(out_dir_root, "Wasserstein_asymptotic_raw.rds"))
write.csv(asym_summary, file.path(out_dir_root, "Wasserstein_asymptotic_summary.csv"), row.names = FALSE)

stopCluster(cl)

# =================================================================
# PLOTS -- one clean version per experiment (mean ID + RMSE vs d,
# or vs N for the asymptotic one), same visual style used elsewhere
# =================================================================
plot_vs_d <- function(summary_df, title, filename) {
  p <- ggplot(summary_df, aes(x = d, y = mean_ID)) +
    geom_point(size = 2) +
    geom_line() +
    geom_errorbar(aes(ymin = lower_CI, ymax = upper_CI), width = 0.8, color = "blue") +
    geom_line(aes(y = d), linetype = "dashed", color = "black") +
    labs(title = title, x = "d (D = d + 5)", y = "ID estimate") +
    theme_bw() + theme(aspect.ratio = 1)
  ggsave(filename = filename, plot = p, path = out_dir_img, width = 8, height = 6)
}


plot_vs_d(normal_summary, "Normal, D = d+5", "D_offset_normal.png")

p_asym <- ggplot(asym_summary, aes(x = N_tot, y = mean_ID)) +
  geom_point(size = 2) + geom_line() +
  geom_errorbar(aes(ymin = lower_CI, ymax = upper_CI), width = 0.1, color = "blue") +
  geom_hline(aes(yintercept = d), linetype = "dashed", color = "black") +
  facet_wrap(~ d, scales = "free_y", labeller = label_bquote(cols = d == .(d))) +
  labs(title = "Asymptotic in N, D = d+5", x = "N", y = "ID estimate") +
  theme_bw() + theme(aspect.ratio = 1)
ggsave(filename = "D_offset_asymptotic.png", plot = p_asym, path = out_dir_img, width = 10, height = 6)

# =================================================================
# LATEX TABLES -- Wasserstein only: D summary, asymptotic summary,
# and noise. Mean +/- sd and RMSE per setting, same kableExtra style
# used across the thesis. No D=d vs D=d+5 comparison here.
#
# D-summary stays long-format (D = d+5 is 1:1 with d, nothing to
# pivot). Asymptotic and noise use a wide format instead: whichever
# quantity actually varies within a d (N, or noise level) becomes a
# horizontal group of columns, one row per d -- same pattern as
# min_RMSE_table.tex already in the thesis.
# =================================================================
library(knitr)
library(kableExtra)
library(tidyr)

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

  write.csv(tab, file.path(out_dir_root, paste0(filename, ".csv")), row.names = FALSE)
  tex <- tab %>%
    kable(format = "latex", booktabs = TRUE, row.names = FALSE, caption = caption) %>%
    kable_styling(latex_options = c("hold_position", "scale_down"), font_size = 8)
  cat(as.character(tex), file = file.path(out_dir_root, paste0(filename, ".tex")))
  tab
}

# Wide-format variant: row_group_cols identify each row (e.g. d, D);
# col_var is the quantity that varies within a row and becomes a
# horizontal block of "Mean +/- SD" / "RMSE" columns, one block per
# distinct value of col_var (ascending).
save_wasserstein_table_wide <- function(df, id_col, row_group_cols, col_var,
                                         col_label, caption, filename) {
  long <- df %>%
    group_by(across(all_of(c(row_group_cols, col_var)))) %>%
    summarise(
      Mean = mean(.data[[id_col]], na.rm = TRUE),
      SD   = sd(.data[[id_col]], na.rm = TRUE),
      RMSE = sqrt(mean((.data[[id_col]] - d)^2, na.rm = TRUE)),
      .groups = "drop"
    ) %>%
    mutate(
      MeanSD = sprintf("%.2f $\\pm$ %.2f", Mean, SD),
      RMSE   = sprintf("%.2f", RMSE)
    ) %>%
    select(all_of(row_group_cols), all_of(col_var), MeanSD, RMSE)

  wide <- long %>%
    pivot_wider(names_from = all_of(col_var), values_from = c(MeanSD, RMSE), names_sep = "_")

  col_values <- sort(unique(long[[col_var]]))
  ordered_cols <- as.vector(rbind(paste0("MeanSD_", col_values), paste0("RMSE_", col_values)))
  wide <- wide %>% select(all_of(row_group_cols), all_of(ordered_cols))

  write.csv(wide, file.path(out_dir_root, paste0(filename, ".csv")), row.names = FALSE)

  n_groups <- length(col_values)
  header_top <- c(setNames(rep(1, length(row_group_cols)), rep(" ", length(row_group_cols))),
                   setNames(rep(2, n_groups), paste0(col_label, "=", col_values)))

  tex <- wide %>%
    kable(
      format = "latex", booktabs = TRUE, row.names = FALSE, escape = FALSE,
      col.names = c(row_group_cols, rep(c("Mean $\\pm$ SD", "RMSE"), n_groups)),
      caption = caption
    ) %>%
    add_header_above(header_top, escape = FALSE) %>%
    kable_styling(latex_options = c("hold_position", "scale_down"), font_size = 7)

  cat(as.character(tex), file = file.path(out_dir_root, paste0(filename, ".tex")))
  wide
}

# --- Wasserstein_D_summary (d-sweep, D = d+5) -- long format, nothing to pivot ---
wasserstein_D_table <- save_wasserstein_table(
  normal_res, id_col = "ID_estimate", group_cols = c("d", "D", "N_tot"),
  caption = "Wasserstein: mean $\\pm$ sd and RMSE by intrinsic dimension $d$ (Gaussian, $D = d+5$, $N=5000$).",
  filename = "wasserstein_D_summary_table"
)

# --- Wasserstein_asymptotic_summary (N-sweep, D = d+5) -- wide, N horizontal ---
wasserstein_asymptotic_table <- save_wasserstein_table_wide(
  asym_res, id_col = "ID_estimate", row_group_cols = c("d", "D"), col_var = "N_tot",
  col_label = "N",
  caption = "Wasserstein: mean $\\pm$ sd and RMSE by sample size $N$, for each $d$ (Gaussian, $D = d+5$).",
  filename = "wasserstein_asymptotic_summary_table"
)

# --- Noise (from the existing Wasserstein-vs-noise run, compar_noise2.rds) -- wide, noise level horizontal ---
noise_rds <- file.path(out_dir_root, "compar_noise2.rds")
if (file.exists(noise_rds)) {
  noise_raw <- readRDS(noise_rds)
  wasserstein_noise_table <- save_wasserstein_table_wide(
    noise_raw, id_col = "Wasserstein", row_group_cols = c("d", "D"), col_var = "Noise",
    col_label = "$\\\\sigma_\\\\epsilon$",  # add_header_above() eats one backslash level even with escape=FALSE
    caption = "Wasserstein: mean $\\pm$ sd and RMSE by noise level $\\sigma_\\epsilon$, for each $d$ ($N=5000$).",
    filename = "wasserstein_noise_summary_table"
  )
  message("Noise table written to wasserstein_noise_summary_table.tex/.csv")
} else {
  message("compar_noise2.rds not found -- skipping the noise table.")
}

message("Done. Raw results (.rds) and summaries (.csv) in project root, plots in Images/.")
