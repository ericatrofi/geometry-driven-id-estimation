# ================================================================
# Summary tables and plots for the D = d+5 Wasserstein experiments
# (Normal d-sweep + N-sweep asymptotic). The simulations themselves
# now live in ID_Wasserstein.R (formerly ID_def.R), which already
# saves the raw results under the same file names used here
# (Wasserstein_D_raw.rds, Wasserstein_asymptotic_raw.rds) -- this
# script no longer re-simulates (it used to, duplicating ~1h+ of
# compute), it only loads that raw data and produces the specific
# tables/plots below:
#   wasserstein_D_summary_table.csv/.tex
#   wasserstein_asymptotic_summary_table.csv/.tex
#   wasserstein_noise_summary_table.csv/.tex (from compar_noise2.rds)
#   D_offset_normal.png, D_offset_asymptotic.png
# Run ID_Wasserstein.R first if the two raw .rds files don't exist yet.
# ================================================================

library(dplyr)
library(ggplot2)
library(knitr)
library(kableExtra)
library(tidyr)

out_dir_img  <- "Images"
out_dir_root <- "."

raw_D_file    <- file.path(out_dir_root, "Wasserstein_D_raw.rds")
raw_asym_file <- file.path(out_dir_root, "Wasserstein_asymptotic_raw.rds")
if (!file.exists(raw_D_file) || !file.exists(raw_asym_file)) {
  stop("Wasserstein_D_raw.rds / Wasserstein_asymptotic_raw.rds not found -- ",
       "run ID_Wasserstein.R first, it generates both.")
}
normal_res <- readRDS(raw_D_file)
asym_res   <- readRDS(raw_asym_file)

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
normal_summary <- summarise_ID(normal_res)
asym_summary   <- summarise_ID(asym_res)
write.csv(normal_summary, file.path(out_dir_root, "Wasserstein_D_summary.csv"), row.names = FALSE)
write.csv(asym_summary, file.path(out_dir_root, "Wasserstein_asymptotic_summary.csv"), row.names = FALSE)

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

message("Done. Summaries (.csv/.tex) in project root, plots in Images/.")
