# ================================================================
# Summary, plot and tex table for the SwissRoll-vs-increasing-N
# experiment (Code/run_swissroll_N.R -> swissroll_N_results.rds).
# No new computation: just a summary of results already produced.
# ================================================================
source("Code/ID_plot_style.R")
suppressMessages({
  library(dplyr); library(tidyr); library(ggplot2)
  library(knitr); library(kableExtra)
})

res <- readRDS("swissroll_N_results.rds")
true_d <- 2  # SwissRoll
res <- readRDS("swissroll_N_results.rds")
res_long <- res %>%
  select(N_tot, sim, Wasserstein, Wasserstein_geo, ABID, RABID, ABIDE, FCI_global, FCI_local) %>%
  pivot_longer(-c(N_tot, sim), names_to = "estimator", values_to = "value") %>%
  mutate(estimator = recode(estimator,
                             "Wasserstein_geo" = "Wasserstein (geodesic)",
                             "FCI_global"       = "FCI (global)",
                             "FCI_local"        = "FCI (local)"))

n_sim <- length(unique(res$sim))

summary_df <- res_long %>%
  group_by(N_tot, estimator) %>%
  summarise(
    Mean = mean(value, na.rm = TRUE),
    SD   = sd(value, na.rm = TRUE),
    RMSE = sqrt(mean((value - true_d)^2, na.rm = TRUE)),
    .groups = "drop"
  )

write.csv(summary_df, "swissroll_N_summary.csv", row.names = FALSE)

# ---------------------------------------------------------------
# Plot: estimated ID vs N (log axis, N spans >1 order of magnitude and
# the story is multiplicative convergence as N grows). No ribbon --
# with 7 estimators the bands overlap into an unreadable mess of
# colors; classic vertical errorbars instead, same style already used
# elsewhere (e.g. ID_sensitivity_k_lambda.R).
# ---------------------------------------------------------------
est_order <- c("Wasserstein", "Wasserstein (geodesic)", "ABID", "RABID",
                 "FCI (global)", "FCI (local)", "ABIDE")
summary_df <- summary_df %>%
  mutate(estimator = factor(estimator, levels = est_order),
         ci_lo = Mean - 1.96 * SD / sqrt(n_sim),
         ci_hi = Mean + 1.96 * SD / sqrt(n_sim))

sz <- id_sizes("thesis")

p_swissroll_N <- ggplot(summary_df, aes(x = N_tot, y = Mean, color = estimator, linetype = estimator)) +
  geom_hline(yintercept = true_d, color = id_ref_color, linetype = "dashed", linewidth = sz$ref_line) +
  geom_errorbar(aes(ymin = ci_lo, ymax = ci_hi), width = 0.03, linewidth = sz$errorbar,
                alpha = 0.6, show.legend = FALSE) +
  geom_line(linewidth = sz$line) +
  geom_point(size = sz$point) +
  id_scale_color(name = NULL) +
  id_scale_linetype(name = NULL) +
  scale_x_log10(breaks = sort(unique(summary_df$N_tot))) +
  labs(x = "N", y = "ID Estimated") +
  theme_id("thesis") +
  theme(aspect.ratio = NULL) +
  theme(
    plot.background   = element_rect(fill = "transparent", color = NA),
    panel.background  = element_rect(fill = "white", color = NA),
    legend.background = element_rect(fill = "transparent", color = NA),
    legend.key        = element_rect(fill = "transparent", color = NA)
  )

print(p_swissroll_N)
ggsave("swissroll_N_plot.png", plot = p_swissroll_N, path = "Images", width = 10, height = 6, bg = "transparent")

# ---------------------------------------------------------------
# Tex table: Mean + RMSE per estimator, rows = N
# ---------------------------------------------------------------
table_wide <- summary_df %>%
  mutate(estimator = as.character(estimator)) %>%
  select(N_tot, estimator, Mean, RMSE) %>%
  pivot_wider(names_from = estimator, values_from = c(Mean, RMSE), names_vary = "slowest") %>%
  mutate(across(where(is.numeric), ~ round(.x, 2)))

# explicitly reorder columns by estimator order
mean_cols <- paste0("Mean_", est_order)
rmse_cols <- paste0("RMSE_", est_order)
col_order <- c("N_tot", as.vector(rbind(mean_cols, rmse_cols)))
table_wide <- table_wide[, col_order]

tex_tab <- table_wide %>%
  kable(
    format = "latex", booktabs = TRUE, row.names = FALSE,
    col.names = c("N", rep(c("Mean", "RMSE"), length(est_order))),
    caption = "SwissRoll ($d=2$): ID estimates and RMSE as a function of sample size $N$, for all 7 estimators."
  ) %>%
  add_header_above(setNames(c(1, rep(2, length(est_order))), c(" ", est_order))) %>%
  kable_styling(latex_options = c("hold_position", "scale_down"), font_size = 7)

cat(as.character(tex_tab), file = "swissroll_N_table.tex")
message("Saved: Images/swissroll_N_plot.png, swissroll_N_summary.csv, swissroll_N_table.tex")
