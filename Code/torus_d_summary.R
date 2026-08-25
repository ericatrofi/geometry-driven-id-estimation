# ================================================================
# Summary, plot and tex table for the Torus-vs-increasing-d experiment
# (Code/run_torus_d.R -> torus_d_results.rds). No new computation:
# just a summary of results already produced. Twin of
# swissroll_N_summary.R, but here the true d changes along the x-axis,
# so the reference is y = x (not a constant like for SwissRoll).
#
# results_file is an argument so it can point either to the test file
# (small n_sim, torus_d_test_results.rds) or the final one
# (torus_d_results.rds) without duplicating the script.
# ================================================================
source("Code/ID_plot_style.R")
suppressMessages({
  library(dplyr); library(tidyr); library(ggplot2)
  library(knitr); library(kableExtra)
})


summarise_torus_d <- function(results_file = "torus_d_results.rds") {
  res <- readRDS(results_file)

  res_long <- res %>%
    select(d, sim, Wasserstein, Wasserstein_geo, ABID, RABID, ABIDE, FCI_global, FCI_local) %>%
    pivot_longer(-c(d, sim), names_to = "estimator", values_to = "value") %>%
    mutate(estimator = recode(estimator,
                               "Wasserstein_geo" = "Wasserstein (geodesic)",
                               "FCI_global"       = "FCI (global)",
                               "FCI_local"        = "FCI (local)"))

  n_sim <- length(unique(res$sim))

  summary_df <- res_long %>%
    group_by(d, estimator) %>%
    summarise(
      Mean = mean(value, na.rm = TRUE),
      SD   = sd(value, na.rm = TRUE),
      RMSE = sqrt(mean((value - d)^2, na.rm = TRUE)),
      n_valid = sum(!is.na(value)),
      .groups = "drop"
    )

  list(res = res, summary = summary_df, n_sim = n_sim)
}


plot_torus_d <- function(summary_df, n_sim, context = "thesis") {
  est_order <- c("Wasserstein", "Wasserstein (geodesic)", "ABID", "RABID",
                  "ABIDE", "FCI (global)", "FCI (local)")
  summary_df <- summary_df %>%
    mutate(estimator = factor(estimator, levels = est_order),
           ci_lo = Mean - 1.96 * SD / sqrt(n_sim),
           ci_hi = Mean + 1.96 * SD / sqrt(n_sim))
  sz <- id_sizes(context)

  ggplot(summary_df, aes(x = d, y = Mean, color = estimator, linetype = estimator)) +
    geom_abline(slope = 1, intercept = 0, color = id_ref_color, linetype = "dashed", linewidth = sz$ref_line) +
    geom_errorbar(aes(ymin = ci_lo, ymax = ci_hi), width = 1.5, linewidth = sz$errorbar,
                  alpha = 0.6, show.legend = FALSE) +
    geom_line(linewidth = sz$line) +
    geom_point(size = sz$point) +
    id_scale_color(name = NULL) +
    id_scale_linetype(name = NULL) +
    scale_x_continuous(breaks = sort(unique(summary_df$d))) +
    labs(x = "d", y = "ID Estimated") +
    theme_id(context) +
    theme(aspect.ratio = NULL) +
    theme(
      plot.background   = element_rect(fill = "transparent", color = NA),
      panel.background  = element_rect(fill = "white", color = NA),
      legend.background = element_rect(fill = "transparent", color = NA),
      legend.key        = element_rect(fill = "transparent", color = NA)
    )
}

make_torus_d_table <- function(summary_df, filename = "torus_d_table.tex") {
  est_order <- c("Wasserstein", "Wasserstein (geodesic)", "ABID", "RABID",
                  "ABIDE", "FCI (global)", "FCI (local)")

  table_wide <- summary_df %>%
    mutate(estimator = as.character(estimator)) %>%
    select(d, estimator, Mean, RMSE) %>%
    pivot_wider(names_from = estimator, values_from = c(Mean, RMSE), names_vary = "slowest") %>%
    mutate(across(where(is.numeric), ~ round(.x, 2)))

  mean_cols <- paste0("Mean_", est_order)
  rmse_cols <- paste0("RMSE_", est_order)
  col_order <- c("d", as.vector(rbind(mean_cols, rmse_cols)))
  table_wide <- table_wide[, col_order]

  tex_tab <- table_wide %>%
    kable(
      format = "latex", booktabs = TRUE, row.names = FALSE,
      col.names = c("d", rep(c("Mean", "RMSE"), length(est_order))),
      caption = "Torus: ID estimates and RMSE as a function of the true dimension $d$, for all 7 estimators."
    ) %>%
    add_header_above(setNames(c(1, rep(2, length(est_order))), c(" ", est_order))) %>%
    kable_styling(latex_options = c("hold_position", "scale_down"), font_size = 7)

  cat(as.character(tex_tab), file = filename)
  invisible(table_wide)
}

# ---------------------------------------------------------------
# Usage: first on the test file (n_sim=5) to get a feel for it, then
# on the final file once the full run (n_sim=20) is ready.
# ---------------------------------------------------------------
if (sys.nframe() == 0) {
  results_file <- if (file.exists("torus_d_test_results.rds")) "torus_d_test_results.rds" else "torus_d_results.rds"
  out <- summarise_torus_d(results_file)
  print(out$summary, n = 100)

  p <- plot_torus_d(out$summary, out$n_sim)
  print(p)
  ggsave("Images/torus_d_plot.png", plot = p, width = 10, height = 6, bg = "transparent")

  make_torus_d_table(out$summary, "torus_d_table.tex")
  write.csv(out$summary, "torus_d_summary.csv", row.names = FALSE)
  message("Saved: Images/torus_d_plot.png, torus_d_summary.csv, torus_d_table.tex (from ", results_file, ")")
}

# ================================================================
# Torus vs Hypersphere comparison as d varies (the "curved and
# nonlinear" section): two side-by-side panels, same 7 estimators/
# colors/linetypes (id_colors/id_linetypes), single shared legend.
# d<=60 on both -- compar_extra_hypersphere.rds now also has d=60
# (generated in ID_Comparison.R's Hypersphere-completion section,
# same scheme as the d=60 extension in run_torus_d.R for the Torus).
#
# Hypersphere has a single ABIDE column ("ABIDE_id" instead of "ABIDE")
# and a few extra columns (ABIDE_id_err/k_star, FCI_x0/rmse) absent
# from the Torus file -- selected/renamed here for a common schema.
# ================================================================
summarise_hypersphere_d <- function(results_file = "compar_extra_hypersphere.rds", d_max = 60) {
  res <- readRDS(results_file) %>%
    filter(d <= d_max) %>%
    rename(ABIDE = ABIDE_id) %>%
    select(d, sim, Wasserstein, Wasserstein_geo, ABID, RABID, ABIDE, FCI_global, FCI_local)

  res_long <- res %>%
    pivot_longer(-c(d, sim), names_to = "estimator", values_to = "value") %>%
    mutate(estimator = recode(estimator,
                               "Wasserstein_geo" = "Wasserstein (geodesic)",
                               "FCI_global"       = "FCI (global)",
                               "FCI_local"        = "FCI (local)"))

  n_sim <- length(unique(res$sim))

  summary_df <- res_long %>%
    group_by(d, estimator) %>%
    summarise(
      Mean = mean(value, na.rm = TRUE),
      SD   = sd(value, na.rm = TRUE),
      RMSE = sqrt(mean((value - d)^2, na.rm = TRUE)),
      n_valid = sum(!is.na(value)),
      .groups = "drop"
    )

  list(res = res, summary = summary_df, n_sim = n_sim)
}

plot_torus_hypersphere <- function(torus_summary, torus_n_sim, hyper_summary, hyper_n_sim,
                                    context = "thesis", d_max = 60) {
  est_order <- c("Wasserstein", "Wasserstein (geodesic)", "ABID", "RABID",
                  "ABIDE", "FCI (global)", "FCI (local)")
  sz <- id_sizes(context)

  prep <- function(summary_df, n_sim) {
    summary_df %>%
      filter(d <= d_max) %>%
      mutate(estimator = factor(estimator, levels = est_order),
             ci_lo = Mean - 1.96 * SD / sqrt(n_sim),
             ci_hi = Mean + 1.96 * SD / sqrt(n_sim))
  }
  torus_summary <- prep(torus_summary, torus_n_sim)
  hyper_summary <- prep(hyper_summary, hyper_n_sim)
  d_breaks <- sort(unique(torus_summary$d))

  one_panel <- function(summary_df, title) {
    ggplot(summary_df, aes(x = d, y = Mean, color = estimator, linetype = estimator)) +
      geom_line(aes(y = d, color = "Ground Truth", linetype = "Ground Truth"), linewidth = sz$ref_line) +
      geom_errorbar(aes(ymin = ci_lo, ymax = ci_hi), width = 1, linewidth = sz$errorbar,
                    alpha = 0.6, show.legend = FALSE) +
      geom_line(linewidth = sz$line) +
      geom_point(size = sz$point) +
      id_scale_color(name = NULL) +
      id_scale_linetype(name = NULL) +
      scale_x_continuous(breaks = d_breaks) +
      labs(x = "d", y = "ID Estimated", title = title) +
      theme_id(context) +
      theme(aspect.ratio = NULL, plot.title = element_text(hjust = 0.5))
  }

  p_torus <- one_panel(torus_summary, "Torus")
  p_hyper <- one_panel(hyper_summary, "Hypersphere")

  combined <- (p_hyper + p_torus) +
    patchwork::plot_layout(guides = "collect") &
    theme(
      legend.position    = "bottom",
      plot.background    = element_rect(fill = "transparent", color = NA),
      panel.background   = element_rect(fill = "white", color = NA),
      legend.background  = element_rect(fill = "transparent", color = NA),
      legend.key         = element_rect(fill = "transparent", color = NA)
    )
  combined
}

if (sys.nframe() == 0) {
  library(patchwork)
  out_torus <- summarise_torus_d("torus_d_results.rds")
  out_hyper <- summarise_hypersphere_d("compar_extra_hypersphere.rds")

  p_th <- plot_torus_hypersphere(out_torus$summary, out_torus$n_sim,
                                  out_hyper$summary, out_hyper$n_sim)
  print(p_th)
  ggsave("Images/torus_hypersphere_d_plot.png", plot = p_th, width = 12, height = 6, bg = "transparent")
  message("Saved: Images/torus_hypersphere_d_plot.png")
}

# ================================================================
# Combined Torus + Hypersphere LaTeX table, all 7 estimators
# (Mean/RMSE per estimator, rows = type x d), same style as
# compar_extra_table in ID_Comparison.R. Reuses summarise_torus_d and
# summarise_hypersphere_d already defined above. d<=60 on both (full
# range now available for Hypersphere).
# ================================================================
est_order <- c("Wasserstein", "Wasserstein (geodesic)", "ABID", "RABID",
                "ABIDE", "FCI (global)", "FCI (local)")

torus_summary <- summarise_torus_d("torus_d_results.rds")$summary %>% mutate(type = "Torus")
hyper_summary <- summarise_hypersphere_d("compar_extra_hypersphere.rds", d_max = 60)$summary %>% mutate(type = "Hypersphere")

combined_summary <- bind_rows(torus_summary, hyper_summary) %>%
  filter(d <= 60)

table_wide <- combined_summary %>%
  mutate(estimator = as.character(estimator)) %>%
  select(type, d, estimator, Mean, RMSE) %>%
  pivot_wider(names_from = estimator, values_from = c(Mean, RMSE), names_vary = "slowest") %>%
  arrange(type, d) %>%
  mutate(across(where(is.numeric), ~ round(.x, 2)))

mean_cols <- paste0("Mean_", est_order)
rmse_cols <- paste0("RMSE_", est_order)
col_order <- c("type", "d", as.vector(rbind(mean_cols, rmse_cols)))
table_wide <- table_wide[, col_order]

tex_tab_combined <- table_wide %>%
  kable(
    format = "latex", booktabs = TRUE, row.names = FALSE,
    col.names = c("Type", "d", rep(c("Mean", "RMSE"), length(est_order))),
    caption = "Comparison of all 7 ID estimators on Torus and Hypersphere data as a function of the true dimension $d$."
  ) %>%
  add_header_above(setNames(c(2, rep(2, length(est_order))), c(" ", est_order))) %>%
  kable_styling(latex_options = c("hold_position", "scale_down"), font_size = 6)

cat(as.character(tex_tab_combined), file = "torus_hypersphere_table.tex")
message("Saved: torus_hypersphere_table.tex")

# ================================================================
# Outlier inspection: all raw (sim-by-sim) global and local FCI values
# from torus_d_results.rds, with an outlier flag per group (d,
# estimator) via robust z-score (median/MAD instead of mean/sd, less
# sensitive to the outliers themselves). Separate steps, not wrapped
# in a function, so they can be run/skipped individually (e.g. just
# the table, without redoing the plot).
# ================================================================
z_thresh <- 3
res <- readRDS("torus_d_results.rds")

fci_long <- res %>%
  select(d, sim, FCI_global, FCI_local) %>%
  pivot_longer(c(FCI_global, FCI_local), names_to = "estimator", values_to = "value") %>%
  group_by(d, estimator) %>%
  mutate(
    med = median(value, na.rm = TRUE),
    mad = mad(value, na.rm = TRUE),
    z   = (value - med) / mad,
    outlier = !is.na(z) & abs(z) > z_thresh
  ) %>%
  ungroup()

# outlier table, sorted by decreasing |z|
outliers <- fci_long %>% filter(outlier) %>% arrange(desc(abs(z)))
message(sprintf("Outliers found (|z|>%.1f): %d out of %d observations", z_thresh, nrow(outliers), nrow(fci_long)))
print(outliers %>% select(d, sim, estimator, value, med, mad, z), n = 100)

# save all raw values with the flag (to inspect in Excel/View)
write.csv(fci_long, "torus_fci_raw_with_outlier_flag.csv", row.names = FALSE)