# ================================================================
# LaTeX tables for the k-adaptive experiment (vary_d, vary_N,
# vary_noise), from Results/k_adaptive_results.rds. No new computation.
# Rows = parameter value, columns = estimator (2 sub-columns each:
# ID estimate +- sd, and mean k found) -- same scheme as
# compar_extra_table.tex / swissroll_N_table.tex / torus_d_table.tex,
# for consistency with the other tables in the thesis. Extracted from
# ID_K_adaptive.R (lines 787-857); the plots (ID_K_adaptive.R lines
# 394-785) are in run_kadaptive_combined_plots.R instead.
# ================================================================
suppressMessages({
  library(dplyr)
  library(tidyr)
  library(knitr)
  library(kableExtra)
})

k_adaptive_results <- readRDS("Results/k_adaptive_results.rds") %>%
  mutate(estimator = recode(estimator, "local FCI" = "FCI (local)"))

make_kadaptive_table <- function(data, scenario_name, param_col, param_label,
                                  digits_param = 0, filename, caption, label) {

  est_order <- c("ABID", "RABID", "ABIDE", "FCI (local)")

  tab_long <- data %>%
    filter(scenario == scenario_name) %>%
    mutate(estimator = factor(estimator, levels = est_order),
           param = .data[[param_col]]) %>%
    group_by(param, estimator) %>%
    summarise(
      id_mean = mean(id_star, na.rm = TRUE),
      id_sd   = sd(id_star, na.rm = TRUE),
      k_mean  = mean(k_mean_star, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(
      `ID` = sprintf("%.2f $\\pm$ %.2f", id_mean, id_sd),
      `k`  = sprintf("%.1f", k_mean)
    )

  tab_wide <- tab_long %>%
    select(param, estimator, `ID`, `k`) %>%
    pivot_wider(names_from = estimator, values_from = c(`ID`, `k`), names_vary = "slowest")

  col_order <- c("param", as.vector(rbind(paste0("ID_", est_order), paste0("k_", est_order))))
  tab_wide <- tab_wide[, col_order]
  tab_wide$param <- sprintf(paste0("%.", digits_param, "f"), tab_wide$param)

  tex_tab <- tab_wide %>%
    kable(
      format = "latex", booktabs = TRUE, row.names = FALSE, escape = FALSE,
      col.names = c(param_label, rep(c("ID", "$\\bar{k}^*$"), length(est_order))),
      caption = caption, label = label
    ) %>%
    add_header_above(setNames(c(1, rep(2, length(est_order))), c(" ", est_order))) %>%
    kable_styling(latex_options = c("hold_position", "scale_down"), font_size = 8)

  writeLines(as.character(tex_tab), filename)
  write.csv(tab_wide, sub("\\.tex$", ".csv", filename), row.names = FALSE)
  invisible(tab_wide)
}

make_kadaptive_table(k_adaptive_results, "vary_d", "d", "d", digits_param = 0,
                      filename = "kadaptive_table_d.tex",
                      caption = "Adaptive-$k$: ID estimate and mean $k^*$ found, as a function of $d$.",
                      label = "kadaptive_d")

make_kadaptive_table(k_adaptive_results, "vary_N", "N_tot", "N", digits_param = 0,
                      filename = "kadaptive_table_N.tex",
                      caption = "Adaptive-$k$: ID estimate and mean $k^*$ found, as a function of $N$.",
                      label = "kadaptive_N")

make_kadaptive_table(k_adaptive_results, "vary_noise", "Noise", "Noise", digits_param = 4,
                      filename = "kadaptive_table_noise.tex",
                      caption = "Adaptive-$k$: ID estimate and mean $k^*$ found, as a function of noise variance.",
                      label = "kadaptive_noise")

message("Salvate: kadaptive_table_d.tex/.csv, kadaptive_table_N.tex/.csv, kadaptive_table_noise.tex/.csv")
