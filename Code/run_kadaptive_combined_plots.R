# ================================================================
# Standalone: rigenera SOLO le due figure combinate (ID-mean in fila
# e k-mean in fila, per vary_d/vary_N/vary_noise) per l'esperimento
# k-adaptive, a partire dai risultati gia' calcolati in
# Code/k_adaptive_results.rds. Nessun nuovo calcolo di stimatori --
# stessa logica di ID_K_adaptive.R (righe 394-631), estratta qui in
# forma autosufficiente cosi' gira anche a R pulito.
# ================================================================
source("Code/ID_plot_style.R")
suppressMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(patchwork); library(scales)
})

k_adaptive_results <- readRDS("Code/k_adaptive_results.rds") %>%
  mutate(estimator = recode(estimator, "local FCI" = "FCI (local)"))
n_sim <- length(unique(k_adaptive_results$sim))

est_order <- c("ABID", "RABID", "ABIDE", "FCI (local)")
est_labels <- c("ABID" = "ABID", "RABID" = "RABID", "ABIDE" = "ABIDE",
                 "FCI (local)" = "FCI (local)", "Ground Truth" = "True d")

d_values <- c(3, 6, 10, 20, 30, 60)
N_tot_values <- c(500, 1000, 2000, 3000, 5000)
sigma_noise <- 10^(-(seq(4, 1, -1)))

# ---------------------------------------------------------------
# vary_d
# ---------------------------------------------------------------
summary_kstar_d <- k_adaptive_results %>%
  filter(scenario == "vary_d") %>%
  mutate(estimator = factor(estimator, levels = est_order)) %>%
  group_by(estimator, d) %>%
  summarise(
    id_star_mean = mean(id_star, na.rm = TRUE),
    id_star_sd = sd(id_star, na.rm = TRUE),
    k_mean_star_mean = as.integer(mean(k_mean_star, na.rm = TRUE)),
    k_mean_star_sd = sd(k_mean_star, na.rm = TRUE),
    .groups = "drop"
  )

kstar_d_plot <- ggplot(summary_kstar_d, aes(x = d, y = id_star_mean, color = estimator, linetype = estimator)) +
  geom_line(linewidth = 0.6) +
  geom_point(size = 1) +
  geom_errorbar(
    aes(ymin = id_star_mean - 1.96 * id_star_sd / sqrt(n_sim),
        ymax = id_star_mean + 1.96 * id_star_sd / sqrt(n_sim)),
    width = 1, linewidth = 0.2
  ) +
  geom_line(aes(y = d, color = "Ground Truth", linetype = "Ground Truth"), linewidth = 0.6) +
  labs(x = "d", y = expression(paste("Mean ", hat(d))), color = NULL, linetype = NULL) +
  id_scale_color(breaks = names(est_labels), labels = est_labels) +
  id_scale_linetype(breaks = names(est_labels), labels = est_labels) +
  scale_x_continuous(breaks = d_values, labels = d_values) +
  scale_y_continuous(breaks = d_values, labels = d_values) +
  theme_bw() +
  theme(
    aspect.ratio      = 1,
    legend.position   = "bottom",
    plot.background   = element_rect(fill = "transparent", color = NA),
    panel.background  = element_rect(fill = "white", color = NA),
    legend.background = element_rect(fill = "transparent", color = NA),
    legend.key        = element_rect(fill = "transparent", color = NA)
  )

# ---------------------------------------------------------------
# vary_N
# ---------------------------------------------------------------
summary_kstar_N <- k_adaptive_results %>%
  filter(scenario == "vary_N") %>%
  mutate(estimator = factor(estimator, levels = est_order)) %>%
  group_by(estimator, N_tot) %>%
  summarise(
    id_star_mean = mean(id_star, na.rm = TRUE),
    id_star_sd = sd(id_star, na.rm = TRUE),
    k_mean_star_mean = as.integer(mean(k_mean_star, na.rm = TRUE)),
    k_mean_star_sd = sd(k_mean_star, na.rm = TRUE),
    .groups = "drop"
  )

d <- 5  # d fisso per vary_N e vary_noise (riga di riferimento ground truth)

kstar_plot_N <- ggplot(
  summary_kstar_N,
  aes(x = N_tot, y = id_star_mean, color = estimator, linetype = estimator)
) +
  geom_line(linewidth = 0.6) +
  geom_point(size = 1, show.legend = FALSE) +
  geom_errorbar(
    aes(ymin = id_star_mean - 1.96 * id_star_sd / sqrt(n_sim),
        ymax = id_star_mean + 1.96 * id_star_sd / sqrt(n_sim)),
    width = 0.03, linewidth = 0.2, show.legend = FALSE
  ) +
  geom_line(aes(y = d, color = "Ground Truth", linetype = "Ground Truth"), linewidth = 0.6) +
  labs(x = "N", y = expression(paste("Mean ", hat(d)))) +
  id_scale_color(name = NULL, breaks = names(est_labels), labels = est_labels) +
  id_scale_linetype(name = NULL, breaks = names(est_labels), labels = est_labels) +
  scale_x_log10(breaks = N_tot_values, labels = N_tot_values) +
  theme_bw() +
  theme(
    aspect.ratio      = 1,
    legend.position   = "bottom",
    plot.background   = element_rect(fill = "transparent", color = NA),
    panel.background  = element_rect(fill = "white", color = NA),
    legend.background = element_rect(fill = "transparent", color = NA),
    legend.key        = element_rect(fill = "transparent", color = NA)
  )

# ---------------------------------------------------------------
# vary_noise
# ---------------------------------------------------------------
k_adap_noise_results_summary <- k_adaptive_results %>%
  filter(scenario == "vary_noise") %>%
  mutate(estimator = factor(estimator, levels = est_order)) %>%
  group_by(estimator, Noise) %>%
  summarise(
    id_star_mean = mean(id_star, na.rm = TRUE),
    id_star_sd = sd(id_star, na.rm = TRUE),
    k_mean_star_mean = as.integer(mean(k_mean_star, na.rm = TRUE)),
    k_mean_star_sd = sd(k_mean_star, na.rm = TRUE),
    .groups = "drop"
  )

kstar_plot_noise <- ggplot(
  k_adap_noise_results_summary,
  aes(x = Noise, y = id_star_mean, color = estimator, linetype = estimator)
) +
  geom_line(linewidth = 0.6) +
  geom_point(size = 1, show.legend = FALSE) +
  geom_errorbar(
    aes(ymin = id_star_mean - 1.96 * id_star_sd / sqrt(n_sim),
        ymax = id_star_mean + 1.96 * id_star_sd / sqrt(n_sim)),
    width = 0.1, linewidth = 0.2, show.legend = FALSE
  ) +
  geom_line(aes(y = d, color = "Ground Truth", linetype = "Ground Truth"), linewidth = 0.6) +
  labs(x = expression(sigma[epsilon]), y = expression(paste("Mean ", hat(d)))) +
  scale_x_log10(
    breaks = sigma_noise,
    labels = scales::trans_format("log10", scales::math_format(10^.x))
  ) +
  scale_y_continuous(breaks = c(4, 5, 6, 8, 10, 12, 14), labels = c(4, 5, 6, 8, 10, 12, 14)) +
  id_scale_color(name = NULL, breaks = names(est_labels), labels = est_labels) +
  id_scale_linetype(name = NULL, breaks = names(est_labels), labels = est_labels) +
  theme_bw() +
  theme(
    aspect.ratio      = 1,
    legend.position   = "bottom",
    plot.background   = element_rect(fill = "transparent", color = NA),
    panel.background  = element_rect(fill = "white", color = NA),
    legend.background = element_rect(fill = "transparent", color = NA),
    legend.key        = element_rect(fill = "transparent", color = NA)
  )

# ---------------------------------------------------------------
# Combinata 1: ID-mean in fila (d, N, noise), legenda unica
# ---------------------------------------------------------------
combined_kstar_plot <- (kstar_d_plot + kstar_plot_N + kstar_plot_noise) +
  patchwork::plot_layout(guides = "collect") +
  patchwork::plot_annotation(theme = theme(
    plot.background = element_rect(fill = "transparent", color = NA)
  )) &
  theme(legend.position = "right")
ggsave("combined_kstar_compar2.png", plot = combined_kstar_plot, path = "Images", width = 15, height = 5, bg = "transparent")

# ---------------------------------------------------------------
# 3 plot k-mean (d, N, noise)
# ---------------------------------------------------------------
kmean_d <- ggplot(summary_kstar_d, aes(x = d, y = k_mean_star_mean, color = estimator)) +
  geom_line(linewidth = 0.6) +
  geom_point(size = 1.5) +
  geom_errorbar(aes(ymin = k_mean_star_mean - k_mean_star_sd, ymax = k_mean_star_mean + k_mean_star_sd),
                width = 0.5, linewidth = 0.6) +
  labs(x = "d", y = expression(bar(k*"*")), color = NULL) +
  id_scale_color(name = NULL, labels = est_labels) +
  scale_x_continuous(breaks = d_values, labels = d_values) +
  scale_y_continuous(breaks = c(5, seq(10, 300, by = 15))) +
  theme_bw() +
  theme(aspect.ratio = 1) +
  theme(
    plot.background   = element_rect(fill = "transparent", color = NA),
    panel.background  = element_rect(fill = "white", color = NA),
    legend.background = element_rect(fill = "transparent", color = NA),
    legend.key        = element_rect(fill = "transparent", color = NA)
  )

kmean_N <- ggplot(summary_kstar_N, aes(x = N_tot, y = k_mean_star_mean, color = estimator)) +
  geom_line(linewidth = 0.6) +
  geom_point(size = 1.5) +
  geom_errorbar(aes(ymin = k_mean_star_mean - k_mean_star_sd, ymax = k_mean_star_mean + k_mean_star_sd),
                width = 0.03, linewidth = 0.6) +
  labs(x = "N", y = expression(bar(k*"*")), color = NULL) +
  id_scale_color(name = NULL, labels = est_labels) +
  scale_x_log10(breaks = N_tot_values, labels = N_tot_values) +
  theme_bw() +
  theme(aspect.ratio = 1, legend.position = "none") +
  theme(
    plot.background   = element_rect(fill = "transparent", color = NA),
    panel.background  = element_rect(fill = "white", color = NA),
    legend.background = element_rect(fill = "transparent", color = NA),
    legend.key        = element_rect(fill = "transparent", color = NA)
  )

kmean_noise <- ggplot(k_adap_noise_results_summary, aes(x = Noise, y = k_mean_star_mean, color = estimator)) +
  geom_line(linewidth = 0.6) +
  geom_point(size = 1.5) +
  geom_errorbar(aes(ymin = k_mean_star_mean - k_mean_star_sd, ymax = k_mean_star_mean + k_mean_star_sd),
                width = 0.05, linewidth = 0.6) +
  labs(x = expression(sigma[epsilon]), y = expression(bar(k*"*")), color = NULL) +
  id_scale_color(name = NULL, labels = est_labels) +
  scale_x_log10(
    breaks = sigma_noise,
    labels = scales::trans_format("log10", scales::math_format(10^.x))
  ) +
  theme_bw() +
  theme(aspect.ratio = 1, legend.position = "none") +
  theme(
    plot.background   = element_rect(fill = "transparent", color = NA),
    panel.background  = element_rect(fill = "white", color = NA),
    legend.background = element_rect(fill = "transparent", color = NA),
    legend.key        = element_rect(fill = "transparent", color = NA)
  )

# ---------------------------------------------------------------
# Combinata 2: k-mean in fila (d, N, noise)
# ---------------------------------------------------------------
combined_kmean_plot <- (kmean_d + kmean_N + kmean_noise) +
  patchwork::plot_layout(guides = "collect") +
  patchwork::plot_annotation(theme = theme(
    plot.background = element_rect(fill = "transparent", color = NA)
  )) &
  theme(legend.position = "right")
ggsave("combined_kmean_compar2.png", plot = combined_kmean_plot, path = "Images", width = 15, height = 5, bg = "transparent")

message("Salvati: Images/combined_kstar_compar2.png, Images/combined_kmean_compar2.png")
