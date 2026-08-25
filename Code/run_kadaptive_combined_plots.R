# ================================================================
# Standalone: rigenera tutti i plot k-adaptive (ID-mean e k-mean per
# vary_d/vary_N/vary_noise, le due combinate in riga, le coppie
# impilate, la griglia a 6 pannelli, boxplot e heatmap) a partire dai
# risultati gia' calcolati in Results/k_adaptive_results.rds. Nessun
# nuovo calcolo di stimatori -- stessa logica di ID_K_adaptive.R
# (righe 394-785), estratta qui in forma autosufficiente cosi' gira
# anche a R pulito. Le tabelle LaTeX (kadaptive_table_*.tex) sono in
# run_kadaptive_tables.R, non qui.
# ================================================================
source("Code/ID_plot_style.R")
suppressMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(patchwork); library(scales)
})

k_adaptive_results <- readRDS("Results/k_adaptive_results.rds") %>%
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

# ================================================================
# Coppie impilate per scenario: ID-estimate + k-mean condividono lo
# STESSO asse x (d, N o Noise). Titolo asse x tolto dal pannello sopra
# (ID-estimate), tenuto solo su quello sotto (k-mean); margini stretti
# per ridurre lo spazio tra i due. Legenda: solo quella del pannello
# sotto (plot_layout(guides="collect") non fondeva le due, causa non
# chiara -- piu' robusto nascondere quella sopra).
# ================================================================
tight_top    <- theme(axis.title.x = element_blank(),
                       legend.position = "none",
                       plot.margin = margin(t = 5.5, r = 5.5, b = 2, l = 5.5))
tight_bottom <- theme(plot.margin = margin(t = 2, r = 5.5, b = 5.5, l = 5.5))

combined_d_pair <- ((kstar_d_plot + tight_top) / (kmean_d + tight_bottom)) +
  patchwork::plot_annotation(theme = theme(
    plot.background = element_rect(fill = "transparent", color = NA)
  )) &
  theme(aspect.ratio = NULL)
ggsave("combined_d_pair.png", plot = combined_d_pair, path = "Images", width = 6, height = 9, bg = "transparent")

combined_N_pair <- ((kstar_plot_N + tight_top) / (kmean_N + tight_bottom)) +
  patchwork::plot_annotation(theme = theme(
    plot.background = element_rect(fill = "transparent", color = NA)
  )) &
  theme(aspect.ratio = NULL)
ggsave("combined_N_pair.png", plot = combined_N_pair, path = "Images", width = 6, height = 9, bg = "transparent")

combined_noise_pair <- ((kstar_plot_noise + tight_top) / (kmean_noise + tight_bottom)) +
  patchwork::plot_annotation(theme = theme(
    plot.background = element_rect(fill = "transparent", color = NA)
  )) &
  theme(aspect.ratio = NULL)
ggsave("combined_noise_pair.png", plot = combined_noise_pair, path = "Images", width = 6, height = 9, bg = "transparent")

# ================================================================
# Griglia completa a 6 pannelli: riga sopra = ID-estimate (d, N,
# noise), riga sotto = k-mean (d, N, noise) -- ogni colonna condivide
# l'asse x, titolo x tolto dalla riga sopra (ridondante con quella
# sotto). Stessa cosa per l'asse y per riga: tolta dal pannello
# centrale e destro, tenuta solo su quello piu' a sinistra. Legenda
# unica: visibile solo su kstar_d_plot, poi plot_layout(guides =
# "collect") la sposta a destra di tutta la griglia.
# ================================================================
no_xtitle <- theme(axis.title.x = element_blank())
no_ytitle <- theme(axis.title.y = element_blank())

margin_top <- theme(plot.margin = margin(t = 5.5, r = 5.5, b = 2, l = 5.5))
margin_bot <- theme(plot.margin = margin(t = 2, r = 5.5, b = 5.5, l = 5.5))

p1 <- kstar_d_plot +
  ggtitle(expression(paste("Varying ", italic(d)))) +
  margin_top + no_xtitle +
  guides(color = guide_legend(ncol = 1), linetype = guide_legend(ncol = 1)) +
  theme(
    legend.position   = c(0.28, 0.70),
    legend.title      = element_blank(),
    legend.text       = element_text(size = 12),
    legend.key.height = unit(0.85, "lines"),
    legend.key.width  = unit(1.2, "lines"),
    legend.margin     = margin(t = 3, r = 5, b = 3, l = 5),
    legend.background = element_rect(fill = scales::alpha("white", 0.85), color = "grey80", linewidth = 0.3),
    legend.key        = element_rect(fill = "transparent", color = NA)
  )

p2 <- kstar_plot_N +
  ggtitle(expression(paste("Varying ", italic(N)))) +
  margin_top + no_xtitle + no_ytitle + guides(color = "none", linetype = "none")

p3 <- kstar_plot_noise +
  ggtitle(expression(paste("Varying noise ", sigma[epsilon]))) +
  margin_top + no_xtitle + no_ytitle + guides(color = "none", linetype = "none")
p4 <- kmean_d     + margin_bot + guides(color = "none", linetype = "none")
p5 <- kmean_N     + margin_bot + no_ytitle + guides(color = "none", linetype = "none")
p6 <- kmean_noise + margin_bot + no_ytitle + guides(color = "none", linetype = "none")

plots_6 <- list(p1, p2, p3, p4, p5, p6)
combined_6panel <- patchwork::wrap_plots(plots_6, ncol = 3) +
  patchwork::plot_annotation(theme = theme(
    plot.background = element_rect(fill = "transparent", color = NA)
  )) &
  theme(
    aspect.ratio = NULL,
    axis.text    = element_text(size = 12),
    axis.title   = element_text(size = 16),
    legend.text  = element_text(size = 12),
    plot.title   = element_text(hjust = 0.5, face = "bold", size = 16, margin = margin(b = 6))
  )
ggsave("combined_6panel2.png", plot = combined_6panel, path = "Images", width = 14, height = 9, bg = "transparent")

# ---------------------------------------------------------------
# Boxplot: distribuzione di k_mean_star per stimatore, al variare di d
# ---------------------------------------------------------------
kmean_d_boxplot <- k_adaptive_results %>%
  filter(scenario == "vary_d") %>%
  ggplot(aes(x = factor(d), y = k_mean_star, fill = estimator)) +
  geom_boxplot(alpha = 0.7) +
  scale_fill_manual(values = id_colors, name = NULL) +
  labs(x = "d", y = expression(bar(k)^"*")) +
  theme_bw()
ggsave("kstar_adaptive_boxplot.png", plot = kmean_d_boxplot, path = "Images", width = 15, height = 5)

# ---------------------------------------------------------------
# Heatmap: solo vary_d (l'unico sweep denso -- vary_d x vary_N insieme
# lascerebbe la griglia quasi tutta vuota, sono due sweep separati con
# l'altra variabile fissa)
# ---------------------------------------------------------------
summary_kstar_d_heat <- k_adaptive_results %>%
  filter(scenario == "vary_d") %>%
  group_by(estimator, d) %>%
  summarise(k_mean_star_mean = mean(k_mean_star, na.rm = TRUE), .groups = "drop")

kmean_d_heatmap <- ggplot(summary_kstar_d_heat, aes(x = factor(d), y = estimator, fill = k_mean_star_mean)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = round(k_mean_star_mean, 1)), size = 3.2, color = "white") +
  scale_fill_viridis_c(name = expression(bar(k)^"*")) +
  labs(x = "d", y = NULL) +
  theme_bw() +
  theme(
    panel.grid       = element_blank(),
    plot.background  = element_rect(fill = "transparent", color = NA),
    panel.background = element_rect(fill = "white", color = NA)
  )
ggsave("kmean_d_heatmap.png", plot = kmean_d_heatmap, path = "Images", width = 7, height = 4, bg = "transparent")

message("Salvati in Images/: combined_kstar_compar2.png, combined_kmean_compar2.png, ",
        "combined_d_pair.png, combined_N_pair.png, combined_noise_pair.png, ",
        "combined_6panel2.png, kstar_adaptive_boxplot.png, kmean_d_heatmap.png")
