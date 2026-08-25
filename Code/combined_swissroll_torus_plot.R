# ================================================================
# Plot combinato per il poster: SwissRoll-vs-N + Torus-vs-d affiancati
# (patchwork), legenda condivisa (identica: stessi 7 stimatori, stessi
# colori/linetype in id_colors/id_linetypes) e label y ("ID Estimated")
# collassata una sola volta invece che ripetuta due volte -- gli assi x
# restano separati (N per swissroll, d per torus, non sono la stessa
# grandezza). Nessun nuovo calcolo: solo ricombinazione dei risultati
# gia' pronti (swissroll_N_results.rds, torus_d_results.rds).
# ================================================================
source("Code/ID_plot_style.R")
suppressMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(patchwork)
})

est_order <- c("Wasserstein", "Wasserstein (geodesic)", "ABIDE", "FCI (global)", "FCI (local)", "ABID", "RABID" )
sz <- id_sizes("thesis")

# etichette accorciate SOLO per questo plot combinato (non tocca
# id_colors/id_linetypes condivisi in ID_plot_style.R) -- riduce lo
# spazio occupato dalla legenda
est_labels <- c("Wasserstein" = "Wass", "Wasserstein (geodesic)" = "Wass (geo)",
                 "ABID" = "ABID", "RABID" = "RABID", "ABIDE" = "ABIDE",
                 "FCI (global)" = "FCI (global)", "FCI (local)" = "FCI (local)", "Ground Truth" = "True d")

# ---------------------------------------------------------------
# SwissRoll vs N
# ---------------------------------------------------------------
res_sw <- readRDS("swissroll_N_results.rds")
true_d_sw <- 2
n_sim_sw <- length(unique(res_sw$sim))

summary_sw <- res_sw %>%
  select(N_tot, sim, Wasserstein, Wasserstein_geo, ABID, RABID, ABIDE, FCI_global, FCI_local) %>%
  pivot_longer(-c(N_tot, sim), names_to = "estimator", values_to = "value") %>%
  mutate(estimator = recode(estimator, "Wasserstein_geo" = "Wasserstein (geodesic)",
                             "FCI_global" = "FCI (global)", "FCI_local" = "FCI (local)")) %>%
  group_by(N_tot, estimator) %>%
  summarise(Mean = mean(value, na.rm = TRUE), SD = sd(value, na.rm = TRUE), .groups = "drop") %>%
  mutate(estimator = factor(estimator, levels = est_order),
         ci_lo = Mean - 1.96 * SD / sqrt(n_sim_sw), ci_hi = Mean + 1.96 * SD / sqrt(n_sim_sw))

p_swiss <- ggplot(summary_sw, aes(x = N_tot, y = Mean, color = estimator, linetype = estimator)) +
  geom_line(aes(y = true_d_sw, color = "Ground Truth", linetype = "Ground Truth"), linewidth = 0.6) +
  geom_errorbar(aes(ymin = ci_lo, ymax = ci_hi), width = 0.03, linewidth = sz$errorbar, alpha = 0.6, show.legend = FALSE) +
  geom_line(linewidth = sz$line) +
  geom_point(size = sz$point) +
  id_scale_color(breaks = names(est_labels), labels = est_labels) +
  id_scale_linetype(breaks = names(est_labels), labels = est_labels) +
  scale_x_log10(breaks = sort(unique(summary_sw$N_tot))) +
  labs(x = "N", y = expression(paste("Mean ", hat(d))),
  color    = NULL,
  linetype = NULL
) +
  theme_id("thesis") +
  theme(aspect.ratio = NULL, plot.margin = margin(t = 5.5, r = 5.5, b = 2, l = 5.5))

# ---------------------------------------------------------------
# Torus vs d
# ---------------------------------------------------------------
res_to <- readRDS("torus_d_results.rds")
n_sim_to <- length(unique(res_to$sim))

summary_to <- res_to %>%
  select(d, sim, Wasserstein, Wasserstein_geo, ABID, RABID, ABIDE, FCI_global, FCI_local) %>%
  pivot_longer(-c(d, sim), names_to = "estimator", values_to = "value") %>%
  mutate(estimator = recode(estimator, "Wasserstein_geo" = "Wasserstein (geodesic)",
                             "FCI_global" = "FCI (global)", "FCI_local" = "FCI (local)")) %>%
  group_by(d, estimator) %>%
  summarise(Mean = mean(value, na.rm = TRUE), SD = sd(value, na.rm = TRUE), .groups = "drop") %>%
  mutate(estimator = factor(estimator, levels = est_order),
         ci_lo = Mean - 1.96 * SD / sqrt(n_sim_to), ci_hi = Mean + 1.96 * SD / sqrt(n_sim_to))

p_torus <- ggplot(summary_to, aes(x = d, y = Mean, color = estimator, linetype = estimator)) +
  geom_line(aes(y = d, color = "Ground Truth", linetype = "Ground Truth"), linewidth = 0.6) +
  geom_errorbar(aes(ymin = ci_lo, ymax = ci_hi), width = 1.5, linewidth = sz$errorbar, alpha = 0.6, show.legend = FALSE) +
  geom_line(linewidth = sz$line) +
  geom_point(size = sz$point) +
  id_scale_color(breaks = names(est_labels), labels = est_labels) +
  id_scale_linetype(breaks = names(est_labels), labels = est_labels) +
  scale_x_continuous(breaks = sort(unique(summary_to$d))) +
  labs(x = "d", y = expression(paste("Mean ", hat(d))),
  color    = NULL,
  linetype = NULL
) +
  theme_id("thesis") +
  theme(aspect.ratio = NULL, plot.margin = margin(t = 2, r = 5.5, b = 5.5, l = 5.5))

# ---------------------------------------------------------------
# Combinazione: impilati (SwissRoll sopra, Torus sotto), legenda unica
# raggruppata in basso (guides = "collect" -- le due legende sono
# identiche, stessi 7 stimatori/colori/linetype, quindi si fondono in
# una sola senza duplicati).
# ---------------------------------------------------------------
combined <- (p_swiss / p_torus) +
  plot_layout(guides = "collect") &
  theme(
    legend.position = "right",
    axis.text = element_text(size = 12),
    axis.title = element_text(size = 16),
   legend.text     = element_text(size = 12),
    # Centra e ingrandisce i titoli in cima
    plot.background    = element_rect(fill = "transparent", color = NA),
    panel.background   = element_rect(fill = "white", color = NA),
    legend.background  = element_rect(fill = "transparent", color = NA),
    legend.key         = element_rect(fill = "transparent", color = NA)
  )
combined <- combined +
  plot_annotation(
    theme = theme(
      plot.background  = element_rect(fill = "transparent", color = NA),
      plot.tag         = element_text(size = 16, face = "bold"),
      plot.caption     = element_text(size = 11, hjust = 0, margin = margin(t = 10)),
      plot.caption.position = "plot"
    )
  )

print(combined)
ggsave("Images/combined_swissroll_torus.png", plot = combined, width = 10, height = 10.5, bg = "transparent")
message("Salvato: Images/combined_swissroll_torus.png")








# ---------------------------------------------------------------
# Swiss Roll vs N (Legenda disattivata)
# ---------------------------------------------------------------
p_swiss <- ggplot(summary_sw, aes(x = N_tot, y = Mean, color = estimator, linetype = estimator)) +
  geom_line(aes(y = true_d_sw, color = "Ground Truth", linetype = "Ground Truth"), linewidth = 0.6) +
  geom_errorbar(aes(ymin = ci_lo, ymax = ci_hi), width = 0.03, linewidth = sz$errorbar, alpha = 0.6, show.legend = FALSE) +
  geom_line(linewidth = sz$line) +
  geom_point(size = sz$point) +
  id_scale_color(breaks = names(est_labels), labels = est_labels) +
  id_scale_linetype(breaks = names(est_labels), labels = est_labels) +
  guides(color = "none", linetype = "none") + # <-- Disattiva legenda qui
  scale_x_log10(breaks = sort(unique(summary_sw$N_tot))) +
  labs(
    x = "N", 
    y = expression(paste("Mean ", hat(d))),
    color = NULL,
    linetype = NULL
  ) +
  theme_id("thesis") +
  theme(
    aspect.ratio = NULL, 
    plot.margin  = margin(t = 5.5, r = 5.5, b = 2, l = 5.5)
  )

# ---------------------------------------------------------------
# Torus vs d (Legenda posizionata all'interno in alto a sinistra)
# ---------------------------------------------------------------
p_torus <- ggplot(summary_to, aes(x = d, y = Mean, color = estimator, linetype = estimator)) +
  geom_line(aes(y = d, color = "Ground Truth", linetype = "Ground Truth"), linewidth = 0.6) +
  geom_errorbar(aes(ymin = ci_lo, ymax = ci_hi), width = 1.5, linewidth = sz$errorbar, alpha = 0.6, show.legend = FALSE) +
  geom_line(linewidth = sz$line) +
  geom_point(size = sz$point) +
  id_scale_color(breaks = names(est_labels), labels = est_labels) +
  id_scale_linetype(breaks = names(est_labels), labels = est_labels) +
  scale_x_continuous(breaks = sort(unique(summary_to$d))) +
  labs(
    x = "d", 
    y = expression(paste("Mean ", hat(d))),
    color = NULL,
    linetype = NULL
  ) +
  theme_id("thesis") +
  theme(
    aspect.ratio      = NULL, 
    plot.margin       = margin(t = 2, r = 5.5, b = 5.5, l = 5.5),
    legend.position   = c(0.1, 0.70), # Coordinate interne: (x, y) da 0 a 1
    legend.background = element_rect(fill = scales::alpha("white", 0.8), color = "grey80", linewidth = 0.3), # Box semitrasparente
    legend.key        = element_rect(fill = "transparent", color = NA),
    legend.text       = element_text(size = 12),
    legend.key.height = unit(1, "lines")
  )

# ---------------------------------------------------------------
# Combinazione con Patchwork
# ---------------------------------------------------------------
combined <- (p_swiss / p_torus) &
  theme(
    axis.text        = element_text(size = 12),
    axis.title       = element_text(size = 16),
    plot.background  = element_rect(fill = "transparent", color = NA),
    panel.background = element_rect(fill = "white", color = NA)
  )

combined <- combined +
  plot_annotation(
    theme = theme(
      plot.background       = element_rect(fill = "transparent", color = NA),
      plot.tag              = element_text(size = 16, face = "bold"),
      plot.caption          = element_text(size = 11, hjust = 0, margin = margin(t = 10)),
      plot.caption.position = "plot"
    )
  )

print(combined)
ggsave("Images/combined_swissroll_torus.png", plot = combined, width = 10, height = 10.5, bg = "transparent")
