# ================================================================
# Due immagini SEPARATE per la sezione "curved and non-Gaussian
# manifolds": una riga con i 3 manifold (Torus, Hypersphere, Swiss
# Roll) e una riga distinta con i 3 plot ID-vs-x corrispondenti.
# Due file .png indipendenti (non un'unica figura), cosi' su Overleaf
# si possono piazzare senza essere per forza adiacenti.
#
# Self-contained: non fa source() di torus_d_summary.R/swissroll_N_
# summary.R (che hanno anche codice non voluto qui, es. tabelle tex,
# inspezione outlier) -- stessa logica riscritta qui in forma diretta,
# stesso approccio "script indipendenti" gia' scelto per gli altri
# file della tesi.
#
# magick non e' installato (servirebbe ImageMagick a livello di
# sistema) -- niente cowplot::draw_image, si usa png::readPNG +
# grid::rasterGrob + patchwork::wrap_elements, che non ne ha bisogno.
# ================================================================
source("Code/ID_plot_style.R")
suppressMessages({
  library(dplyr); library(tidyr); library(ggplot2)
  library(patchwork); library(png); library(grid)
})

est_order <- c("Wasserstein", "Wasserstein (geodesic)", "ABID", "RABID",
                "FCI (global)", "FCI (local)", "ABIDE")
sz <- id_sizes("thesis")

# ---- Torus (vs d) ----
torus_res <- readRDS("torus_d_results.rds")
torus_n_sim <- length(unique(torus_res$sim))
torus_summary <- torus_res %>%
  select(d, sim, Wasserstein, Wasserstein_geo, ABID, RABID, ABIDE, FCI_global, FCI_local) %>%
  pivot_longer(-c(d, sim), names_to = "estimator", values_to = "value") %>%
  mutate(estimator = recode(estimator,
                             "Wasserstein_geo" = "Wasserstein (geodesic)",
                             "FCI_global"       = "FCI (global)",
                             "FCI_local"        = "FCI (local)")) %>%
  group_by(d, estimator) %>%
  summarise(Mean = mean(value, na.rm = TRUE), SD = sd(value, na.rm = TRUE), .groups = "drop") %>%
  mutate(estimator = factor(estimator, levels = est_order),
         ci_lo = Mean - 1.96 * SD / sqrt(torus_n_sim),
         ci_hi = Mean + 1.96 * SD / sqrt(torus_n_sim))

p_torus <- ggplot(torus_summary, aes(d, Mean, color = estimator, linetype = estimator)) +
  geom_abline(slope = 1, intercept = 0, color = id_ref_color, linetype = "dashed", linewidth = sz$ref_line) +
  geom_errorbar(aes(ymin = ci_lo, ymax = ci_hi), width = 1.5, linewidth = sz$errorbar, alpha = .6, show.legend = FALSE) +
  geom_line(linewidth = sz$line) + geom_point(size = sz$point) +
  id_scale_color(name = NULL) + id_scale_linetype(name = NULL) +
  scale_x_continuous(breaks = sort(unique(torus_summary$d))) +
  labs(x = "d", y = "ID Estimated", title = "Torus") +
  theme_id("thesis") + theme(aspect.ratio = NULL, plot.title = element_text(hjust = .5))

# ---- Hypersphere (vs d, d<=60: range completo per questo dataset) ----
hyper_res <- readRDS("compar_extra_hypersphere.rds") %>% filter(d <= 60) %>% rename(ABIDE = ABIDE_id)
hyper_n_sim <- length(unique(hyper_res$sim))
hyper_summary <- hyper_res %>%
  select(d, sim, Wasserstein, Wasserstein_geo, ABID, RABID, ABIDE, FCI_global, FCI_local) %>%
  pivot_longer(-c(d, sim), names_to = "estimator", values_to = "value") %>%
  mutate(estimator = recode(estimator,
                             "Wasserstein_geo" = "Wasserstein (geodesic)",
                             "FCI_global"       = "FCI (global)",
                             "FCI_local"        = "FCI (local)")) %>%
  group_by(d, estimator) %>%
  summarise(Mean = mean(value, na.rm = TRUE), SD = sd(value, na.rm = TRUE), .groups = "drop") %>%
  mutate(estimator = factor(estimator, levels = est_order),
         ci_lo = Mean - 1.96 * SD / sqrt(hyper_n_sim),
         ci_hi = Mean + 1.96 * SD / sqrt(hyper_n_sim))

p_hyper <- ggplot(hyper_summary, aes(d, Mean, color = estimator, linetype = estimator)) +
  geom_abline(slope = 1, intercept = 0, color = id_ref_color, linetype = "dashed", linewidth = sz$ref_line) +
  geom_errorbar(aes(ymin = ci_lo, ymax = ci_hi), width = 1, linewidth = sz$errorbar, alpha = .6, show.legend = FALSE) +
  geom_line(linewidth = sz$line) + geom_point(size = sz$point) +
  id_scale_color(name = NULL) + id_scale_linetype(name = NULL) +
  scale_x_continuous(breaks = sort(unique(hyper_summary$d))) +
  labs(x = "d", y = "ID Estimated", title = "Hypersphere") +
  theme_id("thesis") + theme(aspect.ratio = NULL, plot.title = element_text(hjust = .5))

# ---- Swiss Roll (vs N, true d=2 fisso -> hline, non abline) ----
swiss_res <- readRDS("swissroll_N_results.rds")
swiss_n_sim <- length(unique(swiss_res$sim))
true_d_swiss <- 2
swiss_summary <- swiss_res %>%
  select(N_tot, sim, Wasserstein, Wasserstein_geo, ABID, RABID, ABIDE, FCI_global, FCI_local) %>%
  pivot_longer(-c(N_tot, sim), names_to = "estimator", values_to = "value") %>%
  mutate(estimator = recode(estimator,
                             "Wasserstein_geo" = "Wasserstein (geodesic)",
                             "FCI_global"       = "FCI (global)",
                             "FCI_local"        = "FCI (local)")) %>%
  group_by(N_tot, estimator) %>%
  summarise(Mean = mean(value, na.rm = TRUE), SD = sd(value, na.rm = TRUE), .groups = "drop") %>%
  mutate(estimator = factor(estimator, levels = est_order),
         ci_lo = Mean - 1.96 * SD / sqrt(swiss_n_sim),
         ci_hi = Mean + 1.96 * SD / sqrt(swiss_n_sim))

p_swiss <- ggplot(swiss_summary, aes(N_tot, Mean, color = estimator, linetype = estimator)) +
  geom_hline(yintercept = true_d_swiss, color = id_ref_color, linetype = "dashed", linewidth = sz$ref_line) +
  geom_errorbar(aes(ymin = ci_lo, ymax = ci_hi), width = .03, linewidth = sz$errorbar, alpha = .6, show.legend = FALSE) +
  geom_line(linewidth = sz$line) + geom_point(size = sz$point) +
  id_scale_color(name = NULL) + id_scale_linetype(name = NULL) +
  scale_x_log10(breaks = sort(unique(swiss_summary$N_tot))) +
  labs(x = "N", y = "ID Estimated", title = "Swissroll ") +
  theme_id("thesis") + theme(aspect.ratio = NULL, plot.title = element_text(hjust = .5))

# ---- riga 1: i 3 plot stimatori, legenda unica in basso ----
plots_row <- (p_hyper + p_torus + p_swiss) +
  plot_layout(guides = "collect") &
  theme(legend.position  = "bottom",
        plot.background  = element_rect(fill = "transparent", color = NA),
        panel.background = element_rect(fill = "white", color = NA))

ggsave("Images/estimator_plots_row.png", plot = plots_row, width = 16, height = 6, bg = "white")

# ---- riga 2: i 3 manifold, immagini gia' pronte (manifold_illustrations.py),
# solo affiancate -- versioni "con assi" per uno stile tecnico coerente ----
img_paths <- c("Images/manifold_sphere_axes_scatter.png",
               "Images/manifold_torus_axes_scatter.png",
               "Images/manifold_swissroll.png")
grobs <- lapply(img_paths, function(f) rasterGrob(readPNG(f), interpolate = TRUE))
manifolds_row <- wrap_plots(lapply(grobs, wrap_elements), nrow = 1)

ggsave("Images/manifolds_row.png", plot = manifolds_row, width = 15, height = 5, bg = "white")

# ---- versione combinata per la tesi: manifold sopra, plot sotto, un
# solo file cosi' le due righe non si discostano mai (patchwork "/"
# le impila mantenendo la larghezza allineata) ----
manifolds_and_plots <- manifolds_row / plots_row +
  plot_layout(heights = c(1, 1.3))

ggsave("Images/compar_curved_manifolds.png", plot = manifolds_and_plots,
       width = 16, height = 11, bg = "white")


