# ================================================================
# Prova: heatmap k x manifold, colore = bias (stima - vero d),
# invece di linee+facet. Riusa i dati gia' salvati da
# ID_sensitivity_k.R Parte 5 (nessun nuovo calcolo).
# ================================================================
source("Code/ID_plot_style.R")
library(dplyr); library(ggplot2); library(tidyr)

k_sens_long <- read.csv("k_sensitivity_normal_vs_curved_long.csv")

# ordine righe: Normal, poi HC, HS, SR, ciascuno per d crescente
fam_order <- c("N", "HC", "HS", "SR")
manifold_order <- k_sens_long %>%
  distinct(manifold, true_d) %>%
  mutate(fam = sub("_.*", "", manifold)) %>%
  arrange(factor(fam, levels = fam_order), true_d) %>%
  pull(manifold)

heat_df <- k_sens_long %>%
  filter(!is.nan(Mean)) %>%
  mutate(
    bias = Mean - true_d,
    manifold = factor(manifold, levels = rev(manifold_order)),
    k = factor(k)
  )

p_heat <- ggplot(heat_df, aes(x = k, y = manifold, fill = bias)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = sprintf("%.1f", bias)), size = 2.8, color = "black") +
  facet_wrap(~ Estimator, nrow = 1) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0,
                        name = "Bias\n(stima - vero d)") +
  labs(x = "k", y = NULL) +
  theme_id("thesis") +
  theme(aspect.ratio = NULL, panel.grid = element_blank())

print(p_heat)
ggsave("Images/k_sensitivity_heatmap_test.png", plot = p_heat, width = 11, height = 5)
message("Salvato: Images/k_sensitivity_heatmap_test.png")


# ================================================================
# Prova: ridgeline (distribuzione completa, non solo media+errorbar)
# per ABID su HyperCube, a k crescente -- riusa compar_k_curved.rds
# (dati grezzi per-sim gia' salvati), nessun nuovo calcolo.
# ================================================================
source("Code/ID_plot_style.R")
library(dplyr); library(ggplot2); library(ggridges)

raw <- readRDS("compar_k_curved.rds") %>%
  filter(type == "HyperCube")

raw <- raw %>% mutate(d_label = factor(paste0("d = ", d), levels = paste0("d = ", sort(unique(d)))))

p_ridge <- ggplot(raw, aes(x = ABID, y = factor(k))) +
  geom_density_ridges(alpha = 0.85, scale = 1.5, color = "white",
                       fill = unname(id_colors["ABID"]), bandwidth = NULL) +
  geom_vline(aes(xintercept = d), color = id_ref_color, linetype = "dashed",
             linewidth = id_sizes("thesis")$ref_line) +
  facet_wrap(~ d_label, scales = "free_x") +
  labs(x = "ABID estimate", y = "k") +
  theme_id("thesis") +
  theme(aspect.ratio = NULL)

print(p_ridge)
ggsave("Images/k_ridgeline_test.png", plot = p_ridge, width = 11, height = 5)
message("Salvato: Images/k_ridgeline_test.png")
