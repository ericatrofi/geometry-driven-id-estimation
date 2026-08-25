# ================================================================
# k-sensitivity of ABID/RABID/local-FCI, in two parts:
#  - Part 0: Normal (Gaussian) data, as a flat baseline, across a
#    (d, N) grid -- this used to be its own script (ID_Estimators.R,
#    "HYPERPARAMETER K TEST"), merged in here so Part 5's "Normal vs
#    curved" comparison table doesn't depend on a separate script
#    having already been run first.
#  - Parts 1-5: curved manifolds (HyperCube, Hypersphere, SwissRoll),
#    at the points where compar_extra collapses (d=30 HyperCube, d=30
#    and d=10 Hypersphere), + a "healthy" control point (d=3) and
#    SwissRoll as a flat reference. Estimators with k: ABID, RABID
#    (Part 1) and local FCI (Part 3) -- the latter is different from
#    the "global FCI" used in compar_extra, which does NOT depend on k
#    (correlation integral over all pairwise distances, not k-NN) --
#    so here we test the local version, to see whether it's the
#    dependence on k itself that explains the ABID/ABIDE collapse, or
#    something else in how the statistic is built.
#    ABIDE is not included in the sweep: it picks its own adaptive
#    k_star, so we just read WHICH k_star it picked at the collapse
#    points (Part 2).
# ================================================================
source("Code/ID_plot_style.R")
source("Code/ID_functions.R")
setup_pyfci()
library(dplyr); library(tidyr); library(ggplot2); library(foreach); library(doParallel); library(doRNG)

QUICK_TEST <- FALSE   # TRUE = quick verification run, FALSE = run for the thesis
n_sim <- if (QUICK_TEST) 20 else 100
Ks    <- c(10, 20, 30, 50, 60, 100, 200, 300)
N_tot <- 5000

# parallel cluster
cores <- detectCores()
c1 <- makeCluster(cores - 4)
registerDoParallel(c1)

# ================================================================
# Part 0: k-sensitivity on Normal (Gaussian) data -- flat baseline,
# across a (d, N) grid. Compares ABID/RABID/local-FCI across k to pick
# a k that works well for all three estimators.
# ================================================================
ds_normal <- c(5, 20)
Ns_normal <- c(1000, 5000)
grid_normal <- expand.grid(d = ds_normal, N = Ns_normal, Type = "Normal", stringsAsFactors = FALSE)

registerDoRNG(254)

compar_k <- do.call(rbind, lapply(1:nrow(grid_normal), function(i) {
  d_current <- grid_normal$d[i]
  N_current <- grid_normal$N[i]
  type_current <- grid_normal$Type[i]

  message("Running grid point ", i, " out of ", nrow(grid_normal))

  foreach(j = 1:n_sim, .combine = rbind,
        .packages = c('MASS', 'FNN', 'intrinsicDimension', 'minpack.lm', 'gsl'),
        .export = c("generate_datasets",
                    "compute_ABID_ID", "abids_all", "abid", "Ks")) %dopar% {
    # Generate data
    data <- generate_datasets(type = type_current, N_tot = N_current, d = d_current, D = d_current + 1)
    if (is.null(data) || nrow(data) == 0 || ncol(data) == 0 || any(is.na(data))) {
      warning("Generated data is NULL, empty, or contains NA")
      return(NULL)
    }
    n_centers <- min(20, N_current %/% 2)
    center_indices <- sample(1:N_current, n_centers, replace = FALSE)

    # compute the estimates for different k values
    do.call(rbind, lapply(Ks, function(k) {

      # precompute kNN
      nn_result <- FNN::get.knn(data, k = k)
      nn_indices <- nn_result$nn.index

      # ABID ========
      abid_est <- tryCatch(
        compute_ABID_ID(data, k = k, nn = nn_indices, raw = FALSE, aggregation = "mean"),
        error = function(e) NA
      )

      # RABID ========
      rabid_est <- tryCatch(
        compute_ABID_ID(data, k = k, nn = nn_indices, raw = TRUE),
        error = function(e) NA
      )

    # Output
    data.frame(
      d = d_current,
      k = k,
      N = N_current,
      type = type_current,
      sim = j,

      ABID = as.numeric(abid_est),
      RABID = as.numeric(rabid_est)
    )
  }))
 }
}))
saveRDS(compar_k, file = "THESIS_compar_k.rds")

compar_k_fci <- run_comparison_k_local_FCI_py(grid_normal, n_sim, k_grid = Ks, n_centers = 1L)

compar_k <- compar_k %>%
  left_join(compar_k_fci, by = c("d", "N", "k", "type", "sim"))

saveRDS(compar_k, file = "THESIS_compar_k.rds")

# Plot
compar_k_df <- compar_k %>%
  group_by(d, N, k, type) %>%
  summarise(mean_FCI = mean(FCI_local, na.rm = TRUE),
  sd_FCI = sd(FCI_local, na.rm = TRUE),
  mean_ABID = mean(ABID, na.rm = TRUE),
  sd_ABID = sd(ABID, na.rm = TRUE),
  mean_RABID = mean(RABID, na.rm = TRUE),
  sd_RABID = sd(RABID, na.rm = TRUE),
  .groups = 'drop')

compar_k_df <- compar_k_df %>%
  mutate(
    FCI_str = sprintf("%.2f ± %.2f", mean_FCI, sd_FCI),
    ABID_str = sprintf("%.2f ± %.2f", mean_ABID, sd_ABID),
    RABID_str = sprintf("%.2f ± %.2f", mean_RABID, sd_RABID)
  )

print(compar_k_df %>% select(d, k, N, type, FCI_str, ABID_str))

ggplot(compar_k_df, aes(x = k, y = mean_FCI)) +
  geom_hline(
    aes(yintercept = d),
    color = "black",
    linetype = "dashed",
    linewidth = 0.5
  ) +
  facet_grid(N ~ d, labeller = label_both) +
  geom_line(aes(color = "FCI_loc"), size = 0.6) +
  geom_point(aes(color = "FCI_loc"), size  = 1) +
  geom_line(aes(y = mean_ABID, color = "ABID"), size = 0.6) +
  geom_point(aes(y = mean_ABID, color = "ABID"), size = 1) +
  geom_line(aes(y = mean_RABID, color = "RABID"), size = 0.6) +
  geom_point(aes(y = mean_RABID, color = "RABID"), size = 1) +
  labs(
    x = "k",
    y = " ID estimated",
    color = "Estimator"
  ) +
  scale_x_log10(breaks = Ks, labels = Ks) +
  theme_bw(base_size = 14) +
  theme(aspect.ratio = 1)

ggsave("compar_k.png", path = "Images", width = 12, height = 8)

# ================================================================
# Part 1: k sweep for ABID / RABID on curved manifolds
# ================================================================
# Same (d, D) pairing used in compar_extra
k_grid <- rbind(
  data.frame(type = "HyperCube",   d = 3,  D = 6, N_tot = 5000),
  data.frame(type = "HyperCube",   d = 10, D = 20, N_tot = 5000),
  data.frame(type = "HyperCube", d = 30, D= 60, N_tot = 5000),
  data.frame(type = "Hypersphere", d = 3,  D = 6,N_tot = 5000),
  data.frame(type = "Hypersphere", d = 10, D = 20,N_tot = 5000),
  data.frame(type = "Hypersphere", d = 30, D = 60,N_tot = 5000),
  data.frame(type = "SwissRoll",   d = 2,  D = 3,N_tot = 5000)
)

registerDoRNG(123)

compar_k_curved <- do.call(rbind, lapply(1:nrow(k_grid), function(g) {
  row <- k_grid[g, ]
  message("Grid point ", g, "/", nrow(k_grid), ": ", row$type, " d=", row$d)

  foreach(sim = 1:n_sim, .combine = rbind,
          .packages = c("MASS", "FNN", "intrinsicDimension"),
          .export = c("generate_datasets", "compute_ABID_ID", "abids_all", "abid", "Ks", "N_tot")) %dorng% {

    data <- generate_datasets(type = row$type, d = row$d, D = row$D, N_tot = N_tot)

    do.call(rbind, lapply(Ks, function(k) {
      nn_idx <- FNN::get.knn(data, k = k)$nn.index
      data.frame(
        type = row$type, d = row$d, D = row$D, k = k, sim = sim,
        ABID  = tryCatch(compute_ABID_ID(data, k = k, nn = nn_idx, raw = FALSE), error = function(e) NA),
        RABID = tryCatch(compute_ABID_ID(data, k = k, nn = nn_idx, raw = TRUE),  error = function(e) NA)
      )
    }))
  }
}))

saveRDS(compar_k_curved, "compar_k_curved.rds")

registerDoRNG(123)
fci_local_curved <- run_comparison_k_local_FCI_py(
  grid = k_grid, n_sim = n_sim, k_grid = Ks, n_centers = 20
)

saveRDS(fci_local_curved, "fci_local_k_curved.rds")

fci_local_curved <- fci_local_curved %>%
  select(type, d, k, sim, FCI = FCI_local) %>%
  arrange(type, d, k, sim)

compar_k_curved <- compar_k_curved %>%
  left_join(fci_local_curved, by = c("d", "k", "type", "sim"))

stopCluster(c1)

# ================================================================
# Summary and plots
# ================================================================
compar_k_df_curved <- compar_k_curved %>%
  group_by(d, k, type) %>%
  summarise(
    mean_FCI   = mean(FCI, na.rm = TRUE),   sd_FCI   = sd(FCI, na.rm = TRUE),
    mean_ABID  = mean(ABID, na.rm = TRUE),  sd_ABID  = sd(ABID, na.rm = TRUE),
    mean_RABID = mean(RABID, na.rm = TRUE), sd_RABID = sd(RABID, na.rm = TRUE),
    .groups = "drop"
  )
write.csv(compar_k_df_curved, "compar_k_curved_summary.csv", row.names = FALSE)

compar_k_curved_long <- compar_k_df_curved %>%
  pivot_longer(
    cols = c(mean_FCI, mean_ABID, mean_RABID, sd_FCI, sd_ABID, sd_RABID),
    names_to = c(".value", "Estimator"),
    names_pattern = "(mean|sd)_(.*)"
  ) %>%
  mutate(Estimator = recode(Estimator, FCI = "FCI (local)"))

# Two separate plots:
# 1) HyperCube + Hypersphere in a 2x3 grid (row = type, column = d)
#    -- here d has 3 levels per type, a separate panel per one is more
#    readable than dashing within a single panel.
# 2) SwissRoll on its own (only one d=2, the single panel per type
#    already worked well for this case, left as is).
compar_k_hc_hs <- compar_k_curved_long %>% filter(type %in% c("HyperCube", "Hypersphere"))
compar_k_sr    <- compar_k_curved_long %>% filter(type == "SwissRoll")

p_k_curved_hc_hs <- ggplot(compar_k_hc_hs, aes(x = k, y = mean, color = Estimator)) +
  geom_hline(aes(yintercept = d), color = id_ref_color, linetype = "dashed",
             linewidth = id_sizes("thesis")$ref_line) +
  geom_line(linewidth = id_sizes("thesis")$line) +
  geom_point(size = id_sizes("thesis")$point) +
  geom_errorbar(aes(ymin = mean - 1.96 * sd / sqrt(n_sim),
                     ymax = mean + 1.96 * sd / sqrt(n_sim)),
                width = 0.05, linewidth = id_sizes("thesis")$errorbar) +
  facet_grid(type ~ d, scales = "free_y", labeller = label_both) +
  scale_x_log10(breaks = Ks, labels = Ks) +
  id_scale_color() +
  labs(x = "k", y = "ID estimate", color = NULL) +
  theme_id("thesis") +
  theme(
    plot.background   = element_rect(fill = "transparent", color = NA),
    panel.background  = element_rect(fill = "white", color = NA),
    legend.background = element_rect(fill = "transparent", color = NA),
    legend.key        = element_rect(fill = "transparent", color = NA)
  )

print(p_k_curved_hc_hs)
ggsave("Images/k_sensitivity_curved_HC_HS.png", plot = p_k_curved_hc_hs, width = 10, height = 7, bg = "transparent")

p_k_curved_sr <- ggplot(compar_k_sr, aes(x = k, y = mean, color = Estimator)) +
  geom_hline(aes(yintercept = d), color = id_ref_color, linetype = "dashed",
             linewidth = id_sizes("thesis")$ref_line) +
  geom_line(linewidth = id_sizes("thesis")$line) +
  geom_point(size = id_sizes("thesis")$point) +
  geom_errorbar(aes(ymin = mean - 1.96 * sd / sqrt(n_sim),
                     ymax = mean + 1.96 * sd / sqrt(n_sim)),
                width = 0.05, linewidth = id_sizes("thesis")$errorbar) +
  scale_x_log10(breaks = Ks, labels = Ks) +
  id_scale_color() +
  labs(x = "k", y = "ID estimate", color = NULL) +
  theme_id("thesis") +
  theme(
    plot.background   = element_rect(fill = "transparent", color = NA),
    panel.background  = element_rect(fill = "white", color = NA),
    legend.background = element_rect(fill = "transparent", color = NA),
    legend.key        = element_rect(fill = "transparent", color = NA)
  )

print(p_k_curved_sr)
ggsave("Images/k_sensitivity_curved_SwissRoll.png", plot = p_k_curved_sr, width = 6, height = 5, bg = "transparent")

# ================================================================
# Part 5: combined k-sensitivity table -- Gaussian (Normal) vs curved
# manifolds, same set of k, for ABID / RABID / local FCI.
# ================================================================
library(knitr); library(kableExtra)

# --- Normal: already computed in Part 0 above, same Ks
#     (10,20,30,50,60,100,200,300); kept only N = 5000 to compare at
#     the same N_tot as the curved manifolds (which have N_tot fixed
#     at 5000), filtered on the same k's used for the curved manifolds
#     -- the file saved in the past also contained k = 500, 700, later
#     dropped from the Ks grid ---
normal_k <- readRDS("THESIS_compar_k.rds") %>%
  filter(N == 5000, k %in% Ks) %>%
  transmute(manifold = paste0("N_", d), true_d = d, k, sim, ABID, RABID, FCI = FCI_local)

# --- curved manifolds: ABID/RABID (Part 1, already complete) ---
type_abbrev <- c(HyperCube = "HC", Hypersphere = "HS", SwissRoll = "SR")

curved_abid <- readRDS("compar_k_curved.rds") %>%
  filter(k %in% Ks) %>%
  mutate(manifold = paste0(type_abbrev[type], "_", d), true_d = d) %>%
  select(manifold, true_d, k, sim, ABID, RABID)

fci_path <- "fci_local_k_curved.rds"
if (file.exists(fci_path)) {
  curved_fci <- readRDS(fci_path) %>%
    filter(k %in% Ks) %>%
    mutate(manifold = paste0(type_abbrev[type], "_", d), true_d = d) %>%
    select(manifold, true_d, k, sim, FCI = FCI_local)
  curved_all <- curved_abid %>% left_join(curved_fci, by = c("manifold", "true_d", "k", "sim"))
} else {
  message("fci_local_k_curved.rds not ready yet: FCI on curved manifolds will stay empty (--) until Part 3 finishes.")
  curved_all <- curved_abid %>% mutate(FCI = NA_real_)
}

k_sens_all <- bind_rows(normal_k, curved_all)

# --- summary: mean/sd per (manifold, k, estimator) ---
k_sens_long <- k_sens_all %>%
  pivot_longer(cols = c(ABID, RABID, FCI), names_to = "Estimator", values_to = "ID_estimate") %>%
  group_by(manifold, true_d, Estimator, k) %>%
  summarise(
    Mean = mean(ID_estimate, na.rm = TRUE),
    SD   = sd(ID_estimate, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(cell = ifelse(is.nan(Mean), "--", sprintf("%.2f $\\pm$ %.2f", Mean, SD)))

write.csv(k_sens_long, "k_sensitivity_normal_vs_curved_long.csv", row.names = FALSE)

# --- row order: Normal, then HyperCube, Hypersphere, Swiss roll, each
#     group ordered by increasing d ---
fam_order <- c("N", "HC", "HS", "SR")
manifold_order <- k_sens_long %>%
  distinct(manifold, true_d) %>%
  mutate(fam = sub("_.*", "", manifold)) %>%
  arrange(factor(fam, levels = fam_order), true_d) %>%
  pull(manifold)

# --- pivot: one row per manifold, and under each k value the three
#     columns ABID | RABID | FCI side by side ---
est_order <- c("ABID", "RABID", "FCI")
k_cols <- sort(unique(k_sens_long$k))
ordered_cols <- as.vector(sapply(k_cols, function(kk) paste0(kk, "_", est_order)))

k_sens_wide <- k_sens_long %>%
  select(manifold, Estimator, k, cell) %>%
  pivot_wider(names_from = c(k, Estimator), values_from = cell, names_sep = "_") %>%
  mutate(manifold = factor(manifold, levels = manifold_order)) %>%
  arrange(manifold) %>%
  select(manifold, all_of(ordered_cols))

write.csv(k_sens_wide, "k_sensitivity_normal_vs_curved.csv", row.names = FALSE)

header_top <- c(" " = 1, setNames(rep(length(est_order), length(k_cols)), paste0("k=", k_cols)))

tex_tab <- k_sens_wide %>%
  kable(
    format = "latex", booktabs = TRUE, row.names = FALSE, escape = FALSE,
    col.names = c("Manifold", rep(est_order, length(k_cols))),
    caption = "Sensitivity to $k$ of ABID, RABID and local FCI: Gaussian data (N\\_d, $N=5000$) vs curved manifolds (HC = HyperCube, HS = Hypersphere, SR = Swiss roll, $N=5000$)."
  ) %>%
  add_header_above(header_top) %>%
  kable_styling(latex_options = c("hold_position", "scale_down"), font_size = 6)

cat(as.character(tex_tab), file = "k_sensitivity_normal_vs_curved.tex")
