library(MASS)
library(FNN)
library(igraph)
library(Matrix)
library(T4transport)
library(intrinsicDimension)
library(dplyr)
library(ggplot2)
library(kableExtra)
library(foreach)
library(doParallel)
library(doRNG)

out_dir_img  <- "Images"
out_dir_root <- "."

QUICK_TEST <- FALSE   # TRUE -> tiny sizes, just to check the script runs end to end

n_sim_scale <- if (QUICK_TEST) 0.25 else 1
N_scale     <- if (QUICK_TEST) 0.25 else 1
nsim_of  <- function(n) max(2, round(n * n_sim_scale))
Nof      <- function(N) pmax(200, round(N * N_scale))   # pmax: elementwise, keeps vectors distinct

# ---------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------
make_idx <- function(N_tot, alpha) {
  n <- floor(N_tot / (2 * (alpha + 1)))
  list(n = n,
       idx1 = 1:n,
       idx2 = (n + 1):(2 * n),
       idx3 = (2 * n + 1):(2 * n + alpha * n),
       idx4 = (2 * n + alpha * n + 1):(2 * n + 2 * alpha * n))
}

knn_graph_distance <- function(X, k = 100, knn = NULL) {
  n <- nrow(X)
  if (is.null(knn)) knn <- FNN::get.knn(X, k = k)

  i <- rep(seq_len(n), each = k)
  j <- as.vector(t(knn$nn.index))
  w <- as.vector(t(knn$nn.dist))

  A     <- sparseMatrix(i = i, j = j, x = w, dims = c(n, n))
  A_t   <- t(A)
  A_sym <- A + A_t
  both  <- (A > 0) & (A_t > 0)
  A_sym[both] <- pmin(A[both], A_t[both])

  g <- graph_from_adjacency_matrix(A_sym, mode = "undirected",
                                    weighted = TRUE, diag = FALSE)
  list(graph = g, connected = is_connected(g))
}

# Wasserstein distance from a precomputed cost matrix D.
#   lambda = NULL  -> exact OT (T4transport::wassersteinD, network simplex)
#   lambda = value -> entropic approx (T4transport::sinkhornD)
#   normalize      -> solve on D / median(D), rescale the result back
wasserstein_from_D <- function(D, p = 1, lambda = NULL, normalize = FALSE, floor_val = 1e-12) {
  scale_f <- if (normalize) median(D) else 1
  D_use   <- D / scale_f

  W <- if (is.null(lambda)) {
    T4transport::wassersteinD(D = D_use, p = p)$distance
  } else {
    T4transport::sinkhornD(D = D_use, p = p, lambda = lambda)$distance
  }
  max(W * scale_f, floor_val)
}

id_from_D <- function(D12, D34, alpha, p = 1, lambda = NULL, normalize = FALSE) {
  W1 <- wasserstein_from_D(D12, p = p, lambda = lambda, normalize = normalize)
  W2 <- wasserstein_from_D(D34, p = p, lambda = lambda, normalize = normalize)
  log(alpha) / (log(W1) - log(W2))
}

# Geodesic ID estimate for one dataset (mirrors the fixed ID_est_graph)
geo_id_from_data <- function(data, alpha, k, lambda, p = 1, normalize = FALSE) {
  idx <- make_idx(nrow(data), alpha)
  kg  <- knn_graph_distance(data, k = k)
  D   <- igraph::distances(kg$graph, weights = E(kg$graph)$weight)
  d_est <- id_from_D(D[idx$idx1, idx$idx2], D[idx$idx3, idx$idx4],
                      alpha = alpha, p = p, lambda = lambda, normalize = normalize)
  list(d_est = d_est, connected = kg$connected)
}

eucl_id_from_data <- function(data, alpha, lambda, p = 1, normalize = FALSE) {
  idx <- make_idx(nrow(data), alpha)
  D   <- as.matrix(dist(data, method = "euclidean"))
  id_from_D(D[idx$idx1, idx$idx2], D[idx$idx3, idx$idx4],
            alpha = alpha, p = p, lambda = lambda, normalize = normalize)
}

# k-sweep on ONE dataset without recomputing FNN::get.knn for every k:
# get.knn runs once at k_max, and each smaller k reuses the first k columns
# of the (distance-sorted) neighbor lists. Used by Parts F and G.
sweep_k_for_data <- function(data, alpha, k_values, lambda) {
  k_max    <- max(k_values)
  knn_full <- FNN::get.knn(data, k = k_max)
  idx      <- make_idx(nrow(data), alpha)
  do.call(rbind, lapply(k_values, function(k) {
    knn_k <- list(nn.index = knn_full$nn.index[, 1:k, drop = FALSE],
                   nn.dist  = knn_full$nn.dist[,  1:k, drop = FALSE])
    kg <- knn_graph_distance(data, k = k, knn = knn_k)
    D  <- igraph::distances(kg$graph, weights = E(kg$graph)$weight)
    id <- tryCatch(
      id_from_D(D[idx$idx1, idx$idx2], D[idx$idx3, idx$idx4], alpha = alpha, lambda = lambda),
      error = function(e) NA
    )
    data.frame(k = k, id = id, connected = kg$connected)
  }))
}

# Shared summary/plot for a k-sensitivity sim grid (res_A, res_D): mean/sd/
# bias/RMSE by k, plus the fraction of connected kNN graphs.
summarise_by_k <- function(res, true_d) {
  res %>%
    group_by(k) %>%
    summarise(
      mean_ID        = mean(ID_estimate, na.rm = TRUE),
      sd_ID          = sd(ID_estimate, na.rm = TRUE),
      bias           = mean_ID - true_d,
      RMSE           = sqrt(mean((ID_estimate - true_d)^2, na.rm = TRUE)),
      frac_connected = mean(connected, na.rm = TRUE),
      n_valid        = sum(!is.na(ID_estimate)),
      .groups = "drop"
    )
}

plot_k_sensitivity <- function(summary_df, true_d, title) {
  ggplot(summary_df, aes(x = k, y = mean_ID)) +
    geom_line() + geom_point() +
    geom_errorbar(aes(ymin = mean_ID - 1.96 * sd_ID / sqrt(n_valid),
                       ymax = mean_ID + 1.96 * sd_ID / sqrt(n_valid)), width = 1) +
    geom_hline(yintercept = true_d, linetype = "dashed", color = "black") +
    labs(x = "k (neighbors)", y = "Estimated ID", title = title) +
    theme_bw() + theme(aspect.ratio = 1)
}

save_table <- function(df, file_stub, caption) {
  write.csv(df, file = file.path(out_dir_root, paste0(file_stub, ".csv")), row.names = FALSE)
  cat(
    kable(df, format = "latex", booktabs = TRUE, digits = 3, caption = caption) %>%
      kable_styling(latex_options = c("hold_position", "scale_down"), font_size = 8),
    file = file.path(out_dir_root, paste0(file_stub, ".tex"))
  )
  invisible(df)
}

alpha <- 3   # kept fixed throughout, consistent with the rest of the thesis code

# ---------------------------------------------------------------
# Shared parallel cluster for all simulation loops below (Parts
# A, C, D, E, F, G -- Part B runs on a single precomputed dataset,
# no parallelization needed there)
# ---------------------------------------------------------------
cl <- makeCluster(max(parallel::detectCores() - 4, 1))
registerDoParallel(cl)
set.seed(123)
registerDoRNG(123)

pkgs_geo <- c("FNN", "igraph", "Matrix", "T4transport", "intrinsicDimension")
fns_geo  <- c("make_idx", "knn_graph_distance", "wasserstein_from_D", "id_from_D", "geo_id_from_data")

# =================================================================
# PART A -- k-sensitivity on the Swiss roll (true d = 2)
# =================================================================
message("=== Part A: k-sensitivity (Swiss roll) ===")

true_d_swiss <- 2
N_tot_A      <- Nof(1500)
n_sim_A      <- nsim_of(8)
lambda_A     <- 0.05                      # provisional; revisited in Part B
k_values_A   <- c(7, 10, 15, 20, 30, 50, 80)

grid_A <- expand.grid(k = k_values_A, sim = 1:n_sim_A)
res_A <- foreach(i = seq_len(nrow(grid_A)), .combine = rbind,
                  .packages = pkgs_geo, .export = fns_geo) %dorng% {
  k <- grid_A$k[i]
  data <- intrinsicDimension::swissRoll(Ns = N_tot_A)
  r <- tryCatch(geo_id_from_data(data, alpha, k, lambda_A),
                error = function(e) list(d_est = NA, connected = NA))
  data.frame(k = k, sim = grid_A$sim[i], ID_estimate = r$d_est, connected = r$connected)
}

summary_A <- summarise_by_k(res_A, true_d_swiss)
save_table(summary_A, "sensitivity_k_swissroll",
           "Sensitivity of the geodesic estimator to $k$ (Swiss roll, true $d = 2$).")

p_A <- plot_k_sensitivity(summary_A, true_d_swiss, "k-sensitivity -- Swiss roll")
ggsave(filename = "sensitivity_k_swissroll.png", plot = p_A, path = out_dir_img, width = 6, height = 5)

p_A_rmse <- ggplot(summary_A, aes(x = k, y = RMSE)) +
  geom_line() + geom_point() +
  labs(x = "k (neighbors)", y = "RMSE", title = "RMSE vs k -- Swiss roll") +
  theme_bw() + theme(aspect.ratio = 1)
ggsave(filename = "sensitivity_k_swissroll_RMSE.png", plot = p_A_rmse, path = out_dir_img, width = 6, height = 5)

k_star <- summary_A$k[which.min(summary_A$RMSE)]
message(sprintf("Part A: best k by RMSE = %d", k_star))

# =================================================================
# PART B -- lambda-sensitivity: Sinkhorn vs exact OT,
#           Euclidean vs geodesic, raw vs median-normalized cost
# =================================================================
message("=== Part B: lambda-sensitivity ===")

N_tot_B     <- Nof(400)          # small enough that exact LP is fast
lambda_vals <- c(0.005, 0.01, 0.05, 0.1, 0.5, 1)
k_B         <- k_star            # reuse the k chosen in Part A

data_B <- intrinsicDimension::swissRoll(Ns = N_tot_B)
idx_B  <- make_idx(N_tot_B, alpha)

D_eucl_B <- as.matrix(dist(data_B, method = "euclidean"))
kg_B     <- knn_graph_distance(data_B, k = k_B)
if (!kg_B$connected) warning("Part B: k too small, graph disconnected -- increase k_B.")
D_geo_B  <- igraph::distances(kg_B$graph, weights = E(kg_B$graph)$weight)

D_block_eucl <- D_eucl_B[idx_B$idx3, idx_B$idx4]   # bigger block, more informative
D_block_geo  <- D_geo_B[idx_B$idx3,  idx_B$idx4]

grid_B <- expand.grid(distance = c("Euclidean", "Geodesic"),
                       normalize = c(FALSE, TRUE),
                       lambda = lambda_vals,
                       stringsAsFactors = FALSE)

res_B <- do.call(rbind, lapply(seq_len(nrow(grid_B)), function(i) {
  row <- grid_B[i, ]
  D <- if (row$distance == "Euclidean") D_block_eucl else D_block_geo
  W_exact <- wasserstein_from_D(D, lambda = NULL, normalize = row$normalize)
  W_sink  <- wasserstein_from_D(D, lambda = row$lambda, normalize = row$normalize)
  data.frame(row, W_exact = W_exact, W_sinkhorn = W_sink,
             rel_error = abs(W_sink - W_exact) / W_exact)
}))

save_table(res_B, "sensitivity_lambda_eucl_vs_geo",
           "Sinkhorn vs exact Wasserstein: relative error by $\\lambda$, metric and normalization.")

p_B <- ggplot(res_B, aes(x = lambda, y = rel_error, color = distance, linetype = normalize)) +
  geom_line() + geom_point() +
  scale_x_log10() +
  labs(x = expression(lambda), y = "Relative error vs exact OT",
       color = "Distance", linetype = "Median-normalized",
       title = "Sinkhorn approximation error") +
  theme_bw() + theme(aspect.ratio = 1)
ggsave(filename = "sensitivity_lambda_eucl_vs_geo.png", plot = p_B, path = out_dir_img, width = 6.5, height = 5)

scale_info <- data.frame(
  distance = c("Euclidean", "Geodesic"),
  median_D = c(median(D_block_eucl), median(D_block_geo))
)
save_table(scale_info, "cost_matrix_scale_eucl_vs_geo",
           "Typical (median) magnitude of the cost matrix: Euclidean vs geodesic distances.")

# Defensible default: largest lambda (per distance/normalization) keeping rel. error < 2%
lambda_star <- res_B %>%
  filter(rel_error < 0.02) %>%
  group_by(distance, normalize) %>%
  summarise(lambda_choice = max(lambda), .groups = "drop")
save_table(lambda_star, "lambda_choice_summary",
           "Largest $\\lambda$ keeping the Sinkhorn approximation error below 2\\%.")

message("Part B: suggested lambda per setting --")
print(lambda_star)

# =================================================================
# PART C -- joint k x lambda grid (coarse), Swiss roll
# =================================================================
message("=== Part C: joint k x lambda grid ===")

k_grid_C      <- sort(unique(c(k_star, 10, 30)))
lambda_grid_C <- sort(unique(c(0.01, 0.05, 0.1)))
n_sim_C       <- nsim_of(3)
N_tot_C       <- Nof(1200)

grid_C <- expand.grid(k = k_grid_C, lambda = lambda_grid_C)

res_C <- foreach(i = seq_len(nrow(grid_C)), .combine = rbind,
                  .packages = pkgs_geo, .export = fns_geo) %dorng% {
  k <- grid_C$k[i]; lam <- grid_C$lambda[i]
  out <- sapply(1:n_sim_C, function(s) {
    data <- intrinsicDimension::swissRoll(Ns = N_tot_C)
    tryCatch(geo_id_from_data(data, alpha, k, lam)$d_est, error = function(e) NA)
  })
  data.frame(k = k, lambda = lam,
             mean_ID = mean(out, na.rm = TRUE),
             RMSE = sqrt(mean((out - true_d_swiss)^2, na.rm = TRUE)))
}

save_table(res_C, "sensitivity_k_lambda_grid",
           "Joint sensitivity of the geodesic estimator to $k$ and $\\lambda$ (Swiss roll).")

p_C <- ggplot(res_C, aes(x = factor(k), y = factor(lambda), fill = RMSE)) +
  geom_tile() +
  geom_text(aes(label = round(RMSE, 2)), color = "white") +
  labs(x = "k", y = expression(lambda), title = "RMSE heatmap -- Swiss roll") +
  theme_bw()
ggsave(filename = "sensitivity_k_lambda_heatmap.png", plot = p_C, path = out_dir_img, width = 6, height = 5)

# =================================================================
# PART D -- k-sensitivity, hypersphere (bonus: different topology,
#           no boundary, tests that the choice of k isn't an
#           artifact of the Swiss roll's specific bottleneck shape)
# =================================================================
message("=== Part D: k-sensitivity (hypersphere) ===")

d_sphere   <- 3
N_tot_D    <- Nof(1500)
n_sim_D    <- nsim_of(6)
k_values_D <- c(10, 20, 30, 50)

grid_D <- expand.grid(k = k_values_D, sim = 1:n_sim_D)
res_D <- foreach(i = seq_len(nrow(grid_D)), .combine = rbind,
                  .packages = pkgs_geo, .export = fns_geo) %dorng% {
  k <- grid_D$k[i]
  data <- intrinsicDimension::hyperSphere(Ns = N_tot_D, d = d_sphere, n = d_sphere + 1, sd = 0)
  r <- tryCatch(geo_id_from_data(data, alpha, k, lambda_A),
                error = function(e) list(d_est = NA, connected = NA))
  data.frame(k = k, sim = grid_D$sim[i], ID_estimate = r$d_est, connected = r$connected)
}

summary_D <- summarise_by_k(res_D, d_sphere)
save_table(summary_D, "sensitivity_k_hypersphere",
           sprintf("Sensitivity of the geodesic estimator to $k$ (hypersphere, true $d = %d$).", d_sphere))

p_D <- plot_k_sensitivity(summary_D, d_sphere, "k-sensitivity -- Hypersphere")
ggsave(filename = "sensitivity_k_hypersphere.png", plot = p_D, path = out_dir_img, width = 6, height = 5)

# =================================================================
# PART E -- final comparison: Euclidean vs Geodesic,
#           flat (Gaussian) vs curved (Swiss roll, hypersphere)
# =================================================================
message("=== Part E: Euclidean vs Geodesic, flat vs curved manifolds ===")

# Pick lambda_final from lambda_star (Part B) for the settings you actually
# keep; 0.05 is a safe, conservative default supported by the Part B table.
lambda_final <- 0.05
k_final      <- k_star
N_values_E   <- Nof(c(500, 1000, 2000))
n_sim_E      <- nsim_of(100)
d_gauss      <- 5

# Closure factories (not inline closures over d_gauss/d_sphere directly):
# a %dorng% worker rebinds a .GlobalEnv-rooted closure's environment to its
# OWN (empty) global env, so a generator that just reads d_gauss/d_sphere
# from the outer scope would fail with "object not found" on the worker.
# force() below bakes the value into the closure's own private environment
# instead, so it survives being shipped to a worker.
gaussian_gen <- function(d) { force(d); function(N) MASS::mvrnorm(N, mu = rep(0, d), Sigma = diag(d)) }
hypersphere_gen <- function(d) { force(d); function(N) intrinsicDimension::hyperSphere(Ns = N, d = d, n = d + 1, sd = 0) }

manifolds_E <- list(
  list(label = "Gaussian (flat)",      d = d_gauss,      gen = gaussian_gen(d_gauss)),
  list(label = "Swiss roll (curved)",  d = true_d_swiss, gen = function(N) intrinsicDimension::swissRoll(Ns = N)),
  list(label = "Hypersphere (curved)", d = d_sphere,     gen = hypersphere_gen(d_sphere))
)

grid_E <- expand.grid(m = seq_along(manifolds_E), N = N_values_E, sim = 1:n_sim_E)

res_E <- foreach(i = seq_len(nrow(grid_E)), .combine = rbind,
                  .packages = c(pkgs_geo, "MASS"),
                  .export = c(fns_geo, "eucl_id_from_data", "manifolds_E")) %dorng% {
  mf   <- manifolds_E[[grid_E$m[i]]]
  data <- mf$gen(grid_E$N[i])
  id_e <- tryCatch(eucl_id_from_data(data, alpha, lambda_final), error = function(e) NA)
  id_g <- tryCatch(geo_id_from_data(data, alpha, k_final, lambda_final)$d_est, error = function(e) NA)
  rbind(
    data.frame(manifold = mf$label, true_d = mf$d, N = grid_E$N[i], sim = grid_E$sim[i], method = "Euclidean", ID_estimate = id_e),
    data.frame(manifold = mf$label, true_d = mf$d, N = grid_E$N[i], sim = grid_E$sim[i], method = "Geodesic",  ID_estimate = id_g)
  )
}

summary_E <- res_E %>%
  group_by(manifold, true_d, N, method) %>%
  summarise(
    mean_ID = mean(ID_estimate, na.rm = TRUE),
    sd_ID   = sd(ID_estimate, na.rm = TRUE),
    RMSE    = sqrt(mean((ID_estimate - true_d)^2, na.rm = TRUE)),
    n_valid = sum(!is.na(ID_estimate)),
    .groups = "drop"
  )

save_table(summary_E, "eucl_vs_geo_flat_vs_curved",
           "Euclidean vs geodesic Wasserstein estimator: flat (Gaussian) vs curved (Swiss roll, hypersphere) manifolds.")

p_E <- ggplot(summary_E, aes(x = N, y = mean_ID, color = method)) +
  geom_line() + geom_point() +
  geom_errorbar(aes(ymin = mean_ID - 1.96 * sd_ID / sqrt(n_valid),
                     ymax = mean_ID + 1.96 * sd_ID / sqrt(n_valid)), width = 0.1) +
  geom_hline(aes(yintercept = true_d), linetype = "dashed", color = "black") +
  facet_wrap(~ manifold, scales = "free_y") +
  labs(x = "N", y = "Estimated ID", color = "Method",
       title = "Euclidean vs Geodesic -- flat vs curved manifolds") +
  theme_bw() + theme(aspect.ratio = 1)
ggsave(filename = "eucl_vs_geo_flat_vs_curved.png", plot = p_E, path = out_dir_img, width = 9, height = 4)

message("Parts A-E done. Tables in project root (.csv/.tex), plots in Images/.")
message(sprintf("Chosen defaults: k = %d, lambda = %.3f (see lambda_choice_summary.tex for alternatives).",
                 k_final, lambda_final))

# =================================================================
# PART F -- how does the optimal k scale with N (and with d)?
#           Swiss roll (d = 2) and hypersphere (d = 3), across N.
#           Goal: propose a defensible k(N) rule, not just a fixed k.
# =================================================================
message("=== Part F: k*(N) -- scaling of the optimal k with N ===")

N_values_F <- Nof(c(500, 1000, 2000))
k_values_F <- c(10, 20, 35, 55, 80)
n_sim_F    <- nsim_of(3)
lambda_F   <- 0.05   # fixed, supported by the Part B sensitivity check

manifolds_F <- list(
  list(label = "Swiss roll",  d = 2, gen = function(N) intrinsicDimension::swissRoll(Ns = N)),
  list(label = "Hypersphere", d = 3, gen = function(N) intrinsicDimension::hyperSphere(Ns = N, d = 3, n = 4, sd = 0))
)

grid_F <- expand.grid(m = seq_along(manifolds_F), N = N_values_F, sim = 1:n_sim_F)

res_F_raw <- foreach(i = seq_len(nrow(grid_F)), .combine = rbind,
                      .packages = pkgs_geo,
                      .export = c(fns_geo, "sweep_k_for_data", "manifolds_F", "k_values_F", "lambda_F")) %dorng% {
  mf   <- manifolds_F[[grid_F$m[i]]]
  data <- mf$gen(grid_F$N[i])
  ids  <- sweep_k_for_data(data, alpha, k_values_F, lambda_F)
  data.frame(manifold = mf$label, d = mf$d, N = grid_F$N[i], sim = grid_F$sim[i],
             k = ids$k, ID_estimate = ids$id)
}

res_F <- res_F_raw %>%
  group_by(manifold, d, N, k) %>%
  summarise(mean_ID = mean(ID_estimate, na.rm = TRUE),
            RMSE    = sqrt(mean((ID_estimate - first(d))^2, na.rm = TRUE)),
            .groups = "drop")

save_table(res_F, "k_scaling_with_N",
           "RMSE of the geodesic estimator as a function of $k$ and $N$ (Swiss roll, hypersphere).")

# k* per (manifold, N): the k minimizing RMSE on the grid above
kstar_F <- res_F %>%
  group_by(manifold, d, N) %>%
  slice_min(RMSE, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  select(manifold, d, N, k_star = k, RMSE_at_kstar = RMSE) %>%
  mutate(n_eff = floor(N / (2 * (alpha + 1))))

save_table(kstar_F, "k_star_vs_N",
           "Optimal $k$ (minimizing RMSE on the tested grid) as a function of $N$.")

# Two candidate scaling laws fit on the empirical k* points:
#   (i)  k* ~ a + b * log(n)   [n = effective per-block sample size;
#        matches the log(n) term already used in k_adaptive()]
#   (ii) log(k*) ~ a + b * log(N)   [power law k* ~ A * N^b]
fit_log <- lm(k_star ~ log(n_eff), data = kstar_F)
fit_pow <- lm(log(k_star) ~ log(N), data = kstar_F)

message("Fit k* ~ a + b*log(n_eff):")
print(coef(fit_log))
message("Fit log(k*) ~ a + b*log(N)  [power law, b = elasticity of k* to N]:")
print(coef(fit_pow))

fits_F <- data.frame(
  model = c("k* ~ a + b*log(n_eff)", "k* ~ A * N^b"),
  a_or_A = c(coef(fit_log)[1], exp(coef(fit_pow)[1])),
  b      = c(coef(fit_log)[2], coef(fit_pow)[2]),
  R2     = c(summary(fit_log)$r.squared, summary(fit_pow)$r.squared)
)
save_table(fits_F, "k_star_scaling_fits",
           "Candidate scaling laws for $k^*(N)$ fitted on the empirical optimum, with $R^2$.")

pred_grid <- data.frame(N = seq(min(N_values_F), max(N_values_F), length.out = 100))
pred_grid$n_eff <- floor(pred_grid$N / (2 * (alpha + 1)))
pred_grid$k_log <- predict(fit_log, newdata = pred_grid)
pred_grid$k_pow <- exp(predict(fit_pow, newdata = pred_grid))

p_F <- ggplot(kstar_F, aes(x = N, y = k_star, color = manifold)) +
  geom_point(size = 3) +
  geom_line(data = pred_grid, aes(x = N, y = k_log), color = "black",
            linetype = "dashed", inherit.aes = FALSE) +
  geom_line(data = pred_grid, aes(x = N, y = k_pow), color = "grey40",
            linetype = "dotted", inherit.aes = FALSE) +
  labs(x = "N", y = "k* (argmin RMSE)", color = "Manifold",
       title = "Optimal k vs N",
       subtitle = "dashed: a+b*log(n_eff)  |  dotted: A*N^b") +
  theme_bw() + theme(aspect.ratio = 1)
ggsave(filename = "k_star_vs_N.png", plot = p_F, path = out_dir_img, width = 6.5, height = 5)

# RMSE(k, N) heatmap, faceted by manifold -- shows how flat/sharp the optimum is
p_F_heat <- ggplot(res_F, aes(x = factor(N), y = factor(k), fill = RMSE)) +
  geom_tile() +
  geom_text(aes(label = round(RMSE, 2)), color = "white", size = 3) +
  facet_wrap(~ manifold) +
  labs(x = "N", y = "k", title = "RMSE(k, N) heatmap") +
  theme_bw()
ggsave(filename = "k_scaling_with_N_heatmap.png", plot = p_F_heat, path = out_dir_img, width = 8, height = 5)

# Compare against the k_adaptive() heuristic already sketched in ID_geodesic.R:
#   k_adaptive(N, d_est) = min( max(2*round(d_est), ceiling(log(n))), floor(0.15*n) )
k_adaptive_old <- function(N, d_est, alpha = 3) {
  n <- floor(N / (2 * (alpha + 1)))
  k <- max(2 * round(d_est), ceiling(log(n)))
  min(k, floor(0.15 * n))
}
kstar_F$k_adaptive_pred <- mapply(k_adaptive_old, kstar_F$N, kstar_F$d)

save_table(kstar_F, "k_star_vs_kadaptive",
           "Empirical $k^*$ vs the prediction of the existing \\texttt{k\\_adaptive()} heuristic.")

message("Part F: empirical k* vs current k_adaptive() heuristic --")
print(kstar_F)
message("Done. See k_star_vs_N.png / k_star_scaling_fits.tex to decide the k(N) rule.")

# =================================================================
# PART G -- thesis-ready k-choice guide table
# =================================================================
# One clean, self-explanatory table across several benchmark curved
# datasets (Swiss roll + hyperspheres of increasing d), at a single
# representative N. Applies the rule already noted as a comment in
# ID_geodesic.R: choose the smallest k in the stable range with
# |bias| < 0.1, i.e. the smallest k in the tested grid that gives
# (a) a fully connected kNN graph and (b) |bias| below a fixed tolerance.
message("=== Part G: k-choice guide table (thesis-ready) ===")

N_guide      <- Nof(1500)
n_sim_guide  <- nsim_of(6)
k_grid_guide <- c(7, 10, 15, 20, 30, 50, 80)
lambda_guide <- 0.05
bias_tol     <- 0.1     # absolute; see note on relative bias below

guide_datasets <- list(
  list(label = "Swiss roll",        d = 2, gen = function(N) intrinsicDimension::swissRoll(Ns = N)),
  list(label = "Hypersphere (d=2)", d = 2, gen = function(N) intrinsicDimension::hyperSphere(Ns = N, d = 2, n = 3, sd = 0)),
  list(label = "Hypersphere (d=3)", d = 3, gen = function(N) intrinsicDimension::hyperSphere(Ns = N, d = 3, n = 4, sd = 0)),
  list(label = "Hypersphere (d=5)", d = 5, gen = function(N) intrinsicDimension::hyperSphere(Ns = N, d = 5, n = 6, sd = 0))
)

grid_G <- expand.grid(ds = seq_along(guide_datasets), sim = 1:n_sim_guide)

res_G <- foreach(i = seq_len(nrow(grid_G)), .combine = rbind,
                  .packages = pkgs_geo,
                  .export = c(fns_geo, "sweep_k_for_data", "guide_datasets", "k_grid_guide", "lambda_guide", "N_guide")) %dorng% {
  ds   <- guide_datasets[[grid_G$ds[i]]]
  data <- ds$gen(N_guide)
  r    <- sweep_k_for_data(data, alpha, k_grid_guide, lambda_guide)
  data.frame(dataset = ds$label, d = ds$d, sim = grid_G$sim[i],
             k = r$k, id = r$id, connected = r$connected)
}

summary_G <- res_G %>%
  group_by(dataset, d, k) %>%
  summarise(
    N              = N_guide,
    mean_ID        = mean(id, na.rm = TRUE),
    sd_ID          = sd(id, na.rm = TRUE),
    bias           = mean_ID - first(d),
    rel_bias       = bias / first(d),
    RMSE           = sqrt(mean((id - first(d))^2, na.rm = TRUE)),
    frac_connected = mean(connected, na.rm = TRUE),
    n_valid        = sum(!is.na(id)),
    .groups = "drop"
  )

save_table(summary_G, "k_guide_full_grid",
           sprintf("Full grid behind the $k$-choice guide: bias/RMSE by dataset and $k$ ($N = %d$).", N_guide))

p_G <- ggplot(summary_G, aes(x = k, y = bias)) +
  geom_line() + geom_point() +
  geom_hline(yintercept = c(-bias_tol, bias_tol), linetype = "dotted", color = "red") +
  geom_hline(yintercept = 0, linetype = "dashed") +
  facet_wrap(~ dataset, scales = "free_y") +
  labs(x = "k", y = "Bias (mean ID - true d)",
       title = sprintf("Bias vs k across datasets (N = %d)", N_guide)) +
  theme_bw()
ggsave(filename = "k_guide_bias_by_dataset.png", plot = p_G, path = out_dir_img, width = 9, height = 6)

# Selection rule: smallest k that is fully connected and has |bias| < bias_tol
guide_table <- summary_G %>%
  filter(frac_connected == 1, abs(bias) < bias_tol) %>%
  group_by(dataset, d, N) %>%
  slice_min(k, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  transmute(Dataset = dataset, d = d, N = N, `k recommended` = k,
            `Mean ID` = mean_ID, Bias = bias, `Rel. bias` = rel_bias, RMSE = RMSE)

# For datasets where no k in the grid satisfies the rule, fall back to the
# k with minimum RMSE and flag it explicitly rather than silently dropping it.
missing_ds <- setdiff(sapply(guide_datasets, `[[`, "label"), guide_table$Dataset)
if (length(missing_ds) > 0) {
  fallback <- summary_G %>%
    filter(dataset %in% missing_ds) %>%
    group_by(dataset, d, N) %>%
    slice_min(RMSE, n = 1, with_ties = FALSE) %>%
    ungroup() %>%
    transmute(Dataset = paste0(dataset, " (best avail., rule not met)"), d = d, N = N,
              `k recommended` = k, `Mean ID` = mean_ID, Bias = bias,
              `Rel. bias` = rel_bias, RMSE = RMSE)
  guide_table <- rbind(guide_table, fallback)
}

save_table(guide_table, "k_choice_guide",
           sprintf("Practical guide for choosing $k$: smallest $k$ (tested grid: %s) giving a fully connected $k$-NN graph and $|\\text{bias}| < %.1f$, at $N = %d$, $\\lambda = %.2f$.",
                   paste(k_grid_guide, collapse = ", "), bias_tol, N_guide, lambda_guide))

message("Part G: thesis-ready k-choice guide --")
print(guide_table)
message("If |bias| < 0.1 is too strict for higher-d datasets, k_guide_full_grid.tex also",
        " reports the relative bias (bias/d) to apply a looser, dimension-scaled rule instead.")

stopCluster(cl)
