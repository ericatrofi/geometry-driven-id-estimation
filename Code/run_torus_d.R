# ================================================================
# New experiment "Comparison on nonlinear data": Torus at increasing
# d (7 estimators: Euclidean Wasserstein, geodesic Wasserstein,
# ABID, RABID, ABIDE, global FCI, local FCI at fixed k).
# Twin of run_swissroll_N.R, same pattern (standalone script,
# generates in parallel/%dorng%, estimates the 7 estimators IN SEQUENCE
# to avoid reticulate/pyFCI instability inside parallel workers,
# checkpoint after every grid point, individual tryCatch per estimator).
#
# Generalized torus = product of d circles S^1 (flat d-torus): each
# S^1 factor contributes 2 coordinates (cos, sin), so the minimal
# natural embedding is D_nat = 2d (not d, unlike HyperCube/
# Hypersphere/Normal). If the requested D > 2d, the same isometric
# embedding trick already used for 'Normal' in generate_datasets is
# applied: zero-padding + random D x D rotation (preserves local
# distances, intrinsic dimension stays d). Default D = 2d + 5, same
# "+5" margin used for the Gaussian d-sweep (D = d + 5).
# ================================================================
suppressMessages({
  library(MASS)
  library(FNN)
  library(intrinsicDimension)
  library(transport)
  library(igraph)
  library(Matrix)
  library(T4transport)
  library(dplyr)
  library(foreach)
  library(doParallel)
  library(doRNG)
  library(reticulate)
})

Sys.setenv(
  NUMBA_DISABLE_JIT = "1",
  NUMBA_NUM_THREADS = "1",
  NUMBA_THREADING_LAYER = "workqueue"
)

use_python(
  "/Users/erica/Library/CloudStorage/OneDrive-USI/RESEARCH FOLDER/THESIS/Code/venv/bin/python3",
  required = TRUE
)
pyfci <- import("pyFCI", convert = FALSE)
dp <- import("dadapy")

# ---------------------------------------------------------------
# Data generation: generalized torus (S^1)^d, natural embedding 2d,
# zero-pad + random rotation if D > 2d (same trick as 'Normal')
# ---------------------------------------------------------------
generate_torus <- function(N_tot, d, D) {
  theta <- matrix(runif(N_tot * d, 0, 2 * pi), nrow = N_tot, ncol = d)
  coords <- do.call(cbind, lapply(1:d, function(j) cbind(cos(theta[, j]), sin(theta[, j]))))
  D_nat <- 2 * d
  if (D > D_nat) {
    coords <- cbind(coords, matrix(0, nrow = N_tot, ncol = D - D_nat))
    Q <- qr.Q(qr(matrix(rnorm(D * D), D, D)))
    coords <- coords %*% Q
  }
  coords
}

generate_datasets <- function(type, d, D = NULL, N_tot, Noise = NULL, seed = NULL) {
  if (type == "Torus") return(generate_torus(N_tot = N_tot, d = d, D = D))
  stop("This script only handles type = 'Torus'")
}

# ---------------------------------------------------------------
# Euclidean Wasserstein (ID_functions.R)
# ---------------------------------------------------------------
ID_est <- function(data, alpha, N_tot = NULL, p = 1) {
  N_tot <- nrow(data)
  n <- floor(N_tot / (2 * (alpha + 1)))
  sample1 <- data[1:n, ]
  sample2 <- data[(n + 1):(2 * n), ]
  sample3 <- data[(2 * n + 1):(2 * n + alpha * n), ]
  sample4 <- data[(2 * n + alpha * n + 1):(2 * n + 2 * alpha * n), ]
  W1 <- transport::wasserstein(pp(sample1), pp(sample2), p = p)
  W2 <- transport::wasserstein(pp(sample3), pp(sample4), p = p)
  W1 <- max(W1, 1e-12); W2 <- max(W2, 1e-12)
  log(alpha) / (log(W1) - log(W2))
}

# ---------------------------------------------------------------
# Wasserstein geodesic (ID_geodesic.R: knn_graph_distance + ID_est_graph)
# ---------------------------------------------------------------
knn_graph_distance <- function(X, k = 100, knn = NULL) {
  n <- nrow(X)
  if (is.null(knn)) knn <- FNN::get.knn(X, k = k)
  i <- rep(seq_len(n), each = k)
  j <- as.vector(t(knn$nn.index))
  w <- as.vector(t(knn$nn.dist))
  A <- sparseMatrix(i = i, j = j, x = w, dims = c(n, n))
  A_t <- t(A)
  A_sym <- A + A_t
  both <- (A > 0) & (A_t > 0)
  A_sym[both] <- pmin(A[both], A_t[both])
  g <- graph_from_adjacency_matrix(A_sym, mode = "undirected", weighted = TRUE, diag = FALSE)
  if (!is_connected(g)) warning(sprintf("Graph has %d components -- increase k.", components(g)$no))
  g
}

ID_est_graph <- function(data, alpha = 3, p = 1, k = 100, knn = NULL, lambda = 0.05, verbose = FALSE) {
  N_tot <- nrow(data)
  n <- floor(N_tot / (2 * (alpha + 1)))
  idx1 <- 1:n
  idx2 <- (n + 1):(2 * n)
  idx3 <- (2 * n + 1):(2 * n + alpha * n)
  idx4 <- (2 * n + alpha * n + 1):(2 * n + 2 * alpha * n)

  g <- knn_graph_distance(data, k = k, knn = knn)
  dist <- distances(g, weights = E(g)$weight)
  rm(g)

  dist_12 <- dist[idx1, idx2]
  dist_34 <- dist[idx3, idx4]
  W1 <- T4transport::sinkhornD(dist_12, p = 1, lambda = lambda)$distance
  W2 <- T4transport::sinkhornD(dist_34, p = 1, lambda = lambda)$distance
  W1 <- max(W1, 1e-12); W2 <- max(W2, 1e-12)

  if (verbose) cat(sprintf("  W_1=%.6f W_2=%.6f\n", W1, W2))
  log(alpha) / (log(W1) - log(W2))
}

# ---------------------------------------------------------------
# Vectorized ABID / RABID (same fast version as the ABID/RABID refit)
# ---------------------------------------------------------------
abid <- function(X, i, k, nn = NULL, raw = FALSE) {
  query_point <- X[i, , drop = FALSE]
  nn_indices <- nn
  if (length(nn_indices) == 0) return(NA)
  neighbors <- X[nn_indices, , drop = FALSE] - query_point[rep(1, length(nn_indices)), , drop = FALSE]
  neighbor_norms <- sqrt(rowSums(neighbors^2))
  valid_indices <- neighbor_norms > 0
  if (sum(valid_indices) == 0) return(NA)
  neighbors <- neighbors[valid_indices, , drop = FALSE]
  neighbor_norms <- neighbor_norms[valid_indices]
  neighbors <- neighbors / neighbor_norms
  k_actual <- nrow(neighbors); d_actual <- ncol(neighbors)
  if (k_actual <= d_actual) ssq_eigvals <- sum(tcrossprod(neighbors)^2) else ssq_eigvals <- sum(crossprod(neighbors)^2)
  if (raw) (k_actual^2 - k_actual) / (ssq_eigvals - k_actual) else k_actual^2 / ssq_eigvals
}

abids_all <- function(X, k, nn = NULL, raw = FALSE) {
  n_points <- nrow(X)
  if (is.null(nn)) nn <- FNN::get.knn(X, k = k)$nn.index
  vapply(1:n_points, function(i) abid(X, i = i, k = k, nn = nn[i, 1:k], raw = raw), numeric(1))
}

compute_ABID_ID <- function(data, k = 100, nn = NULL, raw = FALSE, aggregation = "mean") {
  local_estimates <- abids_all(data, k = k, nn = nn, raw = raw)
  valid <- local_estimates[!is.na(local_estimates) & is.finite(local_estimates)]
  if (length(valid) == 0) return(NA_real_)
  if (aggregation == "median") median(valid) else mean(valid)
}

# ---------------------------------------------------------------
# ABIDE (dadapy, alpha of the statistical test -- not the Wasserstein alpha)
# ---------------------------------------------------------------
compute_ABIDE <- function(data, n_iter = 5, alpha_dthr = 0.01) {
  data_obj <- dp$Data(data)
  data_obj$compute_distances(maxk = as.integer(nrow(data) - 1))
  Dthr <- qchisq(1 - alpha_dthr, df = 1)
  results <- tryCatch(
    data_obj$return_ids_kstar_binomial(initial_id = NULL, n_iter = as.integer(n_iter), Dthr = Dthr),
    error = function(e) NULL
  )
  if (is.null(results)) return(NA_real_)
  results[[1]][length(results[[1]])]
}

# ---------------------------------------------------------------
# Global FCI
# ---------------------------------------------------------------
compute_FCI_py <- function(data, samples = 1000, use_MC = TRUE) {
  x <- r_to_py(unname(data))
  x_norm <- pyfci$center_and_normalize(x)
  rho <- if (use_MC) pyfci$FCI_MC(x_norm, samples = as.integer(samples)) else pyfci$FCI(x_norm)
  fit <- py_to_r(pyfci$fit_FCI(rho, samples = as.integer(samples)))
  unname(fit[[1]])
}

# ---------------------------------------------------------------
# Local FCI at fixed k (compute_local_FCI_fixed_k, ID_functions.R)
# ---------------------------------------------------------------
local_FCI_py <- function(data, center, ks) {
  data <- unname(data); storage.mode(data) <- "double"
  ks <- sort(unique(as.integer(ks)))
  out <- pyfci$local_FCI(reticulate::r_to_py(data), center = as.integer(center - 1L), ks = reticulate::r_to_py(as.list(ks)))
  out <- reticulate::py_to_r(out)
  colnames(out) <- c("k", "radius", "id", "x0", "rmse")
  as.data.frame(out)
}

compute_local_FCI_fixed_k <- function(data, k, centers = 30, aggregation = "mean") {
  N <- nrow(data)
  center_idx <- sample.int(N, min(as.integer(centers), N))
  ids <- vapply(center_idx, function(i) {
    tryCatch(local_FCI_py(data, center = i, ks = k)$id[1], error = function(e) NA_real_)
  }, numeric(1))
  ids <- ids[is.finite(ids) & ids > 0]
  if (!length(ids)) return(NA_real_)
  if (aggregation == "median") median(ids) else mean(ids)
}

# ---------------------------------------------------------------
# Main loop: generate in parallel, estimate in sequence, checkpoint
# ---------------------------------------------------------------
run_torus_d <- function(grid, n_sim, alpha = 3, k = 100, kwass = 30, checkpoint_file = NULL) {
  all_results <- list()
  for (i in 1:nrow(grid)) {
    message("Grid point ", i, " / ", nrow(grid), " (d = ", grid$d[i], ", D = ", grid$D[i], ")")
    row <- grid[i, ]

    datasets <- foreach(sim = 1:n_sim, .combine = list, .multicombine = TRUE,
      .packages = c("intrinsicDimension"), .export = c("generate_datasets", "generate_torus")) %dorng% {
      generate_datasets(type = row$type, d = row$d, D = row$D, N_tot = row$N_tot)
    }

    sim_results <- lapply(seq_along(datasets), function(sim) {
      data <- datasets[[sim]]
      knn_res <- FNN::get.knn(data, k = k)
      nn <- knn_res$nn.index
      # separate knn for geodesic Wasserstein: kwass != k, so knn_res
      # (columns = k) can't be reused inside knn_graph_distance with a
      # different k -- length mismatch in sparseMatrix(), fails silently
      # (caught by tryCatch -> NA for the whole run)
      knn_geo <- FNN::get.knn(data, k = kwass)

      Wasserstein     <- tryCatch(ID_est(data, alpha = alpha, p = 1), error = function(e) NA_real_)
      Wasserstein_geo <- tryCatch(ID_est_graph(data, alpha = alpha, p = 1, k = kwass, knn = knn_geo), error = function(e) NA_real_)
      ABID            <- tryCatch(compute_ABID_ID(data, k = k, nn = nn, raw = FALSE), error = function(e) NA_real_)
      RABID           <- tryCatch(compute_ABID_ID(data, k = k, nn = nn, raw = TRUE), error = function(e) NA_real_)
      ABIDE           <- tryCatch(compute_ABIDE(data, n_iter = 5), error = function(e) NA_real_)
      FCI_global      <- tryCatch(compute_FCI_py(data, samples = 1000, use_MC = TRUE), error = function(e) NA_real_)
      FCI_local       <- tryCatch(compute_local_FCI_fixed_k(data, k = k, centers = 30), error = function(e) NA_real_)

      data.frame(sim = sim, Wasserstein = Wasserstein, Wasserstein_geo = Wasserstein_geo,
                 ABID = ABID, RABID = RABID, ABIDE = ABIDE,
                 FCI_global = FCI_global, FCI_local = FCI_local)
    })
    sim_df <- do.call(rbind, sim_results)
    all_results[[i]] <- data.frame(row[rep(1, nrow(sim_df)), , drop = FALSE], sim_df,
                                    row.names = NULL, check.names = FALSE)

    if (!is.null(checkpoint_file)) {
      saveRDS(do.call(rbind, all_results), checkpoint_file)
      message("  -> checkpoint saved (", i, "/", nrow(grid), " grid points completed)")
    }
  }
  result_df <- do.call(rbind, all_results)
  rownames(result_df) <- NULL
  result_df
}

# ---------------------------------------------------------------
# Part 0 -- k-sensitivity for geodesic Wasserstein on the Torus,
# before fixing kwass for the main experiment. Same approach already
# used for SwissRoll (Code/ID_sensitivity_k_lambda.R, Part A): one
# representative case (d=10, N=5000, few sims), few candidate k's,
# pick the k that minimizes RMSE. Done only for geodesic Wasserstein
# because it's the only estimator introduced in this session without
# a k already established elsewhere in the thesis -- ABID/RABID/local
# FCI use k=100 for consistency with all the other comparison sections
# (compar_extra etc.), not recalibrated here to avoid widening scope.
# ---------------------------------------------------------------
d_sens        <- 10
D_sens        <- 2 * d_sens
N_sens        <- 5000
n_sim_sens    <- 8
k_values_sens <- c(10, 20, 30, 50, 80)

message("=== Part 0: geodesic Wasserstein k-sensitivity on the Torus (d=", d_sens, ") ===")
res_sens <- do.call(rbind, lapply(k_values_sens, function(kk) {
  out <- lapply(1:n_sim_sens, function(s) {
    data <- generate_torus(N_tot = N_sens, d = d_sens, D = D_sens)
    knn_k <- FNN::get.knn(data, k = kk)
    id_g <- tryCatch(ID_est_graph(data, alpha = 3, p = 1, k = kk, knn = knn_k), error = function(e) NA_real_)
    data.frame(k = kk, sim = s, ID_estimate = id_g)
  })
  do.call(rbind, out)
}))

summary_sens <- res_sens %>%
  group_by(k) %>%
  summarise(
    mean_ID = mean(ID_estimate, na.rm = TRUE),
    sd_ID   = sd(ID_estimate, na.rm = TRUE),
    RMSE    = sqrt(mean((ID_estimate - d_sens)^2, na.rm = TRUE)),
    n_valid = sum(!is.na(ID_estimate)),
    .groups = "drop"
  )

print(summary_sens)
write.csv(summary_sens, "torus_kwass_sensitivity.csv", row.names = FALSE)

kwass_chosen <- summary_sens$k[which.min(summary_sens$RMSE)]
message(sprintf("Part 0: k chosen for geodesic Wasserstein (minimum RMSE) = %d", kwass_chosen))

# ---------------------------------------------------------------
# Grid: Torus (increasing true d), fixed N_tot, D = 2d (natural 2d
# embedding + the same "+5" margin as the other d-sweeps)
# ---------------------------------------------------------------
d_values <- c(3, 10, 30)
grid <- data.frame(type = "Torus", d = d_values, D = 2 * d_values , N_tot = 5000)

cores <- parallel::detectCores()
cl <- makeCluster(max(cores - 6, 1))  # reduced: runs alongside the swissroll refit (6 workers) on the same 10 cores
registerDoParallel(cl)

set.seed(123)
registerDoRNG(123)
n_sim <- 100
alpha <- 3
k <- 100
kwass <- kwass_chosen

message("=== Starting Torus vs d (7 estimators), n_sim=", n_sim, ", kwass=", kwass, " ===")
t0 <- Sys.time()
torus_d_results <- run_torus_d(grid, n_sim = n_sim, alpha = alpha, k = k, kwass = kwass,
                                checkpoint_file = "torus_d_checkpoint.rds")
message("=== Completed in ", round(difftime(Sys.time(), t0, units = "mins"), 1), " minutes ===")
stopCluster(cl)

saveRDS(torus_d_results, "torus_d_results.rds")
write.csv(torus_d_results, "torus_d_results.csv", row.names = FALSE)
message("Saved: torus_d_results.rds/.csv")

# ---------------------------------------------------------------
# Extend grid to d=60 (D=120): added later once d=60 was included
# in the thesis, same 7 estimators, same kwass (Part 0's kwass_chosen
# already equals 30). Regenerated here only if missing.
# ---------------------------------------------------------------
if (!60 %in% torus_d_results$d) {
  grid_d60 <- data.frame(type = "Torus", d = 60, D = 120, N_tot = 5000)

  cl <- makeCluster(max(parallel::detectCores() - 4, 1))
  registerDoParallel(cl)
  set.seed(999)
  registerDoRNG(999)

  message("=== Adding Torus d=60 ===")
  torus_d60 <- run_torus_d(grid_d60, n_sim = n_sim, alpha = alpha, k = k, kwass = kwass,
                            checkpoint_file = "torus_d60_checkpoint.rds")
  stopCluster(cl)

  torus_d_results <- rbind(torus_d_results, torus_d60)
  saveRDS(torus_d_results, "torus_d_results.rds")
  write.csv(torus_d_results, "torus_d_results.csv", row.names = FALSE)
  message("Added d=60 to torus_d_results.rds")
}

View(torus_d_results)
