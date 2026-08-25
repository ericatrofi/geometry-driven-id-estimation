# ================================================================
# New experiment "Comparison on nonlinear data": SwissRoll at
# increasing N, 7 estimators (Euclidean Wasserstein, geodesic
# Wasserstein, ABID, RABID, ABIDE, global FCI, local FCI at fixed k).
# Standalone script (doesn't source the messy interactive files) with
# checkpointing, like the other refits in this session.
#
# Pattern: generate the n_sim datasets in parallel (%dorng%, fast and
# safe), then compute the 7 estimators IN SEQUENCE for each dataset
# (not in parallel) -- same pattern already used successfully for
# ABIDE (abide_comparison) and global FCI (run_global_FCI_py) in
# ID_Comparison.R, extended here to ALL estimators to avoid the risk
# of calling pyFCI/dadapy via reticulate inside parallel workers (a
# known source of instability in this session, see the adaptive local
# FCI segfault). Each estimator is wrapped in its own tryCatch: one
# failure doesn't compromise the other 6 for the same dataset.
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
# Data generation: only SwissRoll is needed here (true d = 2, ignored
# by the function, D = 3 always)
# ---------------------------------------------------------------
generate_datasets <- function(type, d, D = NULL, N_tot, Noise = NULL, seed = NULL) {
  if (type == "SwissRoll") return(intrinsicDimension::swissRoll(N_tot))
  stop("This script only handles type = 'SwissRoll'")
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
run_swissroll_N <- function(grid, n_sim, alpha = 3, k = 100, kwass = 15, checkpoint_file = NULL) {
  all_results <- list()
  for (i in 1:nrow(grid)) {
    message("Grid point ", i, " / ", nrow(grid), " (N_tot = ", grid$N_tot[i], ")")
    row <- grid[i, ]

    datasets <- foreach(sim = 1:n_sim, .combine = list, .multicombine = TRUE,
      .packages = c("intrinsicDimension"), .export = c("generate_datasets")) %dorng% {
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

      Wass    <- tryCatch(ID_est(data, alpha = alpha, p = 1), error = function(e) NA_real_)
      Wass_geo <- tryCatch(ID_est_graph(data, alpha = alpha, p = 1, k = kwass, knn = knn_geo), error = function(e) NA_real_)
      ABID            <- tryCatch(compute_ABID_ID(data, k = k, nn = nn, raw = FALSE), error = function(e) NA_real_)
      RABID           <- tryCatch(compute_ABID_ID(data, k = k, nn = nn, raw = TRUE), error = function(e) NA_real_)
      ABIDE           <- tryCatch(compute_ABIDE(data, n_iter = 5), error = function(e) NA_real_)
      FCI_global      <- tryCatch(compute_FCI_py(data, samples = 1000, use_MC = TRUE), error = function(e) NA_real_)
      FCI_local       <- tryCatch(compute_local_FCI_fixed_k(data, k = k, centers = 30), error = function(e) NA_real_)

      data.frame(sim = sim, Wasserstein = Wass, Wasserstein_geo = Wass_geo,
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
# Grid: SwissRoll (true d = 2, D = 3), increasing N
# ---------------------------------------------------------------
grid <- expand.grid(type = "SwissRoll", d = 2, D = 3,
                     N_tot = c(500, 1000, 2000, 3000, 5000))

cores <- parallel::detectCores()
cl <- makeCluster(max(cores - 4, 1))
registerDoParallel(cl)

set.seed(123)
registerDoRNG(123)
n_sim <- 100
alpha <- 3
k <- 100
kwass <- 15

message("=== Starting SwissRoll vs N (7 estimators), n_sim=", n_sim, " ===")
t0 <- Sys.time()
swissroll_N_results <- run_swissroll_N(grid, n_sim = n_sim, alpha = alpha, k = k, kwass = kwass,
                                        checkpoint_file = "swissroll_N_checkpoint.rds")
message("=== Completed in ", round(difftime(Sys.time(), t0, units = "mins"), 1), " minutes ===")
stopCluster(cl)

saveRDS(swissroll_N_results, "swissroll_N_results.rds")
write.csv(swissroll_N_results, "swissroll_N_results.csv", row.names = FALSE)
message("Saved: swissroll_N_results.rds/.csv")

# ---------------------------------------------------------------
# Extend grid to N=10000: same 6 fast estimators at full n_sim=100,
# but Wasserstein_geo only for the first n_sim_geo=20 sims -- at this
# N it alone costs ~200s/sim (vs ~2s for the other 6 combined,
# verified with a smoke test), so the full n_sim would be too slow.
# Remaining rows get Wasserstein_geo = NA, already handled by
# na.rm = TRUE downstream (swissroll_N_summary.R). Regenerated here
# only if N=10000 is missing.
# ---------------------------------------------------------------
if (!10000 %in% swissroll_N_results$N_tot) {
  N_new <- 10000
  n_sim_geo <- 20

  cl <- makeCluster(max(parallel::detectCores() - 4, 1))
  registerDoParallel(cl)
  set.seed(999)
  registerDoRNG(999)

  message("=== Adding SwissRoll N=", N_new, " ===")
  datasets <- foreach(sim = 1:n_sim, .combine = list, .multicombine = TRUE,
    .packages = c("intrinsicDimension"), .export = c("generate_datasets")) %dorng% {
    generate_datasets(type = "SwissRoll", d = 2, D = 3, N_tot = N_new)
  }
  stopCluster(cl)

  rows_n10000 <- lapply(seq_along(datasets), function(sim) {
    data <- datasets[[sim]]
    nn <- FNN::get.knn(data, k = k)$nn.index

    Wass_geo <- NA_real_
    if (sim <= n_sim_geo) {
      knn_geo <- FNN::get.knn(data, k = kwass)
      Wass_geo <- tryCatch(ID_est_graph(data, alpha = alpha, p = 1, k = kwass, knn = knn_geo), error = function(e) NA_real_)
    }

    data.frame(
      type = "SwissRoll", d = 2, D = 3, N_tot = N_new, sim = sim,
      Wasserstein     = tryCatch(ID_est(data, alpha = alpha, p = 1), error = function(e) NA_real_),
      Wasserstein_geo = Wass_geo,
      ABID            = tryCatch(compute_ABID_ID(data, k = k, nn = nn, raw = FALSE), error = function(e) NA_real_),
      RABID           = tryCatch(compute_ABID_ID(data, k = k, nn = nn, raw = TRUE), error = function(e) NA_real_),
      ABIDE           = tryCatch(compute_ABIDE(data, n_iter = 5), error = function(e) NA_real_),
      FCI_global      = tryCatch(compute_FCI_py(data, samples = 1000, use_MC = TRUE), error = function(e) NA_real_),
      FCI_local       = tryCatch(compute_local_FCI_fixed_k(data, k = k, centers = 30), error = function(e) NA_real_)
    )
  })
  swissroll_n10000 <- do.call(rbind, rows_n10000)
  saveRDS(swissroll_n10000, "swissroll_N10000_addition.rds")

  swissroll_N_results <- rbind(swissroll_N_results, swissroll_n10000)
  saveRDS(swissroll_N_results, "swissroll_N_results.rds")
  write.csv(swissroll_N_results, "swissroll_N_results.csv", row.names = FALSE)
  message("Added N=10000 to swissroll_N_results.rds (Wasserstein_geo valid on ",
          n_sim_geo, "/", n_sim, " sims)")
}

View(swissroll_N_results)
