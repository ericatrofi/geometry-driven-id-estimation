# ================================================================
# Calcola SOLO i 3 stimatori mancanti su Hypersphere (RABID, FCI
# locale, Wasserstein geodesic) -- compar_extra_DEF.rds ha gia'
# Wasserstein, ABID, ABIDE, FCI globale per Hypersphere. Stessa
# griglia di extra_grid in ID_Comparison.R (d=3,10,30, D=2d, N_tot=5000,
# n_sim=100). Non serve per il poster, utile per completare la tesi.
# Standalone, stesso pattern di run_torus_d.R/run_swissroll_N.R:
# genera in parallelo, stima in sequenza (sicuro per reticulate/pyFCI),
# checkpoint dopo ogni grid point, tryCatch per stimatore.
# ================================================================
suppressMessages({
  library(MASS); library(FNN); library(intrinsicDimension)
  library(igraph); library(Matrix); library(T4transport)
  library(dplyr); library(foreach); library(doParallel); library(doRNG)
  library(reticulate)
})

Sys.setenv(NUMBA_DISABLE_JIT = "1", NUMBA_NUM_THREADS = "1", NUMBA_THREADING_LAYER = "workqueue")
use_python("/Users/erica/Library/CloudStorage/OneDrive-USI/RESEARCH FOLDER/THESIS/Code/venv/bin/python3", required = TRUE)
pyfci <- import("pyFCI", convert = FALSE)

generate_datasets <- function(type, d, D = NULL, N_tot, Noise = NULL, seed = NULL) {
  if (type == "Hypersphere") return(intrinsicDimension::hyperSphere(Ns = N_tot, d = d, n = D, sd = 0))
  stop("Questo script gestisce solo type = 'Hypersphere'")
}

# ---------------------------------------------------------------
# Wasserstein geodesic (ID_geodesic.R, lambda=0.05 calibrato)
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
  graph_from_adjacency_matrix(A_sym, mode = "undirected", weighted = TRUE, diag = FALSE)
}

ID_est_graph <- function(data, alpha = 3, p = 1, k = 100, knn = NULL, lambda = 0.05, verbose = FALSE) {
  N_tot <- nrow(data)
  n <- floor(N_tot / (2 * (alpha + 1)))
  idx1 <- 1:n; idx2 <- (n + 1):(2 * n)
  idx3 <- (2 * n + 1):(2 * n + alpha * n); idx4 <- (2 * n + alpha * n + 1):(2 * n + 2 * alpha * n)
  g <- knn_graph_distance(data, k = k, knn = knn)
  dist <- distances(g, weights = E(g)$weight)
  rm(g)
  dist_12 <- dist[idx1, idx2]; dist_34 <- dist[idx3, idx4]
  W1 <- T4transport::sinkhornD(dist_12, p = 1, lambda = lambda)$distance
  W2 <- T4transport::sinkhornD(dist_34, p = 1, lambda = lambda)$distance
  W1 <- max(W1, 1e-12); W2 <- max(W2, 1e-12)
  log(alpha) / (log(W1) - log(W2))
}

# ---------------------------------------------------------------
# RABID (ABID raw=TRUE), vettorizzato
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
# FCI locale a k fisso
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
# Griglia identica a extra_grid (Hypersphere) in ID_Comparison.R
# ---------------------------------------------------------------
d_values <- c(3, 10, 30)
grid <- data.frame(type = "Hypersphere", d = d_values, D = 2 * d_values, N_tot = 5000)

cores <- parallel::detectCores()
cl <- makeCluster(max(cores - 4, 1))
registerDoParallel(cl)
set.seed(123)
registerDoRNG(123)
n_sim <- 100
alpha <- 3; k <- 100; kwass <- 30; lambda <- 0.05

all_results <- list()
for (i in 1:nrow(grid)) {
  message("Grid point ", i, " / ", nrow(grid), " (d = ", grid$d[i], ")")
  row <- grid[i, ]

  datasets <- foreach(sim = 1:n_sim, .combine = list, .multicombine = TRUE,
    .packages = c("intrinsicDimension"), .export = c("generate_datasets")) %dorng% {
    generate_datasets(type = row$type, d = row$d, D = row$D, N_tot = row$N_tot)
  }

  sim_results <- lapply(seq_along(datasets), function(sim) {
    data <- datasets[[sim]]
    knn_res <- FNN::get.knn(data, k = k)
    nn <- knn_res$nn.index
    knn_geo <- FNN::get.knn(data, k = kwass)

    RABID          <- tryCatch(compute_ABID_ID(data, k = k, nn = nn, raw = TRUE), error = function(e) NA_real_)
    FCI_local      <- tryCatch(compute_local_FCI_fixed_k(data, k = k, centers = 30), error = function(e) NA_real_)
    Wasserstein_geo <- tryCatch(ID_est_graph(data, alpha = alpha, p = 1, k = kwass, knn = knn_geo, lambda = lambda), error = function(e) NA_real_)

    data.frame(sim = sim, RABID = RABID, FCI_local = FCI_local, Wasserstein_geo = Wasserstein_geo)
  })
  sim_df <- do.call(rbind, sim_results)
  all_results[[i]] <- data.frame(row[rep(1, nrow(sim_df)), , drop = FALSE], sim_df,
                                  row.names = NULL, check.names = FALSE)

  saveRDS(do.call(rbind, all_results), "hypersphere_missing_checkpoint.rds")
  message("  -> checkpoint salvato (", i, "/", nrow(grid), " grid point completati)")
}
stopCluster(cl)

hypersphere_missing <- do.call(rbind, all_results)
rownames(hypersphere_missing) <- NULL
saveRDS(hypersphere_missing, "hypersphere_missing.rds")
write.csv(hypersphere_missing, "hypersphere_missing.csv", row.names = FALSE)
message("Salvato: hypersphere_missing.rds/.csv (RABID, FCI_local, Wasserstein_geo su Hypersphere)")
