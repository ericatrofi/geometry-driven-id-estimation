# ================================================================
# Baseline k-adaptivo (local FCI + ABID + RABID + ABIDE), n_sim=100,
# post-fix (D=d+5 per le Gaussiane, embedding isometrico, resilienza
# tryCatch su ABIDE e local FCI, ABID/RABID con vero k adattivo
# per-punto). Pensato per girare in background via Rscript, quindi
# importa SOLO le funzioni che servono -- non sourcia ID_functions.R /
# ID_K_adaptive.R interi, che contengono codice esplorativo con
# variabili non definite a livello top (avrebbe fermato lo script a
# meta'). Include gia' i fix un tempo applicati a parte da
# run_local_fci_refit.R (floor k=10) e run_abid_rabid_refit.R (k
# vettoriale per-punto invece che k medio scalare) -- entrambi ormai
# ridondanti e rimossi, un run da zero di questo script basta.
# ================================================================
suppressMessages({
  library(MASS)
  library(FNN)
  library(intrinsicDimension)
  library(dplyr)
  library(foreach)
  library(doParallel)
  library(doRNG)
  library(reticulate)
})

use_python(
  "/Users/erica/Library/CloudStorage/OneDrive-USI/RESEARCH FOLDER/THESIS/Code/venv/bin/python3",
  required = TRUE
)
Sys.setenv(NUMBA_NUM_THREADS = "1", NUMBA_THREADING_LAYER = "workqueue", NUMBA_DISABLE_JIT = "1")
dp    <- import("dadapy")
pyfci <- import("pyFCI")

# ---------------------------------------------------------------
# generate_datasets (ID_functions.R, con embedding isometrico D>d
# per le Gaussiane quando Noise=0)
# ---------------------------------------------------------------
generate_datasets <- function(type, d, D = NULL, N_tot, Noise = NULL, seed = NULL) {
  if (is.null(D)) D <- d
  if (is.null(Noise)) Noise <- 0

  if (type == 'Normal') {
    data <- mvrnorm(N_tot, mu = rep(0, d), Sigma = diag(d))
    if (Noise > 0) {
      data <- intrinsicDimension::addNoise(data, D, sd = sqrt(Noise))
    } else if (D > d) {
      data <- cbind(data, matrix(0, nrow = N_tot, ncol = D - d))
      Q <- qr.Q(qr(matrix(rnorm(D * D), D, D)))
      data <- data %*% Q
    }
  } else if (type == 'HyperCube') {
    data <- matrix(runif(N_tot * d), nrow = N_tot, ncol = d)
    if (D > d) data <- cbind(data, matrix(0, nrow = N_tot, ncol = D - d))
    if (Noise > 0) data <- data + matrix(rnorm(N_tot * D, sd = sqrt(Noise)), nrow = N_tot)
  } else if (type == 'HyperBall') {
    data <- intrinsicDimension::hyperBall(N_tot, d = d, n = D, sd = sqrt(Noise))
  } else if (type == 'SwissRoll') {
    data <- intrinsicDimension::swissRoll(N_tot)
  } else if (type == 'Hypersphere') {
    data <- intrinsicDimension::hyperSphere(N_tot, d = d, n = D, sd = sqrt(Noise))
    if (Noise > 0) data <- data + matrix(rnorm(N_tot * D, sd = sqrt(Noise)), nrow = N_tot)
  }
  return(data)
}

# ---------------------------------------------------------------
# ABID / RABID, vectorized with a per-point adaptive k (k can be a
# scalar or a length-N vector -- true point-wise adaptive-k, not an
# average-k approximation). Neighbors are computed once at max(k)
# via FNN::get.knn and truncated per point, same approach as the
# ABID/RABID refit that produced the current k_adaptive_results.rds.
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
  k_is_vector <- length(k) > 1
  if (k_is_vector) stopifnot(length(k) == n_points)
  maxk <- if (k_is_vector) max(k) else k
  if (is.null(nn)) {
    nn_indices <- FNN::get.knn(X, k = maxk)$nn.index
  } else nn_indices <- nn
  vapply(1:n_points, function(i) {
    k_i <- if (k_is_vector) k[i] else k
    abid(X, i = i, k = k_i, nn = nn_indices[i, 1:k_i], raw = raw)
  }, numeric(1))
}

compute_ABID_ID <- function(data, k, nn = NULL, raw = FALSE, aggregation = "mean") {
  local_estimates <- abids_all(data, k = k, nn = nn, raw = raw)
  valid_estimates <- local_estimates[!is.na(local_estimates) & is.finite(local_estimates)]
  if (length(valid_estimates) == 0) return(NA)
  if (aggregation == "median") median(valid_estimates) else mean(valid_estimates)
}

# ---------------------------------------------------------------
# ABIDE (ID_functions.R / ID_K_adaptive.R, con tryCatch di oggi)
# alpha: significativita' del likelihood-ratio test di dadapy per k*.
# Default 0.01 (paper di riferimento) -- il default INTERNO di dadapy
# senza Dthr esplicito e' alpha=1e-6, molto piu' severo. Passa un
# alpha diverso qui se vuoi rifare il run con un'altra soglia.
# ---------------------------------------------------------------
compute_ABIDE <- function(data, n_iter = 5, alpha = 0.01, k = NULL) {
  data_obj <- dp$Data(data)
  data_obj$compute_distances(maxk = as.integer(nrow(data) - 1))
  Dthr <- qchisq(1 - alpha, df = 1)
  results <- tryCatch(
    data_obj$return_ids_kstar_binomial(initial_id = NULL, n_iter = as.integer(n_iter), Dthr = Dthr),
    error = function(e) {
      warning("compute_ABIDE: binomial fit failed (", conditionMessage(e), ") -- NA for this dataset")
      NULL
    }
  )
  if (is.null(results)) {
    n_out <- as.integer(n_iter) + 1L
    return(list(
      id = rep(NA_real_, n_out), id_last = NA_real_,
      id_err = rep(NA_real_, n_out),
      k_star = matrix(NA_real_, nrow = n_out, ncol = nrow(data))
    ))
  }
  list(
    id = results[[1]],
    id_last = if (length(results[[1]]) == 0) NA_real_ else tail(results[[1]], 1),
    id_err = results[[2]],
    k_star = results[[3]]
  )
}

# ---------------------------------------------------------------
# local FCI (ID_functions.R, con tryCatch di oggi)
# ---------------------------------------------------------------
local_FCI_py <- function(data, center, ks) {
  data <- unname(data); storage.mode(data) <- "double"
  ks <- sort(unique(as.integer(ks)))
  out <- pyfci$local_FCI(reticulate::r_to_py(data), center = as.integer(center - 1L), ks = reticulate::r_to_py(as.list(ks)))
  out <- reticulate::py_to_r(out)
  colnames(out) <- c("k", "radius", "id", "x0", "rmse")
  as.data.frame(out)
}

compute_local_FCI_adaptive_k <- function(data, k_star_vec, centers = 30, center_idx = NULL,
                                          aggregation = c("mean", "median")) {
  aggregation <- match.arg(aggregation)
  N <- nrow(data)
  stopifnot(length(k_star_vec) == N)
  if (is.null(center_idx)) center_idx <- sample.int(N, min(as.integer(centers), N))
  k_used <- as.integer(k_star_vec[center_idx])
  # floor abbassato a 10 (era 20) per un test: con NUMBA_DISABLE_JIT i
  # crash nativi di pyFCI dovrebbero convertirsi in eccezioni Python
  # normali, catturabili da tryCatch, quindi il floor alto potrebbe non
  # servire piu' -- se il test qui sotto crasha comunque, si torna a 20.
  k_used <- pmax(10L, pmin(k_used, N))
  ids <- vapply(seq_along(center_idx), function(j) {
    tryCatch(local_FCI_py(data, center = center_idx[j], ks = k_used[j])$id[1], error = function(e) NA_real_)
  }, numeric(1))
  valid <- is.finite(ids) & ids > 0
  # k_mean: media del k EFFETTIVAMENTE usato (floor a 20 incluso), sui centri
  # con fit riuscito -- diverso dal k_current generico riportato altrove,
  # che ha il suo floor a 10 e non riflette il k reale di local FCI
  k_mean <- if (any(valid)) mean(k_used[valid]) else NA_real_
  id_est <- if (!any(valid)) NA_real_ else if (aggregation == "median") median(ids[valid]) else mean(ids[valid])
  list(id = id_est, k_mean = k_mean)
}

# ---------------------------------------------------------------
# run_adaptive_k / run_kstar_comparison (ID_K_adaptive.R, versione
# fixata di oggi: vettore k_star per local FCI, tryCatch su ABIDE)
# ---------------------------------------------------------------
run_adaptive_k <- function(data, estimators, alpha = 0.01, iter = 5) {
  Dthr <- qchisq(1 - alpha, df = 1)
  data_obj <- dp$Data(coordinates = data)
  maxk <- as.integer(min(nrow(data) - 1, 500))
  data_obj$compute_distances(maxk)
  data_obj$compute_id_2NN()
  data_obj$compute_kstar(Dthr = Dthr)

  id_init <- py_to_r(data_obj$intrinsic_dim)
  kstar_vec_init <- py_to_r(data_obj$kstar)
  k_init <- as.integer(mean(kstar_vec_init, na.rm = TRUE))

  results <- lapply(estimators, function(est) {
    if (est == "ABIDE") {
      result <- tryCatch(
        compute_ABIDE(data, n_iter = iter, alpha = alpha),
        error = function(e) {
          cat("Warning: ABIDE failed —", conditionMessage(e), "— returning NA for this run\n")
          list(id = rep(NA_real_, iter + 1), k_star = matrix(NA_real_, nrow = iter + 1, ncol = 1))
        }
      )
      return(data.frame(
        estimator = est, iter = 0:iter, id_star = result$id,
        k_mean_star = sapply(seq_len(nrow(result$k_star)), function(i) as.integer(mean(result$k_star[i, ], na.rm = TRUE)))
      ))
    }

    cat("Running estimator:", est, "\n")
    k_current <- k_init; k_star_vec_cur <- kstar_vec_init; id_current <- id_init
    ids_history <- numeric(iter + 1); kmean_history <- numeric(iter + 1)
    ids_history[1] <- id_current; kmean_history[1] <- k_current

    for (i in seq_len(iter)) {
      k_report <- NULL  # per local FCI: k medio REALMENTE usato (floor 10)
      if (est == "local FCI") {
        fci_res <- compute_local_FCI_adaptive_k(data, k_star_vec = k_star_vec_cur, centers = 30, aggregation = "mean")
        id_new <- fci_res$id
        k_report <- fci_res$k_mean
      } else {
        # per-point adaptive k (k_star_vec_cur, raw/unfloored, straight from
        # dadapy) -- not k_current, which is only the mean used for display
        id_new <- tryCatch(
          compute_ABID_ID(data, k = k_star_vec_cur, raw = (est == "RABID"), aggregation = "mean"),
          error = function(e) NA_real_
        )
      }
      id_new <- as.numeric(id_new)
      if (is.na(id_new) || is.nan(id_new) || id_new <= 0) id_new <- id_current

      data_obj$set_id(id_new)
      data_obj$compute_kstar(Dthr = Dthr)
      k_star_vec <- py_to_r(data_obj$kstar)
      k_current <- as.integer(mean(k_star_vec, na.rm = TRUE))
      k_current <- min(k_current, maxk); k_current <- max(k_current, 10)
      k_display <- if (!is.null(k_report) && !is.na(k_report)) as.integer(round(k_report)) else k_current

      cat("Iteration:", i, "| ID:", round(id_new, 4), "| k:", k_display, "\n")
      id_current <- id_new; k_star_vec_cur <- k_star_vec
      ids_history[i + 1] <- id_current; kmean_history[i + 1] <- k_display
    }
    data.frame(estimator = est, iter = 0:iter, id_star = ids_history, k_mean_star = kmean_history)
  })
  result_df <- do.call(rbind, results)
  rownames(result_df) <- NULL
  result_df
}

run_kstar_comparison <- function(grid, n_sim, n_iter = 5, estimators, alpha = 0.01,
                                  checkpoint_file = NULL) {
  all_results <- list()
  for (i in 1:nrow(grid)) {
    message("Grid point ", i, " / ", nrow(grid))
    row <- grid[i, ]
    D <- if ("D" %in% names(row)) row$D else row$d

    datasets <- foreach(sim = 1:n_sim, .combine = list, .multicombine = TRUE,
      .packages = c("MASS", "intrinsicDimension"), .export = c("generate_datasets")) %dorng% {
      generate_datasets(type = row$type, d = row$d, D = D, N_tot = row$N_tot,
                         Noise = ifelse("Noise" %in% names(row), row$Noise, 0))
    }

    sim_results <- lapply(seq_along(datasets), function(sim) {
      data <- datasets[[sim]]
      tot_res <- run_adaptive_k(data = data, estimators = estimators, alpha = alpha, iter = n_iter)
      tot_res %>% filter(iter == n_iter) %>% mutate(sim = sim) %>% select(estimator, id_star, k_mean_star, sim)
    })
    sim_df <- do.call(rbind, sim_results)
    all_results[[i]] <- data.frame(row[rep(1, nrow(sim_df)), , drop = FALSE], sim_df,
                                    row.names = NULL, check.names = FALSE)

    # checkpoint incrementale -- se il processo crasha (es. segfault non
    # catturabile), i grid point gia' completati non vengono persi
    if (!is.null(checkpoint_file)) {
      saveRDS(do.call(rbind, all_results), checkpoint_file)
      message("  -> checkpoint salvato (", i, "/", nrow(grid), " grid point completati)")
    }
  }
  result_df <- do.call(rbind, all_results)
  rownames(result_df) <- NULL
  result_df
}

# ---------------------------------------------------------------
# Griglia -- identica a ID_K_adaptive.R righe 341-358 (D = d+5)
# ---------------------------------------------------------------
sigma_noise <- 10^(-(seq(4, 1, -1)))
grid_d <- expand.grid(type = "Normal", d = c(3, 6, 10, 20, 30, 60),
                       N_tot = 5000, Noise = 0, scenario = "vary_d")
grid_d$D <- grid_d$d + 5

grid_N <- expand.grid(type = "Normal", d = 5,
                       N_tot = c(500, 1000, 2000, 3000, 5000),
                       Noise = 0, scenario = "vary_N")
grid_N$D <- grid_N$d + 5

grid_noise <- expand.grid(type = "Normal", d = 5,
                           N_tot = 5000, Noise = sigma_noise, scenario = "vary_noise")
grid_noise$D <- grid_noise$d + 5

grid <- rbind(grid_d, grid_N, grid_noise)

# ---------------------------------------------------------------
# Cluster parallelo (solo per la Fase 1 di run_kstar_comparison,
# generazione dataset -- la Fase 2 stimatori resta sequenziale)
# ---------------------------------------------------------------
cores <- parallel::detectCores()
cl <- makeCluster(max(cores - 4, 1))
registerDoParallel(cl)

set.seed(123)
registerDoRNG(123)
n_sim <- 50
estimators <- c("local FCI", "ABID", "RABID", "ABIDE")
alpha <- 0.01  # paper di riferimento -- cambia qui per un run con alpha diverso

message("=== Avvio baseline k-adaptivo, n_sim=", n_sim, ", alpha=", alpha, " ===")
t0 <- Sys.time()
k_adaptive_results <- run_kstar_comparison(grid, n_sim = n_sim, n_iter = 5,
                                            estimators = estimators, alpha = alpha,
                                            checkpoint_file = "k_adaptive_results_checkpoint.rds")
message("=== Completato in ", round(difftime(Sys.time(), t0, units = "mins"), 1), " minuti ===")

saveRDS(k_adaptive_results, "k_adaptive_results.rds")
write.csv(k_adaptive_results, "k_adaptive_results.csv", row.names = FALSE)
message("Salvato: k_adaptive_results.rds / .csv")

stopCluster(cl)
