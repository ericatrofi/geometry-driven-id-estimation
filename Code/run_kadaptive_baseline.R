# ================================================================
# Baseline k-adaptivo (local FCI + ABID + RABID + ABIDE), n_sim=100,
# post-fix (D=d+5 per le Gaussiane, embedding isometrico, resilienza
# tryCatch su ABIDE e local FCI, ABID/RABID con vero k adattivo
# per-punto). Sourcia ID_functions.R per generate_datasets/ABID/RABID/
# ABIDE/local FCI (verificate identiche/equivalenti a quelle prima
# duplicate qui, incluso il floor k=10 di compute_local_FCI_adaptive_k
# -- ID_functions.R aveva ancora il vecchio floor=20, allineato qui).
# Solo run_adaptive_k/run_kstar_comparison restano locali, non sono
# funzioni general-purpose.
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

# NUMBA_DISABLE_JIT deve essere settato PRIMA di importare pyFCI
# (setup_pyfci() non lo fa da solo) -- serve perche' converte i crash
# nativi di numba in eccezioni Python catturabili da tryCatch, il che
# rende sicuro il floor k=10 di compute_local_FCI_adaptive_k.
Sys.setenv(NUMBA_DISABLE_JIT = "1")
source("Code/ID_functions.R")
setup_pyfci()
setup_dadapy()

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

saveRDS(k_adaptive_results, "Results/k_adaptive_results.rds")
write.csv(k_adaptive_results, "Results/k_adaptive_results.csv", row.names = FALSE)
message("Salvato: Results/k_adaptive_results.rds / .csv")

stopCluster(cl)
