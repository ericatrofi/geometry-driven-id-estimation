# ================================================================
# Esperimento diagnostico piccolo (poche sim), collegato a run_torus_d.R:
# verifica se la sovrastima di FCI locale sul Torus (~2d invece di d,
# vedi torus_d_summary.csv) dipende dal k usato. Ipotesi: con k fisso
# grande (100, usato nell'esperimento principale) il vicinato dei k-NN
# cresce troppo rispetto al raggio di curvatura dei cerchi (=1) quando
# d aumenta, e il fit sferico di FCI (analytical_FCI assume una
# d-sfera, vedi pyFCI/pyFCI/__init__.py) collassa verso 2d. Con k
# piccolo il vicinato resta "piatto" e la stima dovrebbe restare
# vicina a d anche per d alto.
#
# Riusa le stesse funzioni di generate_torus/local_FCI di run_torus_d.R,
# solo con griglia ridotta: d x k, n_sim=5, centers=20 (invece di 30).
# FCI globale (non dipende da k) calcolato una volta per (d, sim) come
# riferimento.
# ================================================================
suppressMessages({
  library(FNN)
  library(dplyr)
  library(reticulate)
})

use_python(
  "/Users/erica/Library/CloudStorage/OneDrive-USI/RESEARCH FOLDER/THESIS/Code/venv/bin/python3",
  required = TRUE
)
Sys.setenv(NUMBA_DISABLE_JIT = "1", NUMBA_NUM_THREADS = "1", NUMBA_THREADING_LAYER = "workqueue")
pyfci <- import("pyFCI", convert = FALSE)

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

compute_FCI_py <- function(data, samples = 1000, use_MC = TRUE) {
  x <- r_to_py(unname(data))
  x_norm <- pyfci$center_and_normalize(x)
  rho <- if (use_MC) pyfci$FCI_MC(x_norm, samples = as.integer(samples)) else pyfci$FCI(x_norm)
  fit <- py_to_r(pyfci$fit_FCI(rho, samples = as.integer(samples)))
  unname(fit[[1]])
}

local_FCI_py <- function(data, center, ks) {
  data <- unname(data); storage.mode(data) <- "double"
  ks <- sort(unique(as.integer(ks)))
  out <- pyfci$local_FCI(reticulate::r_to_py(data), center = as.integer(center - 1L), ks = reticulate::r_to_py(as.list(ks)))
  out <- reticulate::py_to_r(out)
  colnames(out) <- c("k", "radius", "id", "x0", "rmse")
  as.data.frame(out)
}

compute_local_FCI_fixed_k <- function(data, k, centers = 20, center_idx = NULL, aggregation = "mean") {
  N <- nrow(data)
  if (is.null(center_idx)) center_idx <- sample.int(N, min(as.integer(centers), N))
  ids <- vapply(center_idx, function(i) {
    tryCatch(local_FCI_py(data, center = i, ks = k)$id[1], error = function(e) NA_real_)
  }, numeric(1))
  ids <- ids[is.finite(ids) & ids > 0]
  if (!length(ids)) return(NA_real_)
  if (aggregation == "median") median(ids) else mean(ids)
}

# ---------------------------------------------------------------
# Griglia ridotta
# ---------------------------------------------------------------
d_values <- c(3, 10, 30)
k_values <- c(10, 20, 30, 50, 100)
n_sim    <- 5
N_tot    <- 5000
centers  <- 20

set.seed(123)

results <- list()
row_i <- 1
t0 <- Sys.time()

for (d in d_values) {
  D <- 2 * d
  for (sim in 1:n_sim) {
    message(sprintf("d=%d sim=%d/%d", d, sim, n_sim))
    data <- generate_torus(N_tot = N_tot, d = d, D = D)

    # stessi 'centers' punti per tutti i k, cosi' il confronto tra k
    # e' pulito (non e' rumore dovuto a centri diversi)
    center_idx <- sample.int(N_tot, centers)

    FCI_global <- tryCatch(compute_FCI_py(data, samples = 1000, use_MC = TRUE), error = function(e) NA_real_)

    for (k in k_values) {
      FCI_local <- tryCatch(
        compute_local_FCI_fixed_k(data, k = k, centers = centers, center_idx = center_idx),
        error = function(e) NA_real_
      )
      results[[row_i]] <- data.frame(d = d, sim = sim, k = k,
                                      FCI_local = FCI_local, FCI_global = FCI_global)
      row_i <- row_i + 1
    }
  }
}
message("Completato in ", round(difftime(Sys.time(), t0, units = "mins"), 1), " minuti")

res <- do.call(rbind, results)
rownames(res) <- NULL

write.csv(res, "torus_fci_k_diagnostic.csv", row.names = FALSE)

summary_tab <- res %>%
  group_by(d, k) %>%
  summarise(
    mean_FCI_local  = mean(FCI_local, na.rm = TRUE),
    sd_FCI_local    = sd(FCI_local, na.rm = TRUE),
    mean_FCI_global = mean(FCI_global, na.rm = TRUE),
    ratio_local_over_d = mean(FCI_local, na.rm = TRUE) / d,
    .groups = "drop"
  ) %>%
  arrange(d, k)

print(summary_tab, n = 100)
write.csv(summary_tab, "torus_fci_k_diagnostic_summary.csv", row.names = FALSE)
message("Salvato: torus_fci_k_diagnostic.csv / torus_fci_k_diagnostic_summary.csv")
