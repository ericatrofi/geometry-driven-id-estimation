# ================================================================
# Diagnostico: ispeziona i vettori k* (uno per punto, per iterazione)
# restituiti da dadapy return_ids_kstar_binomial() dentro ABIDE, per
# capire se il collasso di varianza a d=3 e la sottostima crescente a
# d alto (torus_d_results.rds: ABIDE sd = 0.03, 2.48, 1.66, 1.41 per
# d = 3,10,30,60) derivano da una selezione di k* degenere.
# Stessa generate_torus/compute_ABIDE di run_torus_d.R, ma qui si
# guarda dentro results[[3]] (kstars) invece di solo results[[1]] (id).
# ================================================================
suppressMessages({ library(reticulate) })

use_python(
  "/Users/erica/Library/CloudStorage/OneDrive-USI/RESEARCH FOLDER/THESIS/Code/venv/bin/python3",
  required = TRUE
)
dp <- import("dadapy")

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

inspect_abide_kstar <- function(data, n_iter = 5, alpha_dthr = 0.01) {
  data_obj <- dp$Data(data)
  data_obj$compute_distances(maxk = as.integer(nrow(data) - 1))
  Dthr <- qchisq(1 - alpha_dthr, df = 1)
  results <- data_obj$return_ids_kstar_binomial(initial_id = NULL, n_iter = as.integer(n_iter), Dthr = Dthr)
  ids     <- py_to_r(results[[1]])
  kstars_list <- py_to_r(results[[3]])   # lista di vettori (uno per punto), uno per iterazione
  list(ids = ids, kstars_list = kstars_list)
}

set.seed(1)
d_values <- c(3, 10, 30, 60)
N_tot <- 5000

for (d in d_values) {
  D <- 2 * d
  data <- generate_torus(N_tot = N_tot, d = d, D = D)
  message(sprintf("=== d = %d (D = %d) ===", d, D))
  res <- tryCatch(inspect_abide_kstar(data), error = function(e) { message("ERRORE: ", e$message); NULL })
  if (is.null(res)) next
  message("  id per iterazione: ", paste(round(res$ids, 3), collapse = " -> "))
  k_final <- res$kstars_list[[length(res$kstars_list)]]
  k_first <- res$kstars_list[[1]]
  cat(sprintf("  k* iniziale (2NN-based): min=%d, median=%.0f, mean=%.1f, max=%d\n",
              min(k_first), median(k_first), mean(k_first), max(k_first)))
  cat(sprintf("  k* finale  (ultima iter): min=%d, median=%.0f, mean=%.1f, max=%d\n",
              min(k_final), median(k_final), mean(k_final), max(k_final)))
  cat(sprintf("  frac. punti con k*=min(=%d): %.1f%%   frac. con k*=max osservato: %.1f%%\n",
              min(k_final), 100 * mean(k_final == min(k_final)),
              100 * mean(k_final == max(k_final))))
  print(quantile(k_final, probs = c(0, .1, .25, .5, .75, .9, 1)))
  cat("\n")
}
