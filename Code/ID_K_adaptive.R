# ==================================
# ADAPTIVE K BIDE FUNCTIONS
# ==================================
library(reticulate)

use_python("/Users/erica/Library/CloudStorage/OneDrive-USI/RESEARCH FOLDER/THESIS/Code/venv/bin/python3", 
           required = TRUE) #specify python virtual environment
py_config()

# python libraries for ABIDE
dp <- import("dadapy")
sp <- import("scipy")
np <- import("numpy")

# alpha: soglia di significativita' del likelihood-ratio test usato da
# dadapy per k* (rigetto dell'ipotesi di densita' costante). Default 0.01
# come nel paper di riferimento -- il default INTERNO di dadapy senza
# Dthr esplicito e' alpha=1e-6, molto piu' severo. Dthr = qchisq(1-alpha, df=1).
compute_ABIDE <- function(data, n_iter = 5, alpha = 0.01, k = NULL) {
    # Import dadapy Data class
    data_obj <- dp$Data(data)

    # distances
    data_obj$compute_distances(maxk = as.integer(nrow(data) - 1))
    Dthr <- qchisq(1 - alpha, df = 1)

    #compute ABIDE
    # il fit binomiale di dadapy (scipy curve_fit sotto il cofano) a volte
    # non converge su certi dataset ("Optimal parameters not found") --
    # senza tryCatch questo fa esplodere l'intera run_kstar_comparison/
    # abide_comparison per un singolo draw sfortunato su n_sim.
    results <- tryCatch(
      data_obj$return_ids_kstar_binomial(
        initial_id = NULL,
        n_iter = as.integer(n_iter),
        Dthr = Dthr
      ),
      error = function(e) {
        warning("compute_ABIDE: binomial fit failed (", conditionMessage(e), ") -- NA for this dataset")
        NULL
      }
    )
    if (is.null(results)) {
      n_out <- as.integer(n_iter) + 1L
      return(list(
        id      = rep(NA_real_, n_out),
        id_last = NA_real_,
        id_err  = rep(NA_real_, n_out),
        k_star  = matrix(NA_real_, nrow = n_out, ncol = nrow(data))
      ))
    }
    return(list(
    id     = results[[1]],
    id_last = if (length(results[[1]]) == 0) NA_real_ else tail(results[[1]], 1),
    id_err = results[[2]],
    k_star = results[[3]]
  ))
}

data = mvrnorm(1000, mu = rep(0, 20), Sigma = diag(20))
compute_ABIDE(data, n_iter = 5)[[2]]
results <- data_obj$compute_id_binomial_k(k = 10, r =NULL)


abide_comparison <- function(grid, n_sim, n_iter = 5) {

  # pre-alloca lista risultati
  all_results <- vector("list", nrow(grid) * n_sim)
  idx <- 1
  
  for (i in 1:nrow(grid)) {
    message("Running grid point ", i, " out of ", nrow(grid))
    
    row <- grid[i, ]
    D   <- if ("D" %in% names(row)) row$D else row$d

    # ── FASE 1: parallelo ─────────────────────────────────────────────────
    datasets <- foreach(sim = 1:n_sim,
      .combine      = list,
      .multicombine = TRUE,
      .packages     = c("MASS", "intrinsicDimension"),
      .export       = c("generate_datasets", "addNoise")) %dorng% {

      generate_datasets(
        type  = row$type,
        d     = row$d,
        D     = D,
        N_tot = row$N_tot,
        Noise = ifelse("Noise" %in% names(row), row$Noise, 0)
      )
    }

    # ── FASE 2: sequenziale ABIDE ─────────────────────────────────────────
    for (sim in seq_along(datasets)) {

      res <- compute_ABIDE(datasets[[sim]], n_iter = n_iter)
      
      # salva riga come lista, non rbind
      all_results[[idx]] <- data.frame(
        row,
        sim          = sim,
        ABIDE_id     = res$id[length(res$id)],
        ABIDE_id_err = res$id_err[length(res$id_err)],
        ABIDE_k_star = res$k_star[length(res$k_star)]
      )
      idx <- idx + 1
      
      # libera memoria dopo ogni stima
      rm(res)
      gc()
    }
    rm(datasets)
    gc()
  }
  do.call(rbind, all_results)
}

estimators_function(data, alpha = 3, k = k, estimators = "local FCI")
data <- mvrnorm(1000, mu = rep(0, 20), Sigma = diag(20))
run_adaptive_k_id(data, estimator = "ABID", n_iter = 5)

data_obj <- dp$Data(data)
data_obj$compute_distances(maxk = as.integer(nrow(data) - 1))
data_obj$set_id(intrinsic_dim)
data_obj$compute_id_2NN()
data_obj$compute_kstar()
id_current  <- py_to_r(data_obj$intrinsic_dim)
err_current <- py_to_r(data_obj$intrinsic_dim_err)

k = as.integer(median(py_to_r(data_obj$kstar)))
nn_idx <- py_to_r(data_obj$dist_indices)[, 2:k, drop = FALSE] + 1L  # +1 since R 1-indexed
nn_idx2 <- FNN::get.knn(data, k = k)$nn.index
as.integer(nn_idx)
typeof(nn_idx)
typeof(nn)
str(nn_idx)
str(nn)
local_FCI(data, center = 1, k = k, nn = nn_idx) 
estimators_function(data, alpha = 3, k = k, nn = nn_idx, estimators = c("local FCI"))
compute_ABID_ID(data, k = , aggregation = "mean") 



run_adaptive_k <- function(data, estimators, alpha = 0.01, iter = 5) {
  "
  Run adaptive k selection for specified estimators
  Uses ABIDE kstar to select k adaptively
  Args:
    data: input data matrix
    estimators: vector of estimator names to run
    alpha: significativita' del likelihood-ratio test di dadapy per k*
      (default 0.01 come nel paper di riferimento -- passalo esplicito
      se vuoi cambiarlo, es. per un test di sensitivita')
    max_iter: maximum number of iterations for adaptive k selection
  "
  Dthr <- qchisq(1 - alpha, df = 1)
  # ============================================================
  # 1. DATA_OBJ: calcolato UNA VOLTA SOLA
  # ============================================================
  data_obj <- dp$Data(coordinates = data)
  maxk = as.integer(min(nrow(data) - 1, 500))
  data_obj$compute_distances(maxk)

  data_obj$compute_id_2NN()
  data_obj$compute_kstar(Dthr = Dthr)

  id_init <- py_to_r(data_obj$intrinsic_dim)
  kstar_vec_init <- py_to_r(data_obj$kstar)  # vettore completo, uno per punto
  k_init  <- as.integer(mean(kstar_vec_init, na.rm = TRUE))
  dist_indices <- py_to_r(data_obj$dist_indices) + 1L  # +1 since R 1-indexed
  # ========================================
  # 2. ADAPTIVE ITERATION FOR EACH ESTIMATOR
  # ========================================
  results <- lapply(estimators, function(est) {

    if (est == "ABIDE") {
      result   <- tryCatch(
        compute_ABIDE(data, n_iter = iter, alpha = alpha), error = function(e) {
      cat("Warning: ABIDE failed —", conditionMessage(e), "— returning NA for this run\n")
      list(id = rep(NA_real_, iter + 1), k_star = matrix(NA_real_, nrow = iter + 1, ncol = 1))
    }
  )
  return(data.frame(
    estimator   = est,
    iter        = 0:iter,
    id_star     = result$id,
    k_mean_star = sapply(seq_len(nrow(result$k_star)), function(i) {
      as.integer(mean(result$k_star[i, ], na.rm = TRUE))
    })
  ))
    }
    
    cat("Running estimator:", est, "\n")
    k_current      <- k_init
    k_star_vec_cur <- kstar_vec_init   # vettore per-punto, per local FCI
    id_current     <- id_init

    ids_history <- numeric(iter + 1)
    kmean_history <- numeric(iter + 1)
    ids_history[1] <- id_current
    kmean_history[1] <- k_current

    for (i in seq_len(iter)) {
      # Extract ID estimate based on estimator
      k_report <- NULL  # per local FCI: k medio REALMENTE usato (floor 20),
                         # diverso dal k_current generico (floor 10) riportato
                         # per gli altri stimatori
      if (est == "local FCI") {
        # ogni centro campionato usa il proprio k_star (non la media globale)
        fci_res <- compute_local_FCI_adaptive_k(data, k_star_vec = k_star_vec_cur,
                                                centers = 30, aggregation = "mean")
        id_new <- fci_res$id
        k_report <- fci_res$k_mean
      } else {
        nn_indices <- dist_indices[, 2:k_current, drop = FALSE]
        if (est == "ABID") {
          id_new <- compute_ABID_ID(data, k = k_current, nn = nn_indices, raw = FALSE, aggregation = "mean")
        } else if (est == "RABID") {
          id_new <- compute_ABID_ID(data, k = k_current, nn = nn_indices, raw = TRUE, aggregation = "mean")
        }
      }
      id_new = as.numeric(id_new)

      if (is.na(id_new) || is.nan(id_new) || id_new <= 0) {
        cat("Warning:", est, "iter", i, "— invalid id:", id_new,
            "— keeping previous id:", id_current, "\n")
        id_new <- id_current   # keep previous id
      }
      # update data object with new ID and compute new kstar
      data_obj$set_id(id_new)
      data_obj$compute_kstar(Dthr = Dthr)
      k_star_vec = py_to_r(data_obj$kstar)
      k_current <- as.integer(mean(k_star_vec, na.rm = TRUE))
      k_current <- min(k_current, maxk)
      k_current <- max(k_current, 10)    # Ensure k does not go below a reasonable minimum
      k_display <- if (!is.null(k_report) && !is.na(k_report)) as.integer(round(k_report)) else k_current

       cat("Iteration:", i, "| ID:", round(id_new, 4), "| k:", k_display, "\n")

      id_current     <- id_new # update current ID for next iteration
      k_star_vec_cur <- k_star_vec  # update per-point vector for next iteration

      ids_history[i + 1]    <- id_current
      kmean_history[i + 1] <- k_display
    }
      data.frame(
      estimator = est,
      iter = 0:iter,
      id_star = ids_history,
      k_mean_star = kmean_history
    )
  })

  # Combina tutti gli estimatori in un unico data.frame
  result_df <- do.call(rbind, results)
  rownames(result_df) <- NULL
  
  return(result_df)
}

for (alpha_val in alphas_to_test) {
  cat("Alpha:", alpha_val, "\n")
  result <- run_adaptive_k(
    data, 
    estimators = "local FCI", 
    iter = 2,
    alpha = alpha_val  # ← VARIA ALPHA
  )
  
  final_k <- result$k_mean_star[result$iter == max(result$iter)]
  cat("  Final k:", final_k, "\n\n")
}


data <- generate_datasets(type = "Hyper", d = 20, D = 40, N_tot = 5000)
system.time(res <- run_adaptive_k(data, estimators = c("local FCI"), iter = 5))


N = c(1000, 5000)
res <- lapply(N, function(n) {
  cat ("Running simulation for N =", n, "\n")
  data <- generate_datasets(type = "Normal", d = 30, D = 30, N_tot = n)
  run_adaptive_k(data, estimators = c("local FCI", "ABID", "RABID"), iter = 10)
})


data_test <- generate_datasets(type = "Normal", d = 5, D = 20, N_tot = 5000)
res <- run_adaptive_k(data_test, estimators = c("local FCI"), iter = 5)



run_kstar_comparison <- function(grid, n_sim, n_iter = 5, estimators, alpha = 0.01) {

  all_results <- vector("list", nrow(grid) * n_sim * length(estimators))
  all_results <- lapply(1:nrow(grid), function(i) {
    message("Grid point ", i)
    row <- grid[i, ]
    D   <- if ("D" %in% names(row)) row$D else row$d

    #generate datasets 
    datasets <- foreach(sim = 1:n_sim,
      .combine      = list,
      .multicombine = TRUE,
      .packages     = c("MASS", "intrinsicDimension"),
      .export       = c("generate_datasets", "addNoise")) %dorng% {

      generate_datasets(
        type  = row$type,
        d     = row$d,
        D     = D,
        N_tot = row$N_tot,
        Noise = ifelse("Noise" %in% names(row), row$Noise, 0)
      )
    }

     # Processa simulazioni
    sim_results <- lapply(seq_along(datasets), function(sim) {
      data <- datasets[[sim]]

      if (!inherits(data, "numpy.ndarray")) {
        data <- np$array(data, dtype = "float64")
      }
      tot_res <- run_adaptive_k(
        data = data,
        estimators = estimators,
        alpha = alpha,
        iter = n_iter
      )
      
      # Estrai finale e aggiungi row/sim info
      final_res <- tot_res %>%
        filter(iter == n_iter) %>%
        mutate(sim = sim) %>%
        select(estimator, id_star, k_mean_star, sim)
      
      return(final_res)
    })
   
    # Combina simulazioni per questo grid point
    sim_df <- do.call(rbind, sim_results)
    data.frame(
    row[rep(1, nrow(sim_df)), , drop = FALSE],
    sim_df,
    row.names = NULL,
    check.names = FALSE
)
  })
  
  # Combina tutti grid points
  result_df <- do.call(rbind, all_results)
  rownames(result_df) <- NULL
  
  return(result_df)
}


# Comparison ============================================
# Gaussiane ora embedded in D = d + 5 (non D = d), stessa convenzione
# usata nel resto della tesi per le Normal.
sigma_noise <- 10^(-(seq(4, 1, -1) ))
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

# NOTA: rimossi qui i run duplicati che c'erano prima (k_adaptive_noise_res,
# localfci_kadaptive, results_abid_rabid) -- erano tutti ricalcoli della
# stessa cosa gia' contenuta in k_adaptive_results sotto, e la riga che
# ricaricava k_adaptive_results da disco (sovrascrivendo il run fresco)
# e' stata tolta: ora si usa sempre il risultato appena calcolato.
set.seed(123)
registerDoRNG(123)

estimators <- c("local FCI", "ABID", "RABID", "ABIDE")
k_adaptive_results <- run_kstar_comparison(grid, n_sim = n_sim, n_iter = 5, estimators = estimators)

k_adaptive_results <- readRDS("Code/k_adaptive_results.rds")
# n_sim reale dai dati caricati (50), non quello usato per l'run originale
# (5, riga sopra) -- altrimenti le errorbar sotto usano sqrt(5) invece di
# sqrt(50) e vengono ~3x troppo larghe
n_sim <- length(unique(k_adaptive_results$sim))
View(k_adaptive_results)

k_adaptive_results <- k_adaptive_results %>%
  mutate(estimator = recode(
    estimator,
    "local FCI" = "FCI (local)"
  ))

# est_order/est_labels: definiti qui (non erano nello script, solo
# residui in memoria da altre sessioni) cosi' i plot sotto (kstar_d_plot
# e gemelli) girano anche a R pulito. Solo i 4 stimatori di questo
# esperimento -- niente Wasserstein/FCI globale qui.
est_order <- c("ABID", "RABID", "ABIDE", "FCI (local)")
est_labels <- c("ABID" = "ABID", "RABID" = "RABID", "ABIDE" = "ABIDE",
                 "FCI (local)" = "FCI (local)", "Ground Truth" = "True d")

# summaries for the varying d scenario
summary_kstar_d <- k_adaptive_results %>%
  filter(scenario == "vary_d") %>%
  mutate(estimator = factor(estimator, levels = est_order))%>%
  group_by(estimator, d) %>%
  summarise(
    id_star_mean = mean(id_star, na.rm = TRUE),
    id_star_sd = sd(id_star, na.rm = TRUE),
    k_mean_star_mean = as.integer(mean(k_mean_star, na.rm = TRUE)),
    k_mean_star_sd = sd(k_mean_star, na.rm = TRUE)
  )


View(summary_kstar_d)
d_values = c(3, 6, 10, 20, 30, 60)

kstar_d_plot <- ggplot(summary_kstar_d, aes(x = d, y = id_star_mean, color = estimator, linetype = estimator)) +
  geom_line(linewidth = 0.6) +
  geom_point(size = 1) +
  geom_errorbar(
    aes(ymin = id_star_mean - 1.96 * id_star_sd / sqrt(n_sim), 
        ymax = id_star_mean + 1.96 * id_star_sd / sqrt(n_sim)), 
    width = 1, linewidth = 0.2
  ) +
  # color e linetype DENTRO aes()
  geom_line(aes(y = d, color = "Ground Truth", linetype = "Ground Truth"), linewidth = 0.6) +
  labs(
    x = "d",
   y = expression(paste("Mean ", hat(d))),
    color = NULL,
    linetype = NULL
  ) +
  id_scale_color(breaks = names(est_labels), labels = est_labels) +
  id_scale_linetype(breaks = names(est_labels), labels = est_labels) +
  scale_x_continuous(breaks = d_values, labels = d_values) +
  scale_y_continuous(breaks = d_values, labels = d_values) +
  theme_bw() +
  theme(
    aspect.ratio      = 1, 
    legend.position   = "bottom",
    plot.background   = element_rect(fill = "transparent", color = NA),
    panel.background  = element_rect(fill = "white", color = NA),
    legend.background = element_rect(fill = "transparent", color = NA),
    legend.key        = element_rect(fill = "transparent", color = NA)
  )

ggsave("kstar_d_compar2.png", plot = kstar_d_plot, path = "Images", bg = "transparent")

# Summary for varying N scenario
summary_kstar_N <- k_adaptive_results %>%
  filter(scenario == "vary_N") %>%
  mutate(estimator = factor(estimator, levels = est_order))%>%
  group_by(estimator, N_tot) %>%
  summarise(
    id_star_mean = mean(id_star, na.rm = TRUE),
    id_star_sd = sd(id_star, na.rm = TRUE),
    k_mean_star_mean = as.integer(mean(k_mean_star, na.rm = TRUE)),
    k_mean_star_sd = sd(k_mean_star, na.rm = TRUE)
  )

View(summary_kstar_N)

N_tot_values <- c(500, 1000, 2000, 3000, 5000)
d = 5
kstar_plot_N <- ggplot(
  summary_kstar_N, 
  aes(x = N_tot, y = id_star_mean, color = estimator, linetype = estimator)
) +
  geom_line(linewidth = 0.6) +
  geom_point(size = 1, show.legend = FALSE) +
  geom_errorbar(
    aes(ymin = id_star_mean - 1.96 * id_star_sd / sqrt(n_sim), 
        ymax = id_star_mean + 1.96 * id_star_sd / sqrt(n_sim)), 
    width = 0.03, linewidth = 0.2, show.legend = FALSE
  ) +
  geom_line(aes(y = d, color = "Ground Truth", linetype = "Ground Truth"), linewidth = 0.6) +
  labs(
    x = "N",
    y = expression(paste("Mean ", hat(d)))
  ) +
  id_scale_color(name = NULL, breaks = names(est_labels), labels = est_labels) +
  id_scale_linetype(name = NULL, breaks = names(est_labels), labels = est_labels) +
  scale_x_log10(breaks = N_tot_values, labels = N_tot_values) +
  theme_bw() +
  theme(
    aspect.ratio      = 1, 
    legend.position   = "bottom",
    plot.background   = element_rect(fill = "transparent", color = NA),
    panel.background  = element_rect(fill = "white", color = NA),
    legend.background = element_rect(fill = "transparent", color = NA),
    legend.key        = element_rect(fill = "transparent", color = NA)
  )

ggsave("kstar_N_compar2.png", plot = kstar_plot_N, path = "Images", width = 10, height = 6, bg = "transparent")

# summary for varying noise scenario -- gia' dentro k_adaptive_results
# (scenario "vary_noise" fa parte di grid), niente da ricalcolare
k_adap_noise_results_summary <- k_adaptive_results %>%
  filter(scenario == "vary_noise") %>%
  mutate(estimator = factor(estimator, levels = est_order))%>%
  group_by(estimator, Noise) %>%
  summarise(
    id_star_mean = mean(id_star, na.rm = TRUE),
    id_star_sd = sd(id_star, na.rm = TRUE),
    k_mean_star_mean = as.integer(mean(k_mean_star, na.rm = TRUE)),
    k_mean_star_sd = sd(k_mean_star, na.rm = TRUE)
  )

kstar_plot_noise <- ggplot(
  k_adap_noise_results_summary, 
  aes(x = Noise, y = id_star_mean, color = estimator, linetype = estimator) # Aggiunto linetype globale
) +
  geom_line(linewidth = 0.6) +
  geom_point(size = 1, show.legend = FALSE) + # Disattiva il punto nella legenda
  geom_errorbar(
    aes(ymin = id_star_mean - 1.96 * id_star_sd / sqrt(n_sim), 
        ymax = id_star_mean + 1.96 * id_star_sd / sqrt(n_sim)), 
    width = 0.1, linewidth = 0.2, show.legend = FALSE
  ) +
  geom_line(aes(y = d, color = "Ground Truth", linetype = "Ground Truth"), linewidth = 0.6) +
  labs(
    x = expression(sigma[epsilon]),
   y = expression(paste("Mean ", hat(d)))
  ) +
  scale_x_log10(
    breaks = sigma_noise,
    labels = scales::trans_format("log10", scales::math_format(10^.x))
  ) + 
  scale_y_continuous(breaks = c(4,5,6,8,10,12, 14), labels = c(4,5,6,8,10,12, 14)) +
  # Nome esplicitamente identico (NULL) per entrambe le scale
  id_scale_color(name = NULL, breaks = names(est_labels), labels = est_labels) +
  id_scale_linetype(name = NULL, breaks = names(est_labels), labels = est_labels) +
  theme_bw() +
  theme(
    aspect.ratio      = 1, 
    legend.position   = "bottom",
    plot.background   = element_rect(fill = "transparent", color = NA),
    panel.background  = element_rect(fill = "white", color = NA),
    legend.background = element_rect(fill = "transparent", color = NA),
    legend.key        = element_rect(fill = "transparent", color = NA)
  )

ggsave("kstar_noise_compar2.png", plot = kstar_plot_noise, path = "Images", width = 10, height = 6, bg = "transparent")

# guides="collect" fonde le tre legende (stessa scale_color_manual in
# tutti e tre) in una sola, posizionata sotto l'intera figura invece
# che ripetuta/a destra in ciascun pannello
combined_kstar_plot <- (kstar_d_plot + kstar_plot_N + kstar_plot_noise) +
  patchwork::plot_layout(guides = "collect") +
  patchwork::plot_annotation(theme = theme(
    plot.background = element_rect(fill = "transparent", color = NA)
  )) &
  theme(legend.position = "right")
ggsave("combined_kstar_compar2.png", plot = combined_kstar_plot, path = "Images", width = 15, height = 5, bg = "transparent")


# ============
#3 plots: kmean with respect to d, N, noise
k_breaks <- setdiff(names(est_labels), "Ground Truth")
kmean_d <- ggplot(summary_kstar_d, aes(x = d, y = k_mean_star_mean, color = estimator)) +
  geom_line(size = 0.6) +
  geom_point(size = 1.5) +
  geom_errorbar(aes(ymin = k_mean_star_mean - k_mean_star_sd , ymax = k_mean_star_mean +  k_mean_star_sd ), 
                width = 0.5 , linewidth = 0.6) +
  labs(
    x = "d",
    y = expression(bar(k*"*")),
    color = NULL
  ) +
  id_scale_color(name = NULL, labels = est_labels) +
  scale_x_continuous(breaks = d_values, labels = d_values) +
  scale_y_continuous(breaks = c(5,seq(10, 300, by = 15))) +
  theme_bw() +
  theme(aspect.ratio = 1, legend.position = "none") +
  theme(
    plot.background   = element_rect(fill = "transparent", color = NA),
    panel.background  = element_rect(fill = "white", color = NA),
    legend.background = element_rect(fill = "transparent", color = NA),
    legend.key        = element_rect(fill = "transparent", color = NA)
  )


kmean_N <- ggplot(summary_kstar_N, aes(x = N_tot, y = k_mean_star_mean, color = estimator)) +
  geom_line(size = 0.6) +
  geom_point(size = 1.5) +
  geom_errorbar(aes(ymin = k_mean_star_mean - k_mean_star_sd , ymax = k_mean_star_mean +  k_mean_star_sd),
                width = 0.03 , linewidth = 0.6) +
  labs(
    x = "N",
    y = expression(bar(k*"*")),
    color = NULL
  ) +
  id_scale_color(name = NULL, labels = est_labels) +
  scale_x_log10(breaks = N_tot_values, labels = N_tot_values) +
  theme_bw() +
  theme(aspect.ratio = 1, legend.position = "none") +
  theme(
    plot.background   = element_rect(fill = "transparent", color = NA),
    panel.background  = element_rect(fill = "white", color = NA),
    legend.background = element_rect(fill = "transparent", color = NA),
    legend.key        = element_rect(fill = "transparent", color = NA)
  )

kmean_noise <- ggplot(k_adap_noise_results_summary, aes(x = Noise, y = k_mean_star_mean, color = estimator)) +
  geom_line(size = 0.6) +
  geom_point(size = 1.5) +
  geom_errorbar(aes(ymin = k_mean_star_mean - k_mean_star_sd , ymax = k_mean_star_mean +  k_mean_star_sd), 
                width = 0.05 , linewidth = 0.6) +
  labs(
    x = expression(sigma[epsilon]),
    y = expression(bar(k*"*")),
    color = NULL ) +
  id_scale_color(name = NULL, labels = est_labels) +
  scale_x_log10(
    breaks = sigma_noise,
    labels = scales::trans_format("log10", scales::math_format(10^.x))
  ) +
  theme_bw() +
  theme(aspect.ratio = 1, legend.position = "none") +
  theme(
    plot.background   = element_rect(fill = "transparent", color = NA),
    panel.background  = element_rect(fill = "white", color = NA),
    legend.background = element_rect(fill = "transparent", color = NA),
    legend.key        = element_rect(fill = "transparent", color = NA)
  )

combined_kmean_plot <- (kmean_d + kmean_N + kmean_noise) +
  patchwork::plot_layout(guides = "collect") +
  patchwork::plot_annotation(theme = theme(
    plot.background = element_rect(fill = "transparent", color = NA)
  )) &
  theme(legend.position = "none")
ggsave("combined_kmean_compar2.png", plot = combined_kmean_plot, path = "Images", width = 15, height = 5, bg = "transparent")


# ================================================================
# Coppie impilate per scenario: ID-estimate + k-mean condividono lo
# STESSO asse x (d, N o Noise) -- qui SI' un solo asse x comune (a
# differenza di swissroll/torus dove N e d erano grandezze diverse).
# Titolo asse x tolto dal pannello sopra (ID-estimate), tenuto solo su
# quello sotto (k-mean); margini stretti per ridurre lo spazio tra i
# due. Legenda: plot_layout(guides="collect") qui NON fonde le due
# (restano duplicate, causa non chiara -- forse le scale_color_manual
# inline nei due plot vengono trattate come scale diverse pur avendo
# stessi valori); piu' robusto nascondere la legenda sul pannello sopra
# e tenere solo quella del pannello sotto, stesso risultato visivo.
# ================================================================
tight_top    <- theme(axis.title.x = element_blank(),
                       legend.position = "none",
                       plot.margin = margin(t = 5.5, r = 5.5, b = 2, l = 5.5))
tight_bottom <- theme(plot.margin = margin(t = 2, r = 5.5, b = 5.5, l = 5.5))

combined_d_pair <- ((kstar_d_plot + tight_top) / (kmean_d + tight_bottom)) +
  patchwork::plot_annotation(theme = theme(
    plot.background = element_rect(fill = "transparent", color = NA)
  )) &
  theme(aspect.ratio = NULL)
ggsave("combined_d_pair.png", plot = combined_d_pair, path = "Images", width = 6, height = 9, bg = "transparent")

combined_N_pair <- ((kstar_plot_N + tight_top) / (kmean_N + tight_bottom)) +
  patchwork::plot_annotation(theme = theme(
    plot.background = element_rect(fill = "transparent", color = NA)
  )) &
  theme(aspect.ratio = NULL)
ggsave("combined_N_pair.png", plot = combined_N_pair, path = "Images", width = 6, height = 9, bg = "transparent")

combined_noise_pair <- ((kstar_plot_noise + tight_top) / (kmean_noise + tight_bottom)) +
  patchwork::plot_annotation(theme = theme(
    plot.background = element_rect(fill = "transparent", color = NA)
  )) &
  theme(aspect.ratio = NULL)
ggsave("combined_noise_pair.png", plot = combined_noise_pair, path = "Images", width = 6, height = 9, bg = "transparent")


# ================================================================
# Griglia completa a 6 pannelli: riga sopra = ID-estimate (d, N, noise),
# riga sotto = k-mean (d, N, noise) -- ogni colonna condivide l'asse x,
# titolo x tolto dalla riga sopra (ridondante con quella sotto). Stessa
# cosa per l'asse y per riga: tolta dal pannello centrale e destro di
# ciascuna riga, tenuta solo su quello piu' a sinistra (kstar_d_plot,
# kmean_d). Legenda unica: la lascio visibile SOLO su kmean_N, poi
# plot_layout(guides="collect") la sposta a destra dell'intera griglia
# (qui funziona perche' c'e' una sola legenda da "raccogliere", non
# deve fonderne di duplicate come nel caso fallito prima).
# ================================================================

no_xtitle <- theme(axis.title.x = element_blank())
no_ytitle <- theme(axis.title.y = element_blank())

margin_top <- theme(plot.margin = margin(t = 5.5, r = 5.5, b = 2, l = 5.5))
margin_bot <- theme(plot.margin = margin(t = 2, r = 5.5, b = 5.5, l = 5.5))

# 2. Spegni la legenda su tutti i singoli plot TRANNE kstar_d_plot
p1 <- kstar_d_plot + 
  ggtitle(expression(paste("Varying ", italic(d)))) + 
  margin_top + no_xtitle +
  guides(
    color    = guide_legend(ncol = 1),
    linetype = guide_legend(ncol = 1)
  ) +
  theme(
    legend.position   = c(0.28, 0.70),       # Coordinate interne (x, y)
    legend.title      = element_blank(),
    legend.text       = element_text(size = 12),
    legend.key.height = unit(0.85, "lines"),
    legend.key.width  = unit(1.2, "lines"),
    legend.margin     = margin(t = 3, r = 5, b = 3, l = 5),
    legend.background = element_rect(fill = scales::alpha("white", 0.85), color = "grey80", linewidth = 0.3),
    legend.key        = element_rect(fill = "transparent", color = NA)
  )

p2 <- kstar_plot_N + 
  ggtitle(expression(paste("Varying ", italic(N)))) + 
  margin_top + no_xtitle + no_ytitle + guides(color = "none", linetype = "none")

p3 <- kstar_plot_noise + 
  ggtitle(expression(paste("Varying noise ", sigma[epsilon]))) + 
  margin_top + no_xtitle + no_ytitle + guides(color = "none", linetype = "none")
p4 <- kmean_d          + margin_bot + guides(color = "none", linetype = "none")
p5 <- kmean_N          + margin_bot + no_ytitle + guides(color = "none", linetype = "none")
p6 <- kmean_noise      + margin_bot + no_ytitle + guides(color = "none", linetype = "none")

# 3. Assembla la lista
plots_6 <- list(p1, p2, p3, p4, p5, p6)

# 4. Patchwork: usa guides = "keep" o "collect" (essendocene solo 1, andrà a destra pulita)
combined_6panel <- patchwork::wrap_plots(plots_6, ncol = 3) +
  patchwork::plot_annotation(theme = theme(
    plot.background = element_rect(fill = "transparent", color = NA)
  )) &
  theme(
    aspect.ratio    = NULL, 
    axis.text = element_text(size = 12),
    axis.title = element_text(size = 16),
   legend.text     = element_text(size = 12),
    # Centra e ingrandisce i titoli in cima
    plot.title      = element_text(hjust = 0.5, face = "bold", size = 16, margin = margin(b = 6))
  )
ggsave("combined_6panel2.png", plot = combined_6panel, path = "Images", width = 14, height = 9, bg = "transparent")


# boxplot trial
kmean_d_boxplot <- k_adaptive_results %>%
  filter(scenario == "vary_d") %>%
  mutate(estimator = recode(estimator, "local FCI" = "FCI (local)")) %>%
  ggplot(aes(x = factor(d), y = k_mean_star, fill = estimator)) +
  geom_boxplot(alpha = 0.7) +
  scale_fill_manual(values = id_colors, name = NULL) +
  labs(x = "d", y = expression(bar(k)^"*")) +
  theme_bw()

ggsave("kstar_adaptive_boxplot.png", path = "Images", width = 15, height = 5)

# heatmap trial
# d x N_tot insieme non funziona: sono due sweep separati (vary_d tiene
# N_tot=5000 fisso, vary_N tiene d=5 fisso), quindi la griglia sarebbe
# quasi tutta vuota/NA (solo 11 celle su 30 avrebbero un dato reale).
# Qui invece: un solo sweep (vary_d) x estimator, griglia densa.
summary_kstar_d_heat <- k_adaptive_results %>%
  filter(scenario == "vary_d") %>%
  mutate(estimator = recode(estimator, "local FCI" = "FCI (local)")) %>%
  group_by(estimator, d) %>%
  summarise(k_mean_star_mean = mean(k_mean_star, na.rm = TRUE), .groups = "drop")

kmean_d_heatmap <- ggplot(summary_kstar_d_heat, aes(x = factor(d), y = estimator, fill = k_mean_star_mean)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = round(k_mean_star_mean, 1)), size = 3.2, color = "white") +
  scale_fill_viridis_c(name = expression(bar(k)^"*")) +
  labs(x = "d", y = NULL) +
  theme_bw() +
  theme(
    panel.grid       = element_blank(),
    plot.background  = element_rect(fill = "transparent", color = NA),
    panel.background = element_rect(fill = "white", color = NA)
  )
kmean_d_heatmap

ggsave("kmean_d_heatmap.png", plot = kmean_d_heatmap, path = "Images", width = 7, height = 4, bg = "transparent")

# ================================================================
# Tabelle tex per i 3 esperimenti k-adaptive (vary_d, vary_N,
# vary_noise). Righe = valore del parametro, colonne = stimatore
# (2 sottocolonne ciascuno: stima ID +- sd, e k_mean) -- stesso
# schema di compar_extra_table.tex / swissroll_N_table.tex /
# torus_d_table.tex, per coerenza con tutte le altre tabelle della
# tesi. Un estimatore per colonna cosi' scorrendo in verticale si
# vede come varia lui al crescere del parametro.
# ================================================================
library(knitr); library(kableExtra); library(tidyr)

make_kadaptive_table <- function(data, scenario_name, param_col, param_label,
                                  digits_param = 0, filename, caption, label) {

  est_order <- c("ABID", "RABID", "ABIDE", "FCI (local)")

  tab_long <- data %>%
    filter(scenario == scenario_name) %>%
    mutate(estimator = recode(estimator, "local FCI" = "FCI (local)"),
           estimator = factor(estimator, levels = est_order),
           param = .data[[param_col]]) %>%
    group_by(param, estimator) %>%
    summarise(
      id_mean = mean(id_star, na.rm = TRUE),
      id_sd   = sd(id_star, na.rm = TRUE),
      k_mean  = mean(k_mean_star, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(
      `ID` = sprintf("%.2f $\\pm$ %.2f", id_mean, id_sd),
      `k`  = sprintf("%.1f", k_mean)
    )

  tab_wide <- tab_long %>%
    select(param, estimator, `ID`, `k`) %>%
    pivot_wider(names_from = estimator, values_from = c(`ID`, `k`), names_vary = "slowest")

  col_order <- c("param", as.vector(rbind(paste0("ID_", est_order), paste0("k_", est_order))))
  tab_wide <- tab_wide[, col_order]
  tab_wide$param <- sprintf(paste0("%.", digits_param, "f"), tab_wide$param)

  tex_tab <- tab_wide %>%
    kable(
      format = "latex", booktabs = TRUE, row.names = FALSE, escape = FALSE,
      col.names = c(param_label, rep(c("ID", "$\\bar{k}^*$"), length(est_order))),
      caption = caption, label = label
    ) %>%
    add_header_above(setNames(c(1, rep(2, length(est_order))), c(" ", est_order))) %>%
    kable_styling(latex_options = c("hold_position", "scale_down"), font_size = 8)

  writeLines(as.character(tex_tab), filename)
  invisible(tab_wide)
}

make_kadaptive_table(k_adaptive_results, "vary_d", "d", "d", digits_param = 0,
                      filename = "kadaptive_table_d.tex",
                      caption = "Adaptive-$k$: ID estimate and mean $k^*$ found, as a function of $d$.",
                      label = "kadaptive_d")

make_kadaptive_table(k_adaptive_results, "vary_N", "N_tot", "N", digits_param = 0,
                      filename = "kadaptive_table_N.tex",
                      caption = "Adaptive-$k$: ID estimate and mean $k^*$ found, as a function of $N$.",
                      label = "kadaptive_N")

make_kadaptive_table(k_adaptive_results, "vary_noise", "Noise", "Noise", digits_param = 4,
                      filename = "kadaptive_table_noise.tex",
                      caption = "Adaptive-$k$: ID estimate and mean $k^*$ found, as a function of noise variance.",
                      label = "kadaptive_noise")

message("Salvate: kadaptive_table_d.tex, kadaptive_table_N.tex, kadaptive_table_noise.tex")
