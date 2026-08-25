#=============================================================
# FUNCTIONS ONLY - NO DATA, NO SAVE/LOAD
#=============================================================

# Required libraries (senza install.packages)

library("Rdimtools")
library("MASS")
library("intrinsicDimension")
library("transport")
library('ggplot2')
library("dplyr")
library("doParallel")
library("rsimsum")
library("FNN")
library(reticulate)
library(gsl)          # analytical_FCI (hyperg_2F1)
library(minpack.lm)   # fit_FCI (nlsLM)

#=============================================================
# PYTHON SETUP HELPERS -- NOT run automatically on source(), so
# sourcing this file has no side effects for scripts that only need
# the pure-R functions below. Call setup_pyfci() before using
# compute_FCI_py/local_FCI_py/run_global_FCI_py/run_comparison_k_local_FCI_py,
# and/or setup_dadapy() before using compute_ABIDE -- both assign into
# the global env (<<-) since that's where those functions look for
# pyfci/dp.
#=============================================================
setup_pyfci <- function() {
  Sys.setenv(NUMBA_NUM_THREADS = "1", NUMBA_THREADING_LAYER = "workqueue")
  use_python("Code/venv/bin/python3", required = TRUE)
  pyfci <<- reticulate::import("pyFCI", convert = FALSE)
}

setup_dadapy <- function() {
  use_python("Code/venv/bin/python3", required = TRUE)
  dp <<- reticulate::import("dadapy")
}

#=============================================================
# ID ESTIMATION FUNCTIONS
#=============================================================
ID_est <- function(data, alpha, N_tot = NULL, p=1) {
    N_tot <- nrow(data) #total sample size
    n = floor(N_tot / (2 * (alpha + 1))) #sample size for Pn and P'n
  # 1. Split the data into four samples
    sample1 <- data[1:n, ] # Pn
    sample2 <- data[(n + 1):(2 * n), ] # P'_n
    sample3 <- data[(2 * n + 1):(2 * n + alpha * n), ] # P_alpha_n
    sample4 <- data[(2 * n + alpha * n + 1):(2 * n + 2 * alpha * n), ]
  #2. wasserstein distances
    W1 <- transport::wasserstein(pp(sample1), pp(sample2), p=p)
    W2 <- transport::wasserstein(pp(sample3), pp(sample4), p=p)

      W1 <- max(W1, 1e-12)
      W2 <- max(W2, 1e-12)
  # 3. estimate the intrinsic dimension
    d_est <- log(alpha) / (log(W1) - log(W2))     

  #return ID results
    return(d_est)
}

# Geodesic Wasserstein: same estimator as ID_est, but on shortest-path
# distances over a k-NN graph instead of raw Euclidean distances.
# Consolidated here from several near-identical copies (run_torus_d.R,
# run_swissroll_N.R, run_hypersphere_missing.R, ...).
knn_graph_distance <- function(X, k = 100, knn = NULL) {
  n <- nrow(X)
  if (is.null(knn)) knn <- FNN::get.knn(X, k = k)
  i <- rep(seq_len(n), each = k)
  j <- as.vector(t(knn$nn.index))
  w <- as.vector(t(knn$nn.dist))
  A <- Matrix::sparseMatrix(i = i, j = j, x = w, dims = c(n, n))
  A_t <- t(A)
  A_sym <- A + A_t
  both <- (A > 0) & (A_t > 0)
  A_sym[both] <- pmin(A[both], A_t[both])
  g <- igraph::graph_from_adjacency_matrix(A_sym, mode = "undirected", weighted = TRUE, diag = FALSE)
  if (!igraph::is_connected(g)) warning(sprintf("Graph has %d components -- increase k.", igraph::components(g)$no))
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
  dist <- igraph::distances(g, weights = igraph::E(g)$weight)
  rm(g)

  dist_12 <- dist[idx1, idx2]
  dist_34 <- dist[idx3, idx4]
  W1 <- T4transport::sinkhornD(dist_12, p = 1, lambda = lambda)$distance
  W2 <- T4transport::sinkhornD(dist_34, p = 1, lambda = lambda)$distance
  W1 <- max(W1, 1e-12); W2 <- max(W2, 1e-12)

  if (verbose) cat(sprintf("  W_1=%.6f W_2=%.6f\n", W1, W2))
  log(alpha) / (log(W1) - log(W2))
}

# Global and local FCI functions
compute_FCI_py <- function(data, samples = 1000, use_MC = TRUE) {
  # Compute the FCI using the Python implementation
  x <- r_to_py(unname(data))
  x_norm <- pyfci$center_and_normalize(x)

  rho <- if (use_MC) {
    pyfci$FCI_MC(x_norm, samples = as.integer(samples))
  } else {
    pyfci$FCI(x_norm)
  }

  fit <- py_to_r(pyfci$fit_FCI(rho, samples = as.integer(samples)))

  c(id = fit[[1]], x0 = fit[[2]], rmse = fit[[3]])
}

# Local FCI: a random center from the data and a vector of k values. =====
local_FCI_py <- function(data, center, ks) {
  data <- unname(data)
  storage.mode(data) <- "double"

  ks <- sort(unique(as.integer(ks)))

  out <- pyfci$local_FCI(
    reticulate::r_to_py(data),
    center = as.integer(center - 1L),
    ks = reticulate::r_to_py(as.list(ks))
  )

  out <- reticulate::py_to_r(out)
  colnames(out) <- c("k", "radius", "id", "x0", "rmse")
  as.data.frame(out)
}

# Local FCI at a fixed k, averaged over random centers. Moved here
# from ID_Estimators.R (duplicate removed there).
compute_local_FCI_fixed_k <- function(data, k, centers = 30,
                                      center_idx = NULL,
                                      aggregation = c("mean", "median")) {
  aggregation <- match.arg(aggregation)
  N <- nrow(data)

  if (is.null(center_idx)) {
    center_idx <- sample.int(N, min(as.integer(centers), N))
  }

  ids <- vapply(center_idx, function(i) {
    tryCatch(local_FCI_py(data, center = i, ks = k)$id[1],
             error = function(e) NA_real_)
  }, numeric(1))

  ids <- ids[is.finite(ids) & ids > 0]
  if (!length(ids)) return(NA_real_)

  if (aggregation == "median") median(ids) else mean(ids)
}

# Local FCI with an adaptive, per-point k (k_star_vec has one k per
# row of data). Moved here from ID_Estimators.R (duplicate removed
# there).
compute_local_FCI_adaptive_k <- function(data, k_star_vec, centers = 30,
                                         center_idx = NULL,
                                         aggregation = c("mean", "median")) {
  aggregation <- match.arg(aggregation)
  N <- nrow(data)

  stopifnot(length(k_star_vec) == N)

  if (is.null(center_idx)) {
    center_idx <- sample.int(N, min(as.integer(centers), N))
  }

  k_used <- as.integer(k_star_vec[center_idx])
  # floor at 20: below that threshold the FCI sigmoid fit (too few
  # points) becomes numerically fragile and can segfault inside
  # pyFCI's compiled numba code, which tryCatch cannot catch
  k_used <- pmax(20L, pmin(k_used, N))

  ids <- vapply(seq_along(center_idx), function(j) {
    tryCatch(
      local_FCI_py(
        data,
        center = center_idx[j],
        ks = k_used[j]
      )$id[1],
      error = function(e) NA_real_
    )
  }, numeric(1))

  valid <- is.finite(ids) & ids > 0
  # k_mean: mean of the k ACTUALLY used (floor at 20 included) over
  # centers with a successful fit -- different from k_current in
  # run_adaptive_k, which reports the generic floor at 10 and doesn't
  # reflect what local FCI actually used
  k_mean <- if (any(valid)) mean(k_used[valid]) else NA_real_

  id_est <- if (!any(valid)) {
    NA_real_
  } else if (aggregation == "median") {
    median(ids[valid])
  } else {
    mean(ids[valid])
  }

  list(id = id_est, k_mean = k_mean)
}

# ---------------------------------------------------------------
# Alternative R-only implementation of FCI (no reticulate/Python
# dependency), moved here from ID_Estimators.R. Reimplements the same
# algorithm as pyFCI (center_and_normalize -> full correlation
# integral -> fit to the analytical d-sphere curve) directly in R.
# compute_FCI_ID() is what estimators_function()'s "local FCI" branch
# below actually calls -- it was previously undefined in this file
# (silently caught by tryCatch, returning NA) unless ID_Estimators.R
# happened to be sourced first in the same session.
# ---------------------------------------------------------------
center_and_normalize <- function(data){
    # Center and normalize a dataset of N d-dimensional points so that
    # its Euclidean barycenter is the zero vector, and each of its
    # points has norm 1.
    centered = scale (data, center = TRUE, scale = FALSE)
    norms = sqrt (rowSums (centered ^2))
    norms[norms == 0] <- 1
    normalized = centered/norms
    return (normalized )
}

FCI_function <- function(data, samples = NULL){
   # Measure the full correlation integral as a function of the radius r.
   ## dataset: vector of shape (N, d)
   ## output: vector of shape (N(N-1)/2, 2)
    n = nrow(data)
    m = as.integer(n*(n-1)/2)
    rs = numeric(m)
    # compute all pairwise distances
    distance <- dist(data, method = "euclidean")
    rs = sort(as.numeric(distance))
    idx = 0:(m-1)
    # output matrix with distances and cumulative proportions
    r = matrix(
        data = c(rs, idx / m),
        nrow = m,
        ncol = 2
    )
    colnames(r) <- c("Distance", "FCI")
    return(r)
}

FCI_MC <- function (data, samples = 1000){
    # Compute the full correlation integral of a dataset of N
    # d-dimensional points by random sampling of `samples` pairs of points.
    n <- nrow(data)
    m <- as.integer (n*(n-1)/2)
    num_samples <- min(samples, m)
    rs <- numeric(num_samples)
    # Random sampling of distances
    i_idx <- sample(1:n, num_samples, replace = TRUE)
    j_idx <- sample(1:n, num_samples, replace = TRUE)

    same <- (i_idx == j_idx)
    while (any(same)) {
        j_idx[same] <- sample(1:n, sum(same), replace = TRUE)
        same <- (i_idx == j_idx)
    }
  # Compute distances
    rs <- sqrt(rowSums((data[i_idx, , drop = FALSE] - data[j_idx, , drop = FALSE])^2))
    rs <- sort(rs)

    idx <- 0:(num_samples-1)
    r <- matrix(
        data = c(rs, idx / num_samples),
        nrow = num_samples,
        ncol = 2
    )
    colnames (r) <- c("Distance", "FCI")
    return(r)
}

analytical_FCI <- function(x, d, x0 = 1) {
    # Compute the analytical average full correlation integral on a
    # d-dimensional sphere at x.
    # param x: a real number in (0,2), or a vector of real numbers in (0,2)
    # param d: the dimension parameter
    # param x0: a real number (should be close to 1). It's such that f(x0)=0.5
    # returns: a real number, or a vector of real numbers

    gamma_ratio <- gamma((1 + d) / 2) / (sqrt(pi) * gamma(d / 2))
    z <- -2 + (x / x0)^2

    hyp2f1_values <- sapply(z, function(z_val) {
        arg = 0.25 * z_val^2
        if (arg >= 1){
            return (NA)
        }
        hyperg_2F1(a = 0.5, b = 1 - d/2, c = 3/2, x = 0.25 * z_val^2)
    })

    result <- 0.5 * (1 + as.numeric(gamma_ratio) * z * as.numeric(hyp2f1_values))
    return(result)
}

fit_FCI <- function(rho = NULL, samples = 1000, threshold = NULL) {
    # Given an empirical full correlation integral rho, tries to fit it
    # to the analytical_FCI curve. To avoid slow-downs, only a random
    # sample of `samples` points is used in the fitting. If the fit
    # fails, it outputs [0,0,0].
    # param rho: matrix of shape (N,2) of points in (0,2)x(0,1)
    # param samples: a positive integer
    # returns: the fitted dimension, the fitted x0 parameter, and the
    # mean square error between the fitted curve and the empirical points

    samples <- min(nrow(rho), samples)
    samples_indices <- sample(nrow(rho), samples)
    data_sampled <- rho[samples_indices, , drop = FALSE]

    # Curve fitting
    fit_result <- tryCatch({
      nlsLM(
        y ~ analytical_FCI(r, d = d_param, x0 = x0_param),
        data = data.frame(r = data_sampled[, 1], y = data_sampled[, 2]),
        start = list(d_param = 2, x0_param = 1),
        control = nls.lm.control(maxiter = 500)
      )
    }, error = function(e) NULL)

    if (is.null(fit_result)) {
      return(c(NA, NA, NA))
    }
    # Extract the fitted parameters
    fit_params <- coef(fit_result)
    d_fit <- fit_params["d_param"]
    x0_fit <- fit_params["x0_param"]

    # Calculate mean square error
    predicted <- analytical_FCI(data_sampled[, 1], d = d_fit, x0 = x0_fit)
    mse <- sqrt(mean((data_sampled[, 2] - predicted)^2))

    # Return fitted dimension (+1 because normalization removes a degree of freedom), x0, and MSE
    return(c(d_fit + 1, x0_fit, mse))
}

local_FCI <- function(dataset, center, k = 100, samples = 1000, nn = NULL, use_MC = FALSE) {
  # Simplified version for a single k
  k <- as.integer(k)

  if (is.null(nn)) {
    distances <- sqrt(rowSums(sweep(dataset, 2, dataset[center, ], "-")^2))
    sorted <- order(distances)[1:k]
  } else {
    if (ncol(nn) < k - 1) {
      warning(sprintf("nn has %d columns, need %d", ncol(nn), k - 1))
      return(c(k = k, dist_to_kth = NA, fitted_d = NA, fitted_x0 = NA, mse = NA))
    }
    sorted <- c(center, nn[center, 1:(k - 1)])
  }

  neighbours <- dataset[sorted, , drop = FALSE]
  data_k <- center_and_normalize(neighbours)

  if (use_MC) {
    fci_data <- FCI_MC(data_k, samples = samples)
  } else {
    fci_data <- FCI_function(data_k)
  }

  fit <- fit_FCI(fci_data, samples = samples)

   result <- c(
    k = k,
    dist_to_kth = sqrt(sum((neighbours[k, ] - neighbours[1, ])^2)),
    fitted_d = fit[1],
    fitted_x0 = fit[2],
    mse = fit[3]
  )
  return (round(result, 4))
}

compute_FCI_ID <- function(data, samples = 100, use_MC = FALSE, local = FALSE,
                               centers = 20, center_idx = NULL, k = NULL, nn = NULL, aggregation = "mean") {
  N <- nrow(data)
  #Global FCI estimation
  if (!local) {
     processed_data <- center_and_normalize(data)
    fci_data <- if (use_MC) {
      FCI_MC(processed_data, samples = ifelse(is.null(samples), 500, samples))
    } else {
      FCI_function(processed_data)
    }
     return(fit_FCI(fci_data, samples = samples)[1])
  }
  else {
    if (is.null(center_idx)) {
      centers_indices <- sample(1:N, size = min(centers, N %/% 2), replace = FALSE)
    } else {
      centers_indices <- center_idx
    }

    all_local_ids <- sapply(centers_indices, function(center) {
      local_result <- tryCatch({
        local_FCI(
          data,
          center = center,
          k = k,
          samples = ifelse(is.null(samples), 500, samples),  # reduced
          nn = nn,
          use_MC = use_MC
        )[3]  # Extract fitted_d directly
      }, error = function(e) NA_real_)
    })

    valid_ids <- all_local_ids[!is.na(all_local_ids) & is.finite(all_local_ids)]

    if (length(valid_ids) == 0) {
      warning("No valid local FCI estimates.")
      return(NA_real_)
    }

    if (aggregation == "median") {
      median(valid_ids, na.rm = TRUE)
    } else {
      mean(valid_ids, na.rm = TRUE)
    }
  }
}

# ABID function
abid <- function(X, i, k, nn = NULL , raw = FALSE) {
    # X: dataset (Nxd)
    # i: index of the point to consider
    # k: number of neighbors (if int) or the radius (if float)
    # nn: vector of neighbor indices or FNN list
    # raw: if TRUE, return RABID estimate, else return ABID estimate

    # Validate input
    if (is.data.frame(X)) { X <- as.matrix(X)}
    query_point <- X[i, , drop = FALSE]

    # --- MODIFICA: gestione flessibile di nn ---
    if (!is.null(nn)) {
        if (is.numeric(nn) && is.vector(nn)) {
            # Se è un vettore di indici (come nn_indices[i, ])
            nn_indices <- nn
        } else if (is.list(nn) && "nn.index" %in% names(nn)) {
            # Se è una lista FNN
            nn_indices <- nn$nn.index[i, 1:k]
        } else {
            stop("nn format not recognized. Pass a vector of indices or FNN::get.knn(X, k = k)")
        }
    } else if (is.integer(k) || (is.numeric(k) && k == floor(k))) {
        k <- as.integer(k)
        dists <- sqrt(rowSums((X - query_point[rep(1, nrow(X)), ])^2))
        nn_indices <- order(dists)[2:(k + 1)]  # Exclude self (index 1 after sorting)
    } else if (is.numeric(k) && k > 0) {
        # k is a float → radius search
        dists <- sqrt(rowSums((X - query_point[rep(1, nrow(X)), ])^2))
        nn_indices <- which(dists > 0 & dists < k)  # Exclude self
    } else {
        stop("Parameter 'k' must be an integer (k-NN) or numeric (radius).")
    }

    if (length(nn_indices) == 0) {
        return (NA)
    }
    # Translate neighbors to be centered at the point of interest
    neighbors <- X[nn_indices, , drop = FALSE] - 
                 query_point[rep(1, length(nn_indices)), , drop = FALSE]
    # Normalize neighbors and discard neighbors at distance 0
    neighbor_norms <- sqrt(rowSums(neighbors^2))
    valid_indices <- neighbor_norms > 0
    
    if (sum(valid_indices) == 0) {
        warning("No valid neighbors found. Returning NA.")
        return(NA)
    }
    
    # Keep only valid neighbors and normalize them
    neighbors <- neighbors[valid_indices, , drop = FALSE]
    neighbor_norms <- neighbor_norms[valid_indices]
    neighbors <- neighbors / neighbor_norms # Normalize each row

    # Update k to actual neighborhood size
    k_actual <- nrow(neighbors)
    d_actual <- ncol(neighbors)
  
    # Compute sum of squared eigenvalues ---
    if (k_actual <= d_actual ) {
        ssq_eigvals <- sum(tcrossprod(neighbors)^2)
    } else {
        ssq_eigvals <- sum(crossprod(neighbors)^2)
    }
  
    # Compute LID estimate
    if (raw) {
        # RABID estimate
        return((k_actual^2 - k_actual) / (ssq_eigvals - k_actual))
    } else {
        # ABID estimate
        return(k_actual^2 / ssq_eigvals)
    }
}

abids_all <- function(X, k, nn = NULL, raw = FALSE ) {
    # Compute ABID/RABID estimates for ALL points in the dataset X.
    # k can be scalar (same k for everyone, original behavior) or a
    # vector of length nrow(X) (one k per point, for the k-adaptive
    # case) -- either way, neighbors are computed ONCE at the maximum k
    # (FNN::get.knn, vectorized/C) and then each point's row is
    # truncated to its first k[i] neighbors: no need to redo the
    # neighbor search point by point (what made the pure Python
    # version slow).
    n_points <- nrow(X)
    method_name <- if(raw) "RABID" else "ABID"
    k_is_vector <- length(k) > 1
    if (k_is_vector) stopifnot(length(k) == n_points)
    maxk <- if (k_is_vector) max(k) else k

    if (is.null(nn)) {
    cat(sprintf("Pre-computing %d-NN for %d points...\n", maxk, n_points))
    nn_result <- FNN::get.knn(X, k = maxk)
    nn_indices <- nn_result$nn.index
    } else { nn_indices = nn }

    estimates = vapply ( 1: n_points, function (i) {
        k_i <- if (k_is_vector) k[i] else k
        nn_idx <- nn_indices[i, 1:k_i]
        abid(X, i=i, k = k_i, nn = nn_idx, raw = raw)
    }, numeric(1))
  return(estimates)
}


compute_ABID_ID <- function(data, k = 100, nn = NULL, raw = FALSE, aggregation = "mean") {
  #' Compute global ABID intrinsic dimension estimate
  #' @param data: dataset (N x d matrix)
  #' @param k: number of neighbors
  #' @param raw: if TRUE use RABID, else ABID
  #' @param aggregation: "median" or "mean"
  #' @return: global ID estimate
 if (!is.null(nn)) {
    local_estimates <- abids_all(data, k = k, nn = nn, raw = raw)
  } else {
    local_estimates <- abids_all(data, k = k, nn = NULL,  raw = raw)
  }
  valid_estimates <- local_estimates[!is.na(local_estimates) & is.finite(local_estimates)]

  if (length(valid_estimates) == 0) {
    warning("No valid ABID estimates computed.")
    return(NA)
  }
  
  if (aggregation == "median") {
    return(median(valid_estimates))
  } else {
    return(mean(valid_estimates))
  }
} 


# ABIDE function
# alpha: soglia di significativita' del test likelihood-ratio usato da
# dadapy per scegliere k* (rigetto dell'ipotesi di densita' costante).
# Default 0.01 come nel paper di riferimento (99% di confidenza) --
# ATTENZIONE: il default INTERNO di dadapy (se non si passa Dthr) e'
# Dthr=23.928, che corrisponde ad alpha=1e-6, molto piu' severo di 0.01.
# Qui lo si converte esplicitamente: Dthr = qchisq(1-alpha, df=1).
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
        warning("compute_ABIDE: fit binomiale fallito (", conditionMessage(e), ") -- NA per questo dataset")
        NULL
      }
    )
    if (is.null(results)) {
      n_out <- as.integer(n_iter) + 1L
      return(list(
        id     = rep(NA_real_, n_out),
        id_err = rep(NA_real_, n_out),
        k_star = matrix(NA_real_, nrow = n_out, ncol = nrow(data))
      ))
    }
    return(list(
    id     = results[[1]],
    id_err = results[[2]],
    k_star = results[[3]]
  ))
}



#=============================================================
# ID FUNCTION FOR MULTIPLE NORMAL DATASETS
#=============================================================
ID_d_function <- function(d, n_sim, N_tot, alpha, p = 1) { 
  mu_i <- rep(0, d)
  sigma_i <- diag(d)
  message("Running d =", d, "with N_tot =", N_tot)
  
  results <- foreach(i = 1:n_sim, .combine = rbind, 
                    .export = 'ID_est', 
                    .packages = c("MASS", "transport")) %dorng% {
    # generate multivariate data
    data_i <- mvrnorm(N_tot, mu = mu_i, Sigma = sigma_i)
    # estimate the intrinsic dimension
    ID_d <- tryCatch(ID_est(data_i, alpha, N_tot, p), error = function(e) NA)
    data.frame(d = d, sim = i, N_tot = N_tot, ID_estimate = ID_d)
  }
  return(results)
}

#GENERAL FUNCTION TO RUN ID ESTIMATION FOR DIFFERENT N AND d
run_ID <- function(alpha, datasets, N_grid) {
    res_list <- list()
    for (i in 1:nrow(N_grid)) {
        N_tot <- N_grid$N_tot[i]
        d <- N_grid$d[i]
        data <- datasets[[i]]
        message("Running N =", N_tot, ", d=", d)
        
        res <- foreach(sim = seq_along(data), .combine = rbind, 
            .export = "ID_est", .packages = c("MASS", "transport")) %dopar% 
            {
                data_i <- data[[sim]]
                # Una sola stima per alpha fisso
                id_est <- tryCatch(
                  ID_est(data_i, alpha, N_tot, p = 1),
                  error = function(e) NA
                )
                data.frame(N_tot = N_tot, d = d, sim = sim, 
                  alpha = alpha, ID_estimate = id_est)
            }
        res_list[[i]] <- res
    }
    do.call(rbind, res_list)
}

#=============================================================
# ADD NOISE FUNCTION
#=============================================================
addNoise <- function(data, D, sd) {
  n <- nrow(data)
  d <- ncol(data)
  
  if (D <= d) {
    return(data[, 1:D])
  }
  
  # Aggiungi colonne di rumore
  noise_cols <- D - d
  noise <- matrix(rnorm(n * noise_cols, mean = 0, sd = sd), nrow = n, ncol = noise_cols)
  
  # Combina dati originali con rumore
  result <- cbind(data, noise)
  return(result)
}


# COMPARISON FUNCTIONS ============
generate_datasets <- function( type, d, D = NULL, N_tot, Noise = NULL, seed = NULL){
    # type : 'Normal', 'HyperCube', 'HyperBall'
    # d : intrinsic dimension 
    # D: ambinet dimension 
    # N_tot : sample size
    # Noise: variance of noise 
    # seed : seed 
    # Output: matrix N_tot * D 
    if (is.null(D)) D <- d
    if (is.null (Noise) ) Noise = 0 

    # Gaussian samples
      if (type == 'Normal'){
       data <- mvrnorm(N_tot, mu = rep(0, d), Sigma = diag(d))
         if (Noise > 0 ) {
           data <-  intrinsicDimension::addNoise(data, D, sd = sqrt(Noise))
         } else if (D > d) {
           # Isometrically embed data in D = d + x 
           data <- cbind(data, matrix(0, nrow = N_tot, ncol = D - d))
           Q <- qr.Q(qr(matrix(rnorm(D * D), D, D)))
           data <- data %*% Q
         }
       }
    # Hypercubes
      else if (type == 'HyperCube'){
         data <- matrix(runif(N_tot * d), nrow = N_tot, ncol = d)
        if (D > d) data <- cbind(data, matrix(0, nrow = N_tot, ncol = D - d))
        if (Noise > 0) data <- data + matrix(rnorm(N_tot * D, sd = sqrt(Noise)), 
                          nrow = N_tot)
        }
    # HyperBalls 
      else if (type == 'HyperBall'){
        data <- intrinsicDimension::hyperBall(N_tot, d = d, n = D, sd = sqrt(Noise))
        }
     else if (type == 'SwissRoll'){
        data <- intrinsicDimension::swissRoll(N_tot)
        }
    else if (type == 'Hypersphere'){
        data <- intrinsicDimension::hyperSphere(N_tot, d = d, n = D, sd = sqrt(Noise))
        
        if (Noise > 0) data <- data + matrix(rnorm(N_tot * D, sd = sqrt(Noise)), 
                          nrow = N_tot)}
  return(data)
}

# ESTIMATORS ###############################
estimators_function <- function(data, alpha = NULL, k = NULL, centers = NULL, nn = NULL, estimators = c("Wasserstein", "global FCI", "local FCI", "ABID", "RABID", "ABIDE")) {
  N_tot <- nrow(data)
  results <- list()
  
  # if k NULL, use default
  if (is.null(k)) k <- 300

  # Compute NN if not provided
  if (is.null(nn)) {
    nn_result <- FNN::get.knn(data, k = max(k, 10))
    nn <- nn_result$nn.index
  }
  
  
  if ("Wasserstein" %in% estimators) {
    results$Wasserstein <- tryCatch(ID_est(data, alpha = alpha, N_tot = N_tot, p = 1), error = function(e) NA)
  }
  if ("global FCI" %in% estimators) {
    results$FCI_global <- tryCatch(compute_FCI_py(data, samples = 1000, use_MC = TRUE)[1], error = function(e) NA)
  }
  if ("local FCI" %in% estimators) {
  results$FCI_local <- tryCatch(
    compute_FCI_ID(data, use_MC = FALSE, samples = 100, k = k, nn = nn,
                  local = TRUE, centers = centers, aggregation = "mean"), 
    error = function(e) NA
  )
}
  if ("ABID" %in% estimators) {
    results$ABID <- tryCatch(compute_ABID_ID(data , k = k, nn = nn, raw = FALSE, aggregation = 'mean'), error = function(e) NA)
  }
  if ("RABID" %in% estimators) {
    results$RABID <- tryCatch(compute_ABID_ID(data , k = k, nn = nn, raw = TRUE, aggregation = 'mean'), error = function(e) NA)
  }
if ("ABIDE" %in% estimators) {
    # compute_ABIDE() returns list(id=<vector across iterations>, id_err=...,
    # k_star=...) -- want the id from the LAST iteration, not [[2]] (id_err,
    # the wrong element) and not the whole id vector (which doesn't fit in
    # a single data.frame cell downstream in run_comparison's cbind()).
    abide_res <- tryCatch(compute_ABIDE(data, n_iter = 5), error = function(e) NULL)
    results$ABIDE_id <- if (is.null(abide_res)) NA_real_ else abide_res$id[length(abide_res$id)]
  }
  return(results)
}

# ---------------------------------------------------------------
# Runs abide_comparison() (below) and compute_ABIDE() over a grid of
# (type, d, D, N_tot[, Noise]) rows, n_sim datasets each -- k* and ID
# come from dadapy's binomial estimator, not a fixed/adaptive k passed
# in like the other estimators. Moved here from ID_K_adaptive.R (was
# called by ID_Comparison.R without ever being defined there or
# sourced from anywhere -- silently relied on ID_K_adaptive.R having
# been run first in the same session).
# ---------------------------------------------------------------
abide_comparison <- function(grid, n_sim, n_iter = 5) {
  all_results <- vector("list", nrow(grid) * n_sim)
  idx <- 1

  for (i in 1:nrow(grid)) {
    message("Running grid point ", i, " out of ", nrow(grid))

    row <- grid[i, ]
    D   <- if ("D" %in% names(row)) row$D else row$d

    # -- Phase 1: parallel --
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

    # -- Phase 2: sequential ABIDE --
    for (sim in seq_along(datasets)) {

      res <- compute_ABIDE(datasets[[sim]], n_iter = n_iter)

      all_results[[idx]] <- data.frame(
        row,
        sim          = sim,
        ABIDE_id     = res$id[length(res$id)],
        ABIDE_id_err = res$id_err[length(res$id_err)],
        ABIDE_k_star = res$k_star[length(res$k_star)]
      )
      idx <- idx + 1

      rm(res)
      gc()
    }
    rm(datasets)
    gc()
  }
  do.call(rbind, all_results)
}

# ---------------------------------------------------------------
# Global FCI (Python/pyFCI) over a grid of (type, d, D, N_tot[, Noise])
# rows, n_sim datasets each. Moved here from ID_Estimators.R (was
# called by ID_Comparison.R without ever being defined there or
# sourced from anywhere -- silently relied on ID_Estimators.R having
# been run first in the same session).
# ---------------------------------------------------------------
run_global_FCI_py <- function(grid, n_sim, samples = 1000) {
  all_results <- vector("list", nrow(grid) * n_sim)
  idx <- 1L

  for (i in seq_len(nrow(grid))) {
    message("Running grid point ", i, " out of ", nrow(grid))

    row <- grid[i, ]
    D <- if ("D" %in% names(row)) row$D else row$d

    # Phase 1: generate datasets in parallel
    datasets <- foreach::foreach(
      sim = seq_len(n_sim),
      .combine = list,
      .multicombine = TRUE,
      .packages = c("MASS", "intrinsicDimension"),
      .export = c("generate_datasets", "addNoise")
    ) %dorng% {
      generate_datasets(
        type = row$type,
        d = row$d,
        D = D,
        N_tot = row$N_tot,
        Noise = if ("Noise" %in% names(row)) row$Noise else 0
      )
    }

    # Phase 2: original pyFCI, sequential
    for (sim in seq_along(datasets)) {
      fci <- tryCatch(
        compute_FCI_py(datasets[[sim]], samples = samples, use_MC = TRUE),
        error = function(e) c(id = NA_real_, x0 = NA_real_, rmse = NA_real_)
      )

      all_results[[idx]] <- cbind(
        row,
        sim = sim,
        FCI_global = unname(fci["id"]),
        FCI_x0 = unname(fci["x0"]),
        FCI_rmse = unname(fci["rmse"])
      )

      idx <- idx + 1L
    }

    rm(datasets)
    gc()
  }

  do.call(rbind, all_results)
}

# k-sensitivity sweep for local FCI (Python/pyFCI): for each grid row
# and simulation, samples n_centers centers and evaluates local FCI at
# every k in k_grid. Moved here from ID_Estimators.R (same
# never-defined-where-called issue as run_global_FCI_py above).
run_comparison_k_local_FCI_py <- function(grid, n_sim, k_grid,
                                          n_centers = 1L) {
  k_grid <- sort(unique(as.integer(k_grid)))

  all_results <- vector(
    "list",
    nrow(grid) * n_sim * length(k_grid)
  )
  idx <- 1L

  for (g in seq_len(nrow(grid))) {
    message("Grid point ", g, " / ", nrow(grid))

    row <- grid[g, ]
    N_current <- if ("N" %in% names(row)) row$N else row$N_tot
    type_current <- if ("Type" %in% names(row)) row$Type else row$type
    D_current <- if ("D" %in% names(row)) row$D else row$d
    noise_current <- if ("Noise" %in% names(row)) row$Noise else 0

    if (max(k_grid) > N_current) {
      stop("max(k_grid) cannot exceed N.")
    }

    # Datasets: parallel
    datasets <- foreach::foreach(
  sim = seq_len(n_sim),
  .combine = "c",
  .multicombine = TRUE,
  .packages = c("MASS", "intrinsicDimension"),
  .export = c("generate_datasets", "addNoise")
) %dorng% {
  list(
    generate_datasets(
      type = type_current,
      d = row$d,
      D = D_current,
      N_tot = N_current,
      Noise = noise_current
    )
  )
}

    # pyFCI: sequential
    for (sim in seq_along(datasets)) {
      data <- datasets[[sim]]

      # n_centers = 1 literally replicates the authors' local analysis
      center_idx <- sample.int(
        nrow(data),
        size = min(as.integer(n_centers), nrow(data))
      )

      # One pyFCI call per center, with all the k's in the grid
      fci_ids <- vapply(center_idx, function(center) {
        out <- tryCatch(
          local_FCI_py(data, center = center, ks = k_grid),
          error = function(e) NULL
        )

        if (is.null(out)) rep(NA_real_, length(k_grid)) else out$id
      }, numeric(length(k_grid)))

      if (is.null(dim(fci_ids))) {
        fci_ids <- matrix(
          fci_ids,
          nrow = length(k_grid),
          ncol = 1L
        )
      }

      for (j in seq_along(k_grid)) {
        fci_valid <- fci_ids[j, ]
        fci_valid <- fci_valid[
          is.finite(fci_valid) & fci_valid > 0
        ]

        all_results[[idx]] <- data.frame(
          d = row$d,
          N = N_current,
          D = D_current,
          type = type_current,
          Noise = noise_current,
          sim = sim,
          k = k_grid[j],
          FCI_local = if (length(fci_valid)) mean(fci_valid) else NA_real_
        )

        idx <- idx + 1L
      }

      gc()
    }

    rm(datasets)
    gc()
  }

  do.call(rbind, all_results)
}


# ================================================================
# Tabelle Wasserstein per l'appendice: HyperCube e HyperBall
# (da incollare dopo aver calcolato HyperCube_results / d_Hball_results)
# ================================================================
library(dplyr); library(knitr); library(kableExtra)

save_wasserstein_table <- function(df, id_col, group_cols, caption, filename) {
  tab <- df %>%
    group_by(across(all_of(group_cols))) %>%
    summarise(
      Mean = mean(.data[[id_col]], na.rm = TRUE),
      SD   = sd(.data[[id_col]], na.rm = TRUE),
      RMSE = sqrt(mean((.data[[id_col]] - d)^2, na.rm = TRUE)),
      n    = sum(!is.na(.data[[id_col]])),
      .groups = "drop"
    ) %>%
    mutate(across(c(Mean, SD, RMSE), ~ round(.x, 3)))
  write.csv(tab, paste0(filename, ".csv"), row.names = FALSE)
  tex <- tab %>%
    kable(format = "latex", booktabs = TRUE, row.names = FALSE, caption = caption) %>%
    kable_styling(latex_options = c("hold_position", "scale_down"), font_size = 8)
  cat(as.character(tex), file = paste0(filename, ".tex"))
  tab
}

save_wasserstein_table_wide_boxed <- function(df, id_col, row_var, row_label,
                                               col_var, col_label,
                                               caption, filename) {
  col_values <- sort(unique(df[[col_var]]))
  n_cols <- length(col_values)

  tab <- df %>%
    group_by(across(all_of(c(row_var, col_var)))) %>%
    summarise(
      Mean = mean(.data[[id_col]], na.rm = TRUE),
      SD   = sd(.data[[id_col]], na.rm = TRUE),
      RMSE = sqrt(mean((.data[[id_col]] - d)^2, na.rm = TRUE)),
      .groups = "drop"
    ) %>%
    mutate(MeanSD = sprintf("%.2f $\\pm$ %.2f", Mean, SD),
           RMSE   = sprintf("%.2f", RMSE)) %>%
    arrange(.data[[row_var]], .data[[col_var]])

  colspec <- paste0("|c|", paste(rep("cc|", n_cols), collapse = ""))

  header1 <- paste0(" & \\multicolumn{", n_cols * 2, "}{c|}{$", col_label, "$} \\\\")
  header2 <- paste0(" & ", paste(sprintf("\\multicolumn{2}{c|}{%s}", col_values), collapse = " & "), " \\\\")
  header3 <- paste0(row_label, " & ",
                     paste(rep("Mean $\\pm$ SD & RMSE", n_cols), collapse = " & "), " \\\\")

  body_lines <- tab %>%
    group_by(across(all_of(row_var))) %>%
    group_map(function(g, key) {
      vals <- as.vector(t(cbind(g$MeanSD, g$RMSE)))
      paste0(key[[1]], " & ", paste(vals, collapse = " & "), " \\\\ \\hline")
    }) %>%
    unlist()

  lines <- c(
    "\\begin{table}[h!]", "\\centering",
    paste0("\\begin{tabular}{", colspec, "}"),
    "\\hline", header1, "\\hline", header2, "\\hline", header3, "\\hline",
    body_lines,
    "\\end{tabular}",
    paste0("\\caption{", caption, "}"),
    "\\end{table}"
  )
  writeLines(lines, paste0(filename, ".tex"))
  write.csv(tab, paste0(filename, ".csv"), row.names = FALSE)
  tab
}

# es. per la tabella asymptotic (d in riga, N in colonna):
wasserstein_asymptotic_table <- save_wasserstein_table_wide_boxed(
  asym_res, id_col = "ID_estimate", row_var = "d", row_label = "$d$",
  col_var = "N_tot", col_label = "N",
  caption = "Wasserstein: mean $\\pm$ sd e RMSE al variare di $N$, per ogni $d$ (Gaussian, $D=d+5$).",
  filename = "wasserstein_asymptotic_summary_table_boxed"
)

save_wasserstein_table_boxed <- function(df, id_col, row_var, row_label,
                                          caption, filename) {
  tab <- df %>%
    group_by(across(all_of(row_var))) %>%
    summarise(
      Mean = mean(.data[[id_col]], na.rm = TRUE),
      SD   = sd(.data[[id_col]], na.rm = TRUE),
      RMSE = sqrt(mean((.data[[id_col]] - d)^2, na.rm = TRUE)),
      n    = sum(!is.na(.data[[id_col]])),
      .groups = "drop"
    ) %>%
    mutate(MeanSD = sprintf("%.2f $\\pm$ %.2f", Mean, SD),
           RMSE   = sprintf("%.2f", RMSE)) %>%
    arrange(.data[[row_var]])

  header <- paste0(row_label, " & Mean $\\pm$ SD & RMSE \\\\")
  body_lines <- paste0(tab[[row_var]], " & ", tab$MeanSD, " & ", tab$RMSE, " \\\\ \\hline")

  lines <- c(
    "\\begin{table}[h!]", "\\centering",
    "\\begin{tabular}{|c|c|c|}",
    "\\hline", header, "\\hline",
    body_lines,
    "\\end{tabular}",
    paste0("\\caption{", caption, "}"),
    "\\end{table}"
  )
  writeLines(lines, paste0(filename, ".tex"))
  write.csv(tab, paste0(filename, ".csv"), row.names = FALSE)
  tab
}

hcube_table <- save_wasserstein_table_boxed(
  HyperCube_results, id_col = "ID_estimate", row_var = "d", row_label = "$d$",
  caption = "Wasserstein: mean $\\pm$ sd e RMSE su HyperCube ($N=5000$, $D=d+1$).",
  filename = "wasserstein_hypercube_table_boxed"
)

hball_table <- save_wasserstein_table_boxed(
  d_Hball_results, id_col = "ID_estimate", row_var = "d", row_label = "$d$",
  caption = "Wasserstein: mean $\\pm$ sd e RMSE su HyperBall ($N=5000$, $D=d+1$).",
  filename = "wasserstein_hyperball_table_boxed"
)
