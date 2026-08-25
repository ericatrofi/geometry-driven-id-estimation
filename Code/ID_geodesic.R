library(ggplot2)
library(dplyr)
library(gridExtra)
library(MASS)
library(FNN)
library(igraph)
library(Matrix)

source("Code/ID_functions.R")

# Geodesic version ID Wasserstein estimator ==================================
# knn graph distance ====
knn_graph_distance <- function(X, k = 100, knn = NULL ) {
  n   <- nrow(X)
  if(is.null(knn)) {knn <- FNN::get.knn(X, k = k)}

  i <- rep(seq_len(n), each = k)
  j <- as.vector(t(knn$nn.index))
  w <- as.vector(t(knn$nn.dist))        

  A   <- sparseMatrix(i = i, j = j, x = w, dims = c(n, n))
  # symmetrize 
  A_t <- t(A)
  A_sym        <- A + A_t
  both         <- (A > 0) & (A_t > 0)
  A_sym[both]  <- pmin(A[both], A_t[both]) # take minimum weight

  g <- graph_from_adjacency_matrix(A_sym, mode = "undirected",
                                   weighted = TRUE, diag = FALSE)
  if (!is_connected(g))
    warning(sprintf("Graph has %d components — increase k.", components(g)$no))
  
  return(g)
}



data <- generate_datasets(N_tot = 5000, d = 30, type = "Normal")
knn <- get.knn(data, k = 300)
knn_graph_distance(data, k = 300, knn = knn)
ID_est_graph(data, alpha = 3, p = 1, k = 300, verbose = TRUE)

get_geodesic_distances <- function(g, idx1, idx2) {
  # Calcola geodesiche solo tra questi indici
  all_dists <- igraph::distances(g, weights = E(g)$weight)
  return(all_dists[idx1, idx2])
}
data <- generate_datasets(N_tot = 5000, d = 30, type = "HyperBall")
ID_est_graph(data, alpha = 3, p = 1, k = 300, knn = knn, verbose = TRUE)
# ID Wasserstein estimator using geodesic distances on a kNN graph =====================

ID_est_graph <- function(data, alpha = 3, p = 1, k = 200, knn = NULL, lambda = 0.1, verbose = TRUE) {
  N_tot <- nrow(data)
  n     <- floor(N_tot / (2 * (alpha + 1)))
  #  Index sets 
  idx1 <- 1:n
  idx2 <- (n + 1):(2 * n)
  idx3 <- (2 * n + 1):(2 * n + alpha * n)
  idx4 <- (2 * n + alpha * n + 1):(2 * n + 2 * alpha * n)   

  #  Geodesic matrix 
  g <- knn_graph_distance(data, k = k, knn = knn)
  dist <- distances(g, weights = E(g)$weight)
  rm(g); gc()

  dist_12 <- dist[idx1, idx2]
  dist_34 <- dist[idx3, idx4]
  # Wasserstein 
  W_1 <- T4transport::sinkhornD(dist_12, p = 1, lambda = lambda)$distance
  W_2 <- T4transport::sinkhornD(dist_34, p = 1 , lambda = lambda)$distance
  W_1 <- max(W_1, 1e-12)
  W_2 <- max(W_2, 1e-12)

 rm(dist, dist_12, dist_34); gc()

  if (verbose) {
    cat(sprintf("  W_1 = %.6f\n", W_1))
    cat(sprintf("  W_2 = %.6f\n", W_2))
    cat(sprintf("log(W_n) - log(W_alpha) = %.6f  (should be POSITIVE)\n",
                log(W_1) - log(W_2)))
  }
  if (W_1 <= W_2)
    warning("W_n <= W_alpha: denominator negative → invalid estimate. Increase k or N.")

  d_est <- log(alpha) / (log(W_1) - log(W_2))

  return(d_est)
}


# Fissa N e d, varia k e lambda — mostra stabilità
sensitivity <- function(data, true_d, ks, lambdas, alpha=3) {
  results <- expand.grid(k=ks, lambda=lambdas)
  results$ID_geo <- mapply(function(k, lam) {
    tryCatch(
      ID_est_graph(data, alpha=alpha, k=k, lambda=lam),
      error = function(e) NA
    )
  }, results$k, results$lambda)
  results$bias <- results$ID_geo - true_d
  results
}

set.seed(42)
data <- intrinsicDimension::swissRoll(Ns = 5000)
sens <- sensitivity(data, true_d=2,
                    ks      = c(10, 20, 30, 50, 100),
                    lambdas = c(0.01, 0.05, 0.1, 0.5))


set.seed(42)


k_values = c(50,100,200,300,500)
data = mvrnorm(2000, rep(0,10), Sigma= diag(10))

n_sim = 2

k_was <- foreach(i = 1:n_sim, .combine = rbind, 
                 .export = 'ID_est_graph', 
                 .packages = c("MASS", "FNN", "igraph", "Matrix")) %dorng% {
  
  data_i <- mvrnorm(N_tot, mu = rep(0, 10), Sigma = diag(10))
  
  # lapply ritorna lista di dataframes
  results_list <- lapply(k_values, function(k) {
    ID_d <- tryCatch(
      ID_est_graph(data_i, alpha = alpha, p = 1, k = k, verbose = FALSE),
      error = function(e) NA
    )
    data.frame(sim = i, k = k, ID_estimate = ID_d)
  })
  
  do.call(rbind, results_list)
}

head(k_was)

# check for euclidean version wether to use wasserstein, wassersteinD or sinkhornD ====
data = mvrnorm(5000, mu = rep(0, 10), Sigma = diag(10))
data = generate_datasets(N_tot = 5000, d = 5, type = "HyperBall")
N_tot = 5000
alpha = 3
n = floor(N_tot / (2 * (alpha + 1)))

idx1 <- 1:n
idx2 <- (n + 1):(2 * n)
idx3 <- (2 * n + 1):(2 * n + alpha * n)
idx4 <- (2 * n + alpha * n + 1):(2 * n + 2 * alpha * n)

sample1 <- data[idx1, ]
sample2 <- data[idx2, ]
sample3 <- data[idx3, ]
sample4 <- data[idx4, ] 

dist_eucl <- as.matrix(dist(data, method = "euclidean"))
dist_eucl_12 <- dist_eucl[idx1, idx2] # distance matrix for Pn and P'_n
dist_eucl_34 <- dist_eucl[idx3, idx4] # distance matrix for P_alpha_n and P'_{alpha n}

## benchmark also for the time
library(microbenchmark)
microbenchmark(
  wasserstein = transport::wasserstein(pp(sample1), pp(sample2), p = 1), # euclidean LP using transport
  wassersteinD = T4transport::wassersteinD(D=dist_eucl_12, p = 1)$distance, # euclidean LP using T4transport
  sinkhornD = T4transport::sinkhornD(D = dist_eucl_12, p = 1)$distance, # euclidean Approximate using sinkhorn (T4transport)
  sinkhorn = T4transport::sinkhorn(sample1, sample2, p = 1, D = dist_eucl_12)$distance, # euclidean Approximate using sinkhorn (T4transport) with precomputed D
  times = 5 
)

microbenchmark(
  LP_12 <- transport::wasserstein(pp(sample1), pp(sample2), p = 1),
  sink_D_12 <- T4transport::sinkhornD(D = dist_eucl_12, p = 1, lambda = 0.05)$distance,
  sink_12 <- T4transport::sinkhorn(sample1, sample2, p = 1, lambda = 0.05)$distance,
  LP_34 <- transport::wasserstein(pp(sample3), pp(sample4), p = 1),
  sink_D_34 <- T4transport::sinkhornD(D = dist_eucl_34, p = 1, lambda = 0.05)$distance,
  sink_34 <- T4transport::sinkhorn(sample3, sample4, p = 1, lambda = 0.05)$distance,
  times = 5
)

log(alpha)/(log(2.118203) - log(1.890705))
microbenchmark(
  id_est1 <- ID_est2(data, alpha = alpha, p=1),
  id_est2 <- ID_est3(data, alpha = alpha, p=1),
  times = 5
)

ID_est2(data, alpha, p=1)
ID_est3(data, alpha, p=1)
#
# Sensitivity: mostra che sinkhornD → wassersteinD quando lambda → 0
# Solo su n piccoli dove LP non va in overflow
lambdas <- c(0.1, 0.05, 0.01, 0.005)
n_small <- 100   # piccolo abbastanza per LP esatto

W_exact <- transport::wasserstein(pp(sample3), pp(sample4), p = 1)

W_sink  <- sapply(lambdas, function(l)
  T4transport::sinkhornD(D = dist_eucl_34, p = 1, lambda = l)$distance
)

# Mostra convergenza
data.frame(lambda = c(lambdas, NA),
           W      = c(W_sink, W_exact),
           method = c(rep("Sinkhorn", 4), "Exact LP"))


#================================================
# COMPARISON GEODESIC VS EUCLIDEAN BASED ID_WAS
#================================================
d_values = c(3, 5, 10, 30)
N_values = c(500, 1000, 2000, 5000)
grid = expand.grid(d = d_values, N = N_values)
alpha = 3
k = 30
n_sim = 10

cores <- detectCores() 
c1 <- makeCluster(cores - 4)
registerDoParallel(c1)
getDoParWorkers()
registerDoRNG(123) 

was_compar_res <- do.call(rbind, lapply(1:nrow(grid), function(i) { 
  d     <- grid$d[i]   
  N_tot <- grid$N[i]    
  sim_res <- data.frame()
  message("Running simulation for d = ", d, ", N = ", N_tot)  

  sim_res <- foreach(
    j          = 1:n_sim,
    .combine   = rbind,
    .export    = c("ID_est2", "ID_est_graph", "knn_graph_distance", "d", "N_tot", "alpha", "k"),
    .packages  = c("MASS", "FNN", "igraph", "Matrix", "T4transport", "transport")  
  ) %dorng% {
    
    data <- MASS::mvrnorm(N_tot, mu = rep(0, d), Sigma = diag(d))
    
    ID_eucl <- tryCatch(ID_est2(data, alpha = alpha),error = function(e) NA
    )
    
    ID_knn <- tryCatch(ID_est_graph(data, alpha = alpha, k = k, lambda = 0.05, verbose = FALSE), 
    error = function(e) NA
    )
    
    data.frame(
      d           = d,
      N           = N_tot,
      sim         = j,            
      method      = c("Euclidean", "k-NN Graph"),
      ID_estimate = c(ID_eucl, ID_knn)
    )
  }
  return(sim_res)
}))

View(was_compar_res)
str(was_compar_res)
summary_res <- was_compar_res %>%
  group_by(d, N, method) %>%
  summarise(
    mean_ID = mean(ID_estimate, na.rm = TRUE),
    sd_ID = sd(ID_estimate, na.rm = TRUE),
    RMSE = sqrt(mean((ID_estimate - d)^2, na.rm = TRUE)),
    n_valid = sum(!is.na(ID_estimate)),
    .groups = "drop"
  )
View(summary_res)
View(was_compar_res)
# plot results
ggplot(summary_res, aes(x = N, y = mean_ID, color = method)) +
  geom_line() +
  geom_point() +
  geom_errorbar(aes(ymin = mean_ID - 1.96 * sd_ID/ sqrt(n_valid), ymax = mean_ID + 1.96 * sd_ID/ sqrt(n_valid), width = 0.1)) +
  geom_hline(aes(yintercept = d), linetype = "dashed", color = "black") +
  facet_wrap(~ d, scales = "free_y", labeller = label_bquote(cols = d == .(d))) +
  scale_color_discrete() +
  theme_bw() + 
  scale_x_continuous(
    breaks = N_values,         
    labels = N_values) +
  theme(aspect.ratio = 1) 

ggsave( filename = "was_compar_normal.png", path = "Images", width = 10, height = 6)

saveRDS(was_compar_res, "was_graph_vs_eucl_normal")

save.image( was_compar_res, file = "was_graph_vs_eucl_normal.RData")


# swissroll ============================

# optimal k? 
# quickly see which k to chose 
k_values = c(7, 10, 15, 20, 30, 50, 100)
n_sim = 10

k_was <- foreach(i = 1:n_sim, .combine = rbind, 
                 .export = 'ID_est_graph', 
                 .packages = c("MASS", "FNN", "igraph", "Matrix")) %dorng% {
  
  data_i <- mvrnorm(5000, mu = rep(0, 10), Sigma = diag(10))
  
  # lapply ritorna lista di dataframes
  results_list <- lapply(k_values, function(k) {
    ID_d <- tryCatch(
      ID_est_graph(data_i, alpha = 3, p = 1, lambda = 0.05, k = k, verbose = FALSE),
      error = function(e) NA
    )
    data.frame(sim = i, k = k, ID_estimate = ID_d)
  })
  
  do.call(rbind, results_list)
}
 
head(k_was)

# aggregate results to see which k is best
k_summary <- k_was %>%
  group_by(k) %>%
  summarise(
    mean_ID = mean(ID_estimate, na.rm = TRUE),
    sd_ID = sd(ID_estimate, na.rm = TRUE),
    RMSE = sqrt(mean((ID_estimate - 2)^2, na.rm = TRUE)),
    n_valid = sum(!is.na(ID_estimate)),
    .groups = "drop"
  )


n_sim = 100
k = 7
d = 2
N_tot = c(500, 1000, 2000, 5000)
grid = expand.grid(N_tot = N_tot)
registerDoRNG(123) 
View(swissroll_geod_eucl)
swissroll_geod_eucl <- do.call(rbind, lapply(1:nrow(grid), function(i) { 
  d     <- d   
  N_tot <- grid$N_tot[i]    
  sim_res <- data.frame()
  message("Running simulation for d = ", d, ", N = ", N_tot)  

  sim_res <- foreach(
    j          = 1:n_sim,
    .combine   = rbind,
    .export    = c("ID_est", "ID_est_graph", "knn_graph_distance", "alpha", "k"),
    .packages  = c("MASS", "FNN", "igraph", "Matrix", "T4transport", "transport", "intrinsicDimension")  
  ) %dorng% {
    
    data <- intrinsicDimension::swissRoll(N_tot)
    
    ID_eucl <- tryCatch(ID_est(data, alpha = alpha),error = function(e) NA
    )

    ID_knn <- tryCatch(ID_est_graph(data, alpha = alpha, k = k, lambda = 0.05, verbose = FALSE), 
                       error = function(e) NA
    )
    rbind(
      data.frame(d=d, N=N_tot, sim=j,
                 method="Euclidean", ID_estimate=ID_eucl,
                 stringsAsFactors=FALSE),
      data.frame(d=d, N=N_tot, sim=j,
                 method="Geodesic", ID_estimate=ID_knn,
                 stringsAsFactors=FALSE)
    )
  }
  return(sim_res)
}))   
saveRDS(swissroll_geod_eucl, "swissroll_geod_eucl.RData")

stopCluster(cl)

sr_summary_res <- swissroll_geod_eucl %>%
  group_by(d, N, method) %>%
  summarise(
    mean_ID = mean(ID_estimate, na.rm = TRUE),
    sd_ID = sd(ID_estimate, na.rm = TRUE),
    RMSE = sqrt(mean((ID_estimate - d)^2, na.rm = TRUE)),
    n_valid = sum(!is.na(ID_estimate)),
    .groups = "drop"
  )

# plot results
ggplot(sr_summary_res, aes(x = N, y = mean_ID, color = method)) +
  geom_line( size = 1) +
  geom_point() +
  geom_errorbar(aes(ymin = mean_ID - 1.96 * sd_ID/ sqrt(n_valid), ymax = mean_ID + 1.96 * sd_ID/ sqrt(n_valid), width = 0.1)) +
  geom_hline(aes(yintercept = d), linetype = "dashed", color = "black") +
  facet_wrap(~ d, scales = "free_y", labeller = label_bquote(cols = d == .(d))) +
  labs( y = "Estimated ID") +
  scale_color_discrete() +
  theme_bw() + 
  scale_x_continuous(
    breaks = N_tot,         
    labels = N_tot) +
  theme(aspect.ratio = 1)

ggsave( filename = "swissroll_geod_eucl2.png", path = "Images", width = 10, height = 6)

 
k_adaptive <- function(N, d_est, alpha = 3) {
  n   <- floor(N / (2 * (alpha + 1)))   # sample size effettivo
  k   <- max(2 * round(d_est), ceiling(log(n)))
  k   <- min(k, floor(0.15 * n))        # cap: non superare 15% dei punti
  return(k)
}

# Sphere =======================================
d = c(3, 5, 10, 30)
N_tot = 5000
grid = expand.grid(d = d, N_tot = N_tot)
gen_sphere <- function(N, d=5) {
  X <- matrix(rnorm(N*d), ncol=d)
  X / sqrt(rowSums(X^2))
}
data <- intrinsicDimension::hyperSphere(Ns = 5000, d = 5, n = 6, sd = 0)
ID_est(data, alpha = 3, p = 1)
ID_est_graph(data, alpha = 3, p = 1, k = 30, verbose = TRUE)

sphere_geod_eucl <- do.call(rbind, lapply(1:nrow(grid), function(i) { 
  d     <- grid$d[i]  
  N_tot <- grid$N_tot[i]    
  sim_res <- data.frame()
  message("Running simulation for d = ", d, ", N = ", N_tot)  

  sim_res <- foreach(
    j          = 1:n_sim,
    .combine   = rbind,
    .export    = c("ID_est", "ID_est_graph", "knn_graph_distance", "alpha", "k"),
    .packages  = c("MASS", "FNN", "igraph", "Matrix", "T4transport", "transport", "intrinsicDimension")  
  ) %dorng% {

    data <- intrinsicDimension::hyperSphere(N_tot, d, n = d + 1, sd = 0)

    ID_eucl <- tryCatch(ID_est(data, alpha = alpha),error = function(e) NA
    )

    ID_knn <- tryCatch(ID_est_graph(data, alpha = alpha, k = k, lambda = 0.1, verbose = FALSE), 
                       error = function(e) NA
    )
    rbind(
      data.frame(d=d, N=N_tot, sim=j,
                 method="Euclidean", ID_estimate=ID_eucl,
                 stringsAsFactors=FALSE),
      data.frame(d=d, N=N_tot, sim=j,
                 method="k-NN Graph", ID_estimate=ID_knn,
                 stringsAsFactors=FALSE)
    )
  }
  return(sim_res)
}))

stopCluster(cl)

sphere_summary <- sphere_geod_eucl %>%
  group_by(d, N, method) %>%
  summarise(
    mean_ID = mean(ID_estimate, na.rm = TRUE),
    sd_ID = sd(ID_estimate, na.rm = TRUE),
    RMSE = sqrt(mean((ID_estimate - d)^2, na.rm = TRUE)),
    n_valid = sum(!is.na(ID_estimate)),
    .groups = "drop"
  )

# plot results
ggplot(sphere_summary, aes(x = N, y = mean_ID, color = method)) +
  geom_line( size = 1) +
  geom_point() +
  geom_errorbar(aes(ymin = mean_ID - 1.96 * sd_ID/ sqrt(n_valid), ymax = mean_ID + 1.96 * sd_ID/ sqrt(n_valid), width = 0.1)) +
  geom_hline(aes(yintercept = d), linetype = "dashed", color = "black") +
  facet_wrap(~ d, scales = "free_y", labeller = label_bquote(cols = d == .(d))) +
  labs( y = "Estimated ID") +
  scale_color_discrete() +
  theme_bw() + 
  scale_x_continuous(
    breaks = N_tot,         
    labels = N_tot) +
  theme(aspect.ratio = 1)
ggsave( filename = "sphere_geod_eucl.png", path = "Images", width = 10, height = 6)
 

