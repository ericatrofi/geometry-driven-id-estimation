options(repos = c(CRAN = "https://cloud.r-project.org"))
install.packages("Rdimtools")

## install.packages("devtools")

install.packages("languageserver")
install.packages("MASS")
install.packages("intrinsicDimension")
install.packages("transport")
install.packages("ggplot2")
install.packages("foreach")
install.packages("doParallel")
install.packages("doRNG")
install.packages("tidyverse")
install.packages("rsimsum")

library("Rdimtools")
library("MASS")
library("intrinsicDimension")
library("transport")
library('ggplot2')
library("dplyr")
library("doParallel")
library("rsimsum")

# ==================================================================
# PARAMETERS ================================
n <- 500      # Pn and P'n sample size 
d <- 6          # Intrinsic dimension 
D <- 20         # Ambient Dimension
alpha <- 4
N_tot <- 2*(alpha+1)*n
mu <- rep(0, d)   # mean vector 

sigma <- diag(d)  #covariance
n_sim <- 500     #nr of simulations

set.seed(254)
registerDoRNG(254) # For reproducible parallel foreach loops

#MULTIVARIATE DATA GENERATION =============================
data <- mvrnorm( 2*(alpha +1)*n, mu, sigma) # multivariate data of dimension d and size 2(alpha+1)n 
View(data)

#Add noise to the data 
Noisy_data <- addNoise(data, D, Sigma / 100)

#=============================================================
#FUNCTION FOR THE ID ESTIMATION 
#=============================================================  
ID_est <- function(data, alpha, n, p=2) {
  # 1. Split the data into four samples 
    sample1 <- data[1:n, ] # Pn
    sample2 <- data[(n + 1):(2 * n), ] # P'_n
    sample3 <- data[(2 * n + 1):(2 * n + alpha * n), ] # P_alpha_n
    sample4 <- data[(2 * n + alpha * n + 1):nrow(data), ] # P'_alpha_n
  #2. wasserstein distances
    W1 <- wasserstein(pp(sample1), pp(sample2), p=p)
    W2 <- wasserstein(pp(sample3), pp(sample4), p=p)

  # 3. estimate the intrinsic dimension
    d_est <- log(alpha) / (log(W1) - log(W2))     

  #return ID results
    return(d_est)
}
#=============================================================
#ID SIMULATION ON CLEAN DATASETS
#==============================================================
library(foreach)
library(doParallel)
library(doRNG)

cores <- detectCores()
c1 <- makeCluster (cores - 2)
registerDoParallel (c1)

#============================================================
# 1st EXPERIMENT
#============================================================
' This experiment analyses the robustness of the ID estimator
going into high dimensionality'

#values of d 
d_values <- c(2,3,6,10,20,30,60)

#mean and MSE function on n_sim for each d =========
ID_d_function <- function( d, n_sim, n, alpha, p=2) { 
  N_tot <- 2 * (alpha + 1) * n 
  mu_i <- rep(0, d)
  sigma_i <- diag(d)
  ID_d <- numeric (n_sim)
    for(i in 1:n_sim) {
       #generate multivariate data
        data_i <- mvrnorm( N_tot, mu = mu_i, Sigma = sigma_i)
        #estimate the intrinsic dimension
        ID_d [i] <- ID_est(data_i, alpha,n, p=2)
    }
    data.frame(d = d, sim = 1:n_sim, N_tot = N_tot, ID_estimate = ID_d )
}
ID_d_function(d = 60, n_sim, n, alpha, p=2) 

#apply the function to all d values======
all_d_results <- foreach (d = d_values, .combine = rbind, .export = c("ID_1_function"), .packages = c("MASS", "transport")) %dorng% {
  all_res <- ID_d_function(d, n_sim, n, alpha, p=2)
}
save(all_d_results, file = "all_d_results.RData") 
View (all_d_results)

#find the mean and MSE for each d ========
d_summaries <- all_d_results %>%
group_by(d) %>%
summarise(
  mean = mean(ID_estimate),
  bias = mean(ID_estimate - d),
  MSE = mean((ID_estimate - d)^2)
  RMSE = sqrt (MSE)
) %>% 
as.data.frame()
print(d_summaries)

#Plot =================


#=====================================================
#2nd EXPERIMENT
#=====================================================
'Analysis of the asymptotic behavior of the ID estimator.
Fixed d, how MSE varies at the increase of n'
alpha <- 4
d <- 3
n_sim <- 500
N_tot_values <- c(100, 200, 300, 400, 500,
  1000, 2000, 3000, 5000, 10000) #N = 2*(alpha +1)*n

#parallel loop ID estimation for all N_tot values ===========================
all_asymptotic_results <- foreach (N_tot_values = N_tot_values, .combine = rbind, .export=c("ID_d_function", "ID_est"), .packages = c("MASS", "transport")) %dorng%{
      n_i <- N_tot_values / (2 * (alpha + 1)) # n for each N_tot
      #ID estimation funciton on n_sim datasets
      all_n_res<- ID_d_function( d, n_sim, n=n_i, alpha, p=2)  
      return(all_n_res)
  }
View(all_asymptotic_results)
save(all_asymptotic_results, file = "all_asymptotic_results.RData")

all_asymptotic_results$MSE <- (all_asymptotic_results$ID_estimate - d)^2 # MSE for each N_tot

# Data frame with summaries ========================
n_summaries_df <- all_asymptotic_results %>%
    group_by(N_tot) %>%
    summarise(
        mean = mean (ID_estimate, na.rm = TRUE),
        MSE = mean ((ID_estimate - d)^2, na.rm = TRUE),
        RMSE = sqrt ((MSE), na.rm = TRUE),
        ) %>%
        as.data.frame()
View (n_summaries_df)

log(RMSE)
log(N)
# Plot of the summaries ===================================











