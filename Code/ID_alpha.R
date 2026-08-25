
 #PARAMETERS ================================
n <- 500      # Pn and P'n sample size 
d <- 3          # Intrinsic dimension 
D <- 20         # Ambient Dimension
alpha <- 0.3
N_tot <-5000
n<- N_tot / (2 * (alpha + 1))
mu <- rep(0, d)   # mean vector 

sigma <- diag(d)  #covariance
n_sim <- 10    #nr of simulations

set.seed(254)
registerDoRNG(254) # For reproducible parallel foreach loops

#MULTIVARIATE DATA GENERATION =============================
data <- mvrnorm( 5000, mu, sigma) # multivariate data of dimension d and size 2(alpha+1)n 
View(data)

#Add noise to the data 
Noisy_data <- addNoise(data, D, Sigma / 100)


library("Rdimtools")
library("MASS")
library("intrinsicDimension")
library("transport")
library('ggplot2')
library("dplyr")
library('foreach')
library('doRNG')
library("doParallel")
library("rsimsum")
library('intRinsic') #F. Denti

#=============================================================
#FUNCTION FOR THE ID ESTIMATION 
#=============================================================  
ID_est <- function(data, alpha,N_tot, p=2) {
    n = N_tot / (2 * (alpha + 1)) #sample size for Pn and P'n
  # 1. Split the data into four samples 
    sample1 <- data[1:n, ] # Pn
    sample2 <- data[(n + 1):(2 * n), ] # P'_n
    sample3 <- data[(2 * n + 1):(2 * n + alpha * n), ] # P_alpha_n
    sample4 <- data[(2 * n + alpha * n + 1):nrow(data), ]
  #2. wasserstein distances
    W1 <- wasserstein(pp(sample1), pp(sample2), p=p)
    W2 <- wasserstein(pp(sample3), pp(sample4), p=p)

  # 3. estimate the intrinsic dimension
    d_est <- log(alpha) / (log(W1) - log(W2))     

  #return ID results
    return(d_est)
}



#=============================================================
# ID SIMULATIONS ON CLEAN DATASETS
#=============================================================
"Parallel MC simulation using doParallel and foreach packages"
library(foreach)
library(doParallel)
library(doRNG)
#
cores<-detectCores() 
c1 <-makeCluster(cores - 2)
registerDoParallel(c1)
getDoParWorkers()
stopCluster(c1)


#ID estimation for n_sim 
'generates n_sim multivariate Normal data and estimates the ID'
ID_est_sim <- function(n_sim, d, N_tot, alpha){
    n = N_tot / (2*(alpha + 1))
    mu_i = rep(0,d)
    sigma_i = diag(d)
    ID_d <- numeric(n_sim)
  for(i in 1:n_sim){
    #generate normal datasets
    data_i <- mvrnorm(N_tot, mu = mu_i, Sigma = sigma_i)
    #ID estimation
    ID_d[i] <- ID_est(data_i, alpha, N_tot, p = 2)
    }
    data.frame(d = d, n_sim = n_sim, N_tot = N_tot, ID_estimate = ID_d, alpha = alpha, n = n)
}

'fixed the other parameters, we calculate the ID for different numbers of replicated datasets,
to better understand how at the increas of n_sim, the ID estimate converges to the true value'
set.seed(123)
registerDoRNG(123)
n_sim <- c(100, 500, 1000, 2500) #number of simulations
n_sim_results <- foreach (n_sim_i = n_sim, .combine = rbind, .packages = c("MASS", "transport")) %dopar% {
  ID_est_sim(n_sim = n_sim_i, d = 3, N_tot = 2000, alpha = 4, n = 2000 / (2 * (4 + 1)))
}

save(n_sim_results, file = "n_sim_results.RData")

n_sim_results %>%
group_by(n_sim) %>%
summarize(
  mean_ID = mean(ID_estimate, na.rm = TRUE),
    sd_ID = sd(ID_estimate, na.rm = TRUE),
    RMSE = sqrt(mean((ID_estimate - d)^2, na.rm = TRUE))
  )%>%
as.data.frame()


n_sim_df <- ID_est_sim(n_sim = 500, d = 3, N_tot = 2000, alpha = 4, n = 2000 / (2 * (4 + 1))) #test the function
#find the sd 
n_sim_df %>%
  group_by(n_sim) %>%
  summarize(
    sd_ID = sd(ID_estimate, na.rm = TRUE))
(1.96*0.516/0.05)^2


#==============================================================
# OPTIMAL ALPHA CHOICE
#==============================================================
"Given a sample size N_tot, the function splits the data set into 4 samples, two of sample size n
and two of sample size alpha*n. As alpha grows, the two sample sizes vary more.
We now look for the optimal choice of alpha for the ID estimator"
'we fix d=3, and N_tot = 5000 as we will use these data for the next experiments'
set.seed(345)
registerDoRNG(345)
d = 3 #values of alpha
n_sim <- 500 #nr of simulations
N_tot<- 5000
mu <- rep(0, d)   # mean vector
sigma <- diag(d)  # covariance matrix

#grid with all combinations of N_tot and alpha=====================
#function that for each N_tot, finds the combinations of n and alpha that:
#gives integer n values, and integer alpha*n values

#===
min_alpha <- 0.1
alpha_values_N <- seq(min_alpha, 100, by = 0.001)

alpha_n_pairs <- function(N_tot, alpha_values_N, d_true, min_n) {
    max_n <- N_tot /2
    # Calculate n and alpha*n with respect to alpha and N-tot
    n_values_N <- N_tot / (2 * (alpha_values_N + 1))
    alphan_N <- alpha_values_N * n_values_N
    # Filter out non-integer pairs
    valid_pairs <- which( alpha_values_N <= N_tot / (2 * min_n) - 1 &
                        n_values_N >= min_n & 
                         alphan_N %% 1 == 0 & 
                         n_values_N %% 1 == 0)
    # Create a data frame with valid pairs
    results <- data.frame( N_tot = N_tot, 
    n = n_values_N[valid_pairs],
    alpha = alpha_values_N[valid_pairs],
    alpha_n = alphan_N[valid_pairs],
    d = d_true)
    return(results)
  } 
alpha_grid <- alpha_n_pairs(N_tot = 5000, d_true = 3, min_n = 20, alpha_values_N = alpha_values_N)


set.seed(345)
registerDoRNG(345)

data1 <- generate_datasets('normal', N=5000, d = 3, n_sim = 200) #generate the datasets

#for each value of alpha, estimate the ID
alpha1_res <- foreach(j = 1:nrow(alpha_grid), .combine = rbind, .export='ID_est', .packages = c("MASS", "transport")) %dopar% {
  alpha <- alpha_grid$alpha[j]
  N_tot <- alpha_grid$N_tot[j]
  d <- alpha_grid$d[j]
  # For each dataset, estimate the ID
  do.call(rbind, lapply(1:length(data1), function(i) {
    data_i <- data1[[i]]
    id_est <- tryCatch(ID_est(data_i, alpha, N_tot, p = 2), error = function(e) NA)
    data.frame(sim = i, ID_estimate = id_est, alpha = alpha, N_tot = N_tot, d = d)
  }))
}
save(alpha1_res, file = "alpha1_res.RData")
#summaries and plot
alpha1_sum <- alpha1_res %>%
  group_by(alpha, N_tot, d) %>%
  summarize(
    RMSE = sqrt(mean((ID_estimate - d)^2)),
    mean = mean(ID_estimate, na.rm = TRUE),
    sd = sd(ID_estimate),
  .groups = 'drop') %>%
  arrange(RMSE)
alpha1_sum <- alpha1_sum %>% filter(alpha != 1)
#plot
# RMSE plot
p1 <- ggplot(alpha1_sum, aes(x = alpha, y = RMSE)) +
  geom_point() +
  geom_line() +
  scale_x_continuous(breaks = pretty(alpha1_sum$alpha, n = 10)) +
  labs(title = "RMSE vs Alpha", x = "Alpha", y = "RMSE") +
  theme_minimal()
p1
# Mean plot
p2 <- ggplot(alpha1_sum, aes(x = alpha, y = mean)) +
  geom_point() +
  geom_line() +
  geom_hline(yintercept = 3, linetype = "dashed", color = "red") +
  scale_x_continuous(breaks = pretty(alpha1_sum$alpha, n = 10)) +
  labs(title = "Mean ID vs Alpha", x = "Alpha", y = "Mean ID") +
  theme_minimal()
p2
grid.arrange(p1,p2, ncol =2)



#=======================================================
# apply alpha_n_pairs to different N values and d_values 
#=======================================================
N_tot_values <- c(500,1000,2000,5000)
d_tot_values <- c(3,10,30)
#for each combination of N and d, we make 500 datasets
N_grid <- expand.grid(N_tot = N_tot_values, d = d_tot_values)

all_alpha_pairs <- do.call(rbind,lapply(1:nrow(N_grid), function(i) {
  row <- N_grid[i, ]
  alpha_n_pairs(N_tot = row$N_tot, alpha_values_N = alpha_values_N, d_true = row$d, min_n = 20)
}))

#function to generate n_sim datasets
generate_datasets <- function(dist, N, d, n_sim = 100) {
  datasets <- lapply(1:n_sim, function(i) {
    if (dist == "normal") {
      mvrnorm(N, mu = rep(0, d), Sigma = diag(d))
    } else if (dist == "uniform") {
      matrix(runif(N * d, min = -1, max = 1), nrow = N)
    }
  })
  attr(datasets, "distribution") <- dist
  attr(datasets, "N") <- N
  attr(datasets, "d") <- d
  return(datasets)
}

#datasets for each N_tot and d
set.seed(123)
registerDoRNG(123)
datasets<-foreach(i = 1:nrow(N_grid), .export = 'generate_datasets', .packages = 'MASS') %dopar% {
  row <- N_grid[i, ]
  datasets <- generate_datasets("normal", row$N_tot, row$d, n_sim = 200)
  }

#check all the datasets
lapply(datasets, function(datasets) lapply(datasets, tail)) 


#on these datasets, we test the ID estimator for different values of alpha
#chose the alpha values that are common to all datasets
common_alpha_values <- all_alpha_pairs %>%
  group_by(alpha) %>% 
  filter (n() == nrow (N_grid)) %>%
  ungroup()
alpha_values <- unique(common_alpha_values$alpha)
# we leave out '1' because it will give O value 
alpha_values <- alpha_values[alpha_values != 1]

res_function <- function (alpha_values, datasets, N_grid){
  res_list <- list()
  for (i in 1:nrow(N_grid)){
  N_tot <- N_grid$N_tot[i]
  d <- N_grid$d[i]
  data <- datasets[[i]]
  message('Running N =', N_tot, 'd=' ,d)
  res <- foreach(sim = seq_along(data), .combine = rbind, .export = 'ID_est', .packages = c("MASS", "transport")) %dopar% {
    data_i <- data[[sim]]
    do.call(rbind, lapply(alpha_values, function(alpha) {
        id_est <- tryCatch(ID_est(data_i, alpha, N_tot, p = 2))
        data.frame(
          N_tot = N_tot,
          d = d,
          sim = sim,
          alpha = alpha,
          ID_estimate = id_est)
    }))
      }
    res_list[[i]] <- res
    }
    do.call(rbind, res_list)
  }

#apply the function for alpha_values
alpha2_res <- res_function(alpha_values = alpha_values, datasets = datasets, N_grid = N_grid)

save(alpha2_res, file = "Alpha2_results.RData")
load("Alpha2_results.RData")
#summaries
alpha2_summaries <- alpha2_res %>%
  group_by (N_tot, d, alpha) %>%
  summarize(
    RMSE = sqrt(mean (ID_estimate - d)^2), 
    mean_ID = mean(ID_estimate, na.rm = TRUE),
    median = median(ID_estimate, na.rm = TRUE),
 .groups = 'drop')

min_RMSE <-  alpha2_summaries %>%
  group_by(d, N_tot) %>%
  arrange(RMSE, .by_group = TRUE) %>%
  slice_head(n = 2) %>%
  select(d, N_tot, alpha, min_RMSE = RMSE, mean_ID) %>%
  mutate(RMSE_rank = row_number())


#plots==================================

#plot the RMSE=======
RMSE_alpha2_plot <- ggplot(alpha2_summaries, aes(x = N_tot, y = RMSE, color = factor(alpha))) +
  geom_point(size = 2) +
  geom_line() +
  facet_wrap(~d, labeller = label_bquote(cols = d == .(d)), scales = "free_y") +
  labs( x = "N", y = "RMSE", color = "alpha") +
  theme_bw()+
  theme(aspect.ratio = 1)

ggsave("RMSE_plot.png", width = 10, height = 6)

RMSE_N_alpha2_plot <- ggplot(alpha2_summaries, aes(x = d, y = RMSE, color = factor(alpha))) +
  geom_point(size = 2) +
  geom_line( linewidth = 0.25) +
  facet_wrap(~N_tot, labeller = label_bquote(cols = N == .(N_tot)), scales = "free_y") +
  labs( x = "d", y = "RMSE", color = "alpha") +
  theme_bw()+
  theme(aspect.ratio = 1)
ggsave("RMSE_N_plot.png", width = 10, height = 6)
#plot the mean ID estimate =============
Mean_alpha2_plot <- ggplot(alpha2_summaries, aes(x = N_tot, y = mean_ID, color = factor(alpha))) +
  geom_point() +
  geom_line() +
  facet_wrap(~d,labeller = label_bquote(cols = d == .(d)), scales= 'free_y' ,as.table =TRUE )+
  labs( 
    x = "N",
    y = "Estimated d",
    color = "alpha"
  ) +
  theme_bw()+
  theme(aspect.ratio = 1)
ggsave("Mean_ID_plot.png", width = 10, height = 6)
library(ggplot2)

# For d = 3
p3 <- ggplot(filter(alpha2_summaries, d == 3), aes(x = N_tot, y = mean_ID, color = factor(alpha))) +
  geom_point() +
  geom_line(linewidth = 0.20) +
  geom_hline(aes(yintercept = 3), linetype = 'dashed', color = 'black')+
  scale_y_continuous(limits = c(0, 4)) +
  labs(
    title = "d = 3",
    x = "N",
    y = "Estimated d",
    color = "alpha"
  ) +
  theme_bw()
p3
# For d = 10
p10 <- ggplot(filter(alpha2_summaries, d == 10), aes(x = N_tot, y = mean_ID, color = factor(alpha))) +
  geom_point() +
  geom_line(linewidth = 0.20) +
  geom_hline(aes(yintercept = 10), linetype = 'dashed', color = 'black')+
  scale_y_continuous(limits = c(0, 11)) +
  labs(
    title = "d = 10",
    x = "N",
    y = "Estimated d",
    color = "alpha"
  ) +
  theme_bw()
p10
# For d = 30
p30 <- ggplot(filter(alpha2_summaries, d == 30), aes(x = N_tot, y = mean_ID, color = factor(alpha))) +
  geom_point() +
  geom_line(linewidth = 0.20) +
  geom_hline(aes(yintercept = 30), linetype = 'dashed', color = 'black')+
  scale_y_continuous(limits = c(0, 31)) +
  labs(
    title = "d = 30",
    x = "N",
    y = "Estimated d",
    color = "alpha"
  ) +
  theme_bw()
p30

xlim_range <- range(alpha2_summaries$N_tot)
p3  <- p3  + scale_x_continuous(limits = xlim_range)
p10 <- p10 + scale_x_continuous(limits = xlim_range)
p30 <- p30 + scale_x_continuous(limits = xlim_range)
p3 <- p3 + theme(aspect.ratio = 1)
p10 <- p10 + theme(aspect.ratio = 1)
p30 <- p30 + theme(aspect.ratio = 1)

MEAN_alpha2_plot <- p3 + p10 + p30
ggsave("Mean2_ID_plot_grid.png", plot = MEAN_alpha2_plot, width = 10, height = 12)

#plot alpha optimal for each N
library(ggplot2)

ggplot(min_RMSE, aes(x = N_tot, y = alpha, color = factor(alpha))) +
  geom_point(size = 2) +
  geom_line( linewidth = 0.25) +
  facet_wrap(~d, labeller = label_bquote(cols = d == .(d)), scales = "free_y") +
  labs( x = "d", y = "RMSE", color = "alpha") +
  theme_bw()+
  theme(aspect.ratio = 1)
#=================================================
'we test it for other values of alpha to see how it is sensibile to little variations of alpha'
alpha3_res <- res_function(alpha_values =c(0.1, 0.25, 0.4, 2, 2.125, 2.25), datasets = datasets, N_grid = N_grid)

alpha3_res %>%
  group_by (N_tot, d, alpha) %>%
  summarize(
    RMSE = sqrt(mean (ID_estimate - d)^2), 
    mean_ID = mean(ID_estimate, na.rm = TRUE),
 .groups = 'drop') -> alpha3_summaries


#plot the RMSE
ggplot(alpha3_summaries, aes(x = N_tot, y = RMSE, color = factor(alpha))) +
  geom_point(size = 2) +
  geom_line() +
  facet_wrap(~d) +
  labs( x = "Alpha", y = "RMSE", color = "alpha") +
  theme_minimal()

#plot the mean ID estimate
ggplot(alpha3_summaries, aes(x = N_tot, y = mean_ID, color = factor(alpha))) +
  geom_point() +
  geom_line() +
  facet_wrap(~d
  ) +
  labs(
    x = "N",
    y = "Estimated d",
    color = "alpha"
  ) +
  theme_minimal()

stopCluster(c1)


#function that gives ID for each value for nsim========


ggplot(summary, aes(x = alpha, y = RMSE)) +
  geom_point() +
  geom_line() +
  labs(title = "RMSE vs Alpha for ID Estimation",
       x = "Alpha",
       y = "RMSE") +
  theme_minimal()
summary%>% arrange(RMSE)
fit<- lm(log(RMSE) ~ log(alpha), data = summary)
summary(fit)
fit$coefficients


' now do the same but with the same generated dataset to isolate the effect of alpha on the RMSE'
     




#================================================

#find the optimal alpha for each N_tot and d that minimizes the RMSE








'2. case filtering out combinations of alpha and n that, given 
N_tot, give integer values of n and alpha*n'







"we test how the RMSE varies with alpha fixed the other parameters"


