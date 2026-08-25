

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

library(foreach)
library(doParallel)
library(doRNG)

cores<-detectCores() 
c1 <-makeCluster(cores - 2)
registerDoParallel(c1)
getDoParWorkers()
stopCluster(c1)

ID_est <- function(data, alpha,N_tot, p=1) {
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

#function to generate n_sim datasets
generate_datasets <- function(dist, N, d, n_sim) {
  datasets <- lapply(1:n_sim, function(i) {
    if (dist == "normal") {
      mvrnorm(N, mu = rep(0, d), Sigma = diag(d))
    } else if (dist == "uniform") {
      matrix(runif(N * d, min = -1, max = 1), nrow = N)
    } else if (dist == "swissroll") {
      intRinsic :: swiss_roll(N, d = d)
    } })
  attr(datasets, "distribution") <- dist
  attr(datasets, "N") <- N
  attr(datasets, "d") <- d
  return(datasets)
}


#==============================================================

res_function(alpha_values = c(3,4,5), datasets = normal, N_grid = data.frame(N_tot = 1000, d = 3))
# ID estimation on each dataset given alpha, N, d values 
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
        id_est <- tryCatch(ID_est(data_i, alpha, N_tot, p = 1))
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




#==============================================================
# OPTIMAL ALPHA CHOICE
#==============================================================
#grid with all combinations of N_tot and alpha==========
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

N1_grid <- expand.grid(N_tot = c(1000, 5000), d = c(3, 10))

all_alpha_pairs <- do.call(rbind,lapply(1:nrow(N1_grid), function(i) {
  row <- N_grid[i, ]
  alpha_n_pairs(N_tot = row$N_tot, alpha_values_N = alpha_values_N, d_true = row$d, min_n = 20)
}))

common_alpha_values <- all_alpha_pairs %>%
  group_by(alpha) %>% 
  filter (n() == nrow (N_grid)) %>%
  ungroup()
common_alpha_values <- unique(common_alpha_values$alpha)
#

#generate datasets for each N_tot and d
set.seed(345)
registerDoRNG(345)

datasets1<-foreach(i = 1:nrow(N1_grid), .export = 'generate_datasets', .packages = 'MASS') %dopar% {
  row <- N1_grid[i, ]
  datasets <- generate_datasets("normal", row$N_tot, row$d, n_sim = 20)
  }

alpha1_values <- c(3, 3.5, 9,9.5, 14.625, 15.5)

#compute the ID
alpha1_res <- res_function(alpha1_values, datasets1, N1_grid)
save(alpha1_res, file = "alpha1_res.RData")
load("/Users/erica/Library/CloudStorage/OneDrive-USI/RESEARCH FOLDER/alpha1_res.RData")
#summaries and plot
alpha1_sum <- alpha1_res %>%
  group_by(N_tot, d, alpha) %>%
  summarize(
    RMSE = sqrt(mean((ID_estimate - d)^2)),
    mean = mean(ID_estimate, na.rm = TRUE),
    sd = sd(ID_estimate),
  .groups = 'drop')

alpha1_sum <- alpha1_sum %>%
    mutate(
    n = N_tot / (2 * (alpha + 1)), 
    n_is_integer = (n %% 1 == 0)
)

min1_RMSE <- alpha1_sum %>%
  group_by(d, N_tot) %>%
  arrange(RMSE, .by_group = TRUE) %>%
  slice_head(n = 2) %>%
  select(d, N_tot, alpha, min_RMSE = RMSE, mean_ID = mean) %>%
  mutate(RMSE_rank = row_number())
#plot
# RMSE plot
p1 <- ggplot(alpha1_sum, aes(x = N_tot, y = RMSE, color = n_is_integer)) +
    facet_wrap(~d, nrow = 2) +
  geom_point() +
  geom_line() +
  scale_x_continuous(breaks = pretty(alpha1_sum$alpha, n = 10)) +
  labs(title = "RMSE vs Alpha", x = "Alpha", y = "RMSE", color = ' alpha') +
  theme_minimal() +
  theme(aspect.ratio = 1)
p1

ggplot(alpha1_sum, aes(x = N_tot, y = mean, color = factor(n_is_integer), group = alpha)) +
  geom_point(size = 2) +
  geom_line() +
  facet_wrap(~d, labeller = label_bquote(cols = d == .(d)), scales = 'free_y', nrow = 2) +
  labs(
    title = "RMSE vs Alpha for each N and d",
    x = "Alpha",
    y = "RMSE",
    color = "N"
  ) +
  theme_minimal()+
  theme(aspect.ratio = 1)
p1
# Mean plot
p2 <- ggplot(alpha1_sum, aes(x = alpha, y = mean, color = n_is_integer)) +
    facet_wrap(d~N_tot, ncol = 2, scales = 'free_y', nrow=2) +
  geom_point() +
  geom_line() +
 geom_hline(aes(yintercept = 3), linetype = 'dashed', color = 'black') +
 geom_hline(aes(yintercept = 10), linetype = 'dashed', color = 'black') +
  scale_x_continuous(breaks = pretty(alpha1_sum$alpha, n = 10)) +
  labs( x = "Alpha", y = "d",
  ) +
  theme_minimal() +
  theme(aspect.ratio = 1, legend.position = "none") 
p2
grid.arrange(p1,p2, ncol =2)


ggplot(alpha1_sum, aes(x = alpha, y = RMSE, color = n_is_integer, linetype = as.factor(d))) +
  geom_point() +
  geom_line(size = 1) +
  facet_wrap(~N_tot, ncol = 2) +
  scale_y_continuous(limits = c(0, 4)) +   # <-- Add this line
  scale_x_continuous(breaks = pretty(alpha1_sum$alpha, n = 10)) +
  labs(
    x = "Alpha",
    y = "RMSE"
  ) +
  theme_minimal() +
  theme(aspect.ratio = 1, legend.position = "none")


ggplot(alpha1_sum, aes(x = alpha, y = mean, color = factor(d), linetype = n_is_integer)) +
  geom_point() +
  geom_line(size = 1) +
  facet_wrap(~N_tot, ncol = 2) +
  geom_hline(yintercept = 3, linetype = 'dashed', color = 'black') +
  geom_hline(yintercept = 10, linetype = 'dashed', color = 'black') +
  scale_y_continuous(limits = c(0, 15)) +   # <-- Add this line
  scale_x_continuous(breaks = pretty(alpha1_sum$alpha, n = 10)) +
  labs(
    x = "Alpha",
    y = "d"
  ) +
  theme_minimal() +
  theme(aspect.ratio = 1, legend.position = "none")

#=============================================================
#FIRST ROBUSTNESS EXPERIMENT ON A BROAD RANGE OF ALPHA VALUES
#=============================================================
#generate datasets ====== 
set.seed(123)
registerDoRNG(123)

alpha_values1 <- c(1.5, seq(2,100, by = 2))
N_tot_values1 <- c(500, 1000, 2000, 5000)
d_tot_values <- c(3,10,30)
n_sim = 20

N_grid1 <- expand.grid(N_tot = N_tot_values1, d = d_tot_values) #N and d grid

#normal datasets
normal1 <- foreach(i = 1:nrow(N_grid1), .export = 'generate_datasets', .packages = 'MASS') %dopar% {
  row <- N_grid1[i, ]
  datasets <- generate_datasets("normal", row$N_tot, row$d, n_sim = n_sim)
}

#for each N and d, we test the ID on 20 replicas ======
normal_alpha_res <- res_function(alpha_values = alpha_values1, datasets = normal1, N_grid = N_grid1)
save(normal_alpha_res, file = "normal_alpha_res.RData")
stopCluster(c1)

#outliers
outliers_normal <- normal_alpha_res %>%
  filter(ID_estimate > 4 * d | ID_estimate < 0) %>%
  group_by(N_tot, d) %>%
     summarize(
    alphas_with_outliers = paste(sort(unique(alpha)), collapse = ", "),
    n_outlier_alphas = n_distinct(alpha),
    .groups = "drop"
  ) %>% print(n= Inf) 

cat(
  kable(outliers_normal, format = "latex", booktabs = TRUE, caption = "Number of outliers for each $\\alpha$") %>%
    kable_styling(latex_options = c("scale_down")),
  file = "outliers_table.tex"
)
#summaries
normal_alpha_summaries <- normal_alpha_res %>%
  group_by(N_tot, d, alpha) %>%
  summarize(
    RMSE = sqrt(mean((ID_estimate - d)^2, na.rm = TRUE)),
    mean_ID = mean(ID_estimate, na.rm = TRUE),
    sd_ID = sd(ID_estimate, na.rm = TRUE),
    .groups = 'drop'
  )

#Plot fixed d = 10 ==========
N1_mean <- normal_alpha_summaries %>%
  filter(alpha != 1.5, d == 10) %>%
  ggplot(aes(x = alpha, y = mean_ID, color = factor(N_tot))) +
    geom_line() +
    geom_hline(aes(yintercept = d), linetype = 'dashed', color = 'black') +
    scale_x_continuous(breaks = pretty(normal_alpha_summaries$alpha, n = 10)) +
    labs(
      x = expression(alpha),
      y = 'ID estimated',
      color = "N_tot",
    ) +
    theme_bw() +
    theme( aspect.ratio = 1,
      legend.position = c(0.98, 0.98), # upper right inside
      legend.justification = c("right", "top"),
      legend.background = element_rect(fill = "white", color = "black")
    )

#Plot fixed N = 1000 =========
N2_mean <- normal_alpha_summaries %>%
  filter(alpha != 1.5, N_tot == 2000) %>%
ggplot( aes(x = alpha, y = mean_ID, color = factor(d))) +
  geom_line() +
  geom_hline(aes(yintercept = 3), linetype = 'dashed', color = 'black') +
  geom_hline(aes(yintercept = 10), linetype = 'dashed', color = 'black') +
  geom_hline(aes(yintercept = 30), linetype = 'dashed', color = 'black') +
  scale_x_continuous(breaks = pretty(normal_alpha_summaries$alpha, n = 10)) +
  labs(
    x = expression(alpha),
    y = 'ID estimated',
    color = "d",
    title = '(b)'
  ) +
  theme_bw() +
  theme(aspect.ratio = 1,
      legend.position = c(0.98, 0.98), # upper right inside
      legend.justification = c("right", "top"),
      legend.background = element_rect(fill = "white", color = "black"))
N1_mean + N2_mean

#total plot of the mean ID=========
normal_alpha_summaries %>%
  filter(alpha != 1.5) %>%
   rename(N = N_tot) %>%
ggplot(aes(x = alpha, y = mean_ID, color = factor(d), linetype = factor(N))) +
  geom_line() +
  geom_hline(data = data.frame(d = d_tot_values), aes(yintercept = d), linetype = 'dashed', color = 'black', linewidth = 0.25) +
  facet_grid(d~N, scales = "free_y",labeller = labeller(d = label_both, N = label_both) )+
  scale_x_continuous(breaks = pretty(normal_alpha_summaries$alpha, n = 5)) +
  labs(
    x = expression(alpha),
    y = "ID estimated",
    color = "d",
    linetype = "N_tot"
  ) +
  theme_bw() +
  theme(aspect.ratio = 1) 
ggsave('normal_mean_plot.png', width = 10, height = 6)
#plot RMSE ================
N1_RMSE <- normal_alpha_summaries %>%
  filter(alpha != 1.5, d == 10) %>%
  ggplot(aes(x = alpha, y = RMSE, color = factor(N_tot))) +
    geom_line() +
    scale_x_continuous(breaks = pretty(normal_alpha_summaries$alpha, n = 10)) +
    labs(
      x = expression(alpha),
      y = 'RMSE',
      color = "N",
      title = '(a)'
    ) +
    theme_bw() +
    theme( aspect.ratio = 1,
      legend.position = c(0.98, 0.85), # upper right inside
      legend.justification = c("right", "top"),
      legend.background = element_rect(fill = "white", color = "black")
    )

N2_RMSE <- normal_alpha_summaries %>%
  filter(alpha != 1.5, N_tot == 2000) %>%
ggplot( aes(x = alpha, y = RMSE, color = factor(d))) +
  geom_line() +
   scale_x_continuous(breaks = pretty(normal_alpha_summaries$alpha, n = 10)) +
  labs(
    x = expression(alpha),
    y = "RMSE",
    color = "d",
    title = '(b)'
  ) +
  theme_bw() +
  theme(aspect.ratio = 1,
      legend.position = c(0.98, 0.85), # upper right inside
      legend.justification = c("right", "top"),
      legend.background = element_rect(fill = "white", color = "black"))

N1_RMSE + N2_RMSE
ggsave('normal_RMSE1_plot.png', width = 10, height = 6)

#total RMSE
normal_alpha_summaries %>%
  filter(alpha != 1.5) %>%
  ggplot(aes(x = alpha, y = RMSE, color = factor(d), linetype = factor(N))) +
  geom_line() +
  facet_grid(d~N, scales = "free_y",labeller = labeller(d = label_both, N = label_both) )+
  scale_x_continuous(breaks = pretty(normal_alpha_summaries$alpha, n = 5)) +
  labs(
    x = expression(alpha),
    y = "ID estimated",
    color = "d",
    linetype = "N_tot"
  ) +
  theme_bw() +
  theme(aspect.ratio = 1) 

#calculate the minimum RMSE for each N and d ======
min_RMSE_normal <- normal_alpha_summaries %>%
  group_by( N_tot, d) %>%
  arrange(RMSE, .by_group = TRUE) %>%
  slice_head(n = 1) %>%
  select(d, N_tot, alpha, min_RMSE = RMSE, mean_ID) %>%
  mutate(RMSE_rank = row_number())

min_RMSE_table <- min_RMSE_normal %>%
  rename(
    "d" = d,
    "N" = N_tot,
    "Optimal $\\alpha$" = alpha,
    "Min RMSE" = min_RMSE,
    "Mean ID" = mean_ID
  ) %>%
  select(N,d, `Optimal $\\alpha$`, `Min RMSE`, `Mean ID`)

cat(
  kable(min_RMSE_table, format = "latex", booktabs = TRUE, digits = 3,
        caption = "Optimal $\\alpha$ and minimum RMSE for each combination of $N$ and $d$.") %>%
    kable_styling(latex_options = c("hold_position", "scale_down"), font_size = 8),
  file = "min_RMSE_table.tex"
)

#=========================================================
# SAME EXPLORATIVE SIMULATION ON OTHER DISTRIBUTIONS
#=========================================================
#Which datasets to use?
'MLE: unit cube, 
on a hypersphere,
 and on the popular “Swiss roll” manifold.'
'with the intRinsic package, we can generate 
Swissroll and a hypersphere datasets'

#swissroll datasets
intRinsic :: Swissroll()
#hypercube datasets ======================================
set.seed(123)
registerDoRNG(123)
n_sim <- 20
'we use the same N_tot and d= 3, d=10, but embed the 
HyperCube in D=4 and D=11'
N1_grid <- expand.grid(N_tot = c(500,1000,2000,5000), d = c(3, 10))  #grid with N_tot and d values

HyperCubes <- foreach(i = 1:nrow(N1_grid), .packages = 'MASS') %dopar% {
  row <- N1_grid[i, ]
  lapply(1:n_sim, function(j)(
    cbind(replicate(row$d, runif(row$N_tot)), 0)
  ))
}
#estimate the ID on these datasets
HyperCube_results <- res_function(alpha_values = alpha_values1, datasets = HyperCubes, N_grid = N1_grid)

#summaries 
Hyp_summaries <- HyperCube_results %>%
 group_by(N_tot, d, alpha) %>%
  summarize(
    RMSE = sqrt(mean((ID_estimate - d)^2, na.rm = TRUE)),
    mean_ID = mean(ID_estimate, na.rm = TRUE),
    sd_ID = sd(ID_estimate, na.rm = TRUE),
    .groups = 'drop'
  )
stopCluster(c1)

#plots====
#mean ID
H1_mean<- Hyp_summaries %>%
  filter(alpha != 1.5) %>%
  ggplot(aes(x = alpha, y = mean_ID, color = factor(N_tot))) +
    geom_line(linewidth = 0.25) +
    facet_grid(~d, scales = "free_y", labeller = label_both) +
    geom_hline(aes(yintercept = d), linetype = 'dashed', linewidth = 0.25, color = 'black') +
    scale_x_continuous(breaks = pretty(Hyp_summaries$alpha, n = 10)) +
    labs(
      x = expression(alpha),
      y = 'ID estimated',
      color = "N",
      title = ' Hypercube' 
    ) +
    theme_bw() +
    theme( aspect.ratio = 1,
      legend.position = c(0.98, 0.98), # upper right inside
      legend.justification = c("right", "top"),
      legend.background = element_rect(fill = "white", color = "black"),
      plot.title = element_text(hjust = 0.1, size = 11)
    )
    
H1_RMSE <- Hyp_summaries %>%
  filter(alpha != 1.5) %>%
  ggplot(aes(x = alpha, y = RMSE, color = factor(N_tot))) +
    geom_line(linewidth = 0.25) +
    facet_grid(~d, scales = "free_y", labeller = label_both) +
    scale_x_continuous(breaks = pretty(Hyp_summaries$alpha, n = 10)) +
    labs(
      x = expression(alpha),
      y = 'RMSE',
      color = "N"
    ) +
    theme_bw() +
    theme( aspect.ratio = 1,
      legend.position = c(0.98, 0.98), # upper right inside
      legend.justification = c("right", "top"),
      legend.background = element_rect(fill = "white", color = "black")
    )
HyperCube_alpha_plot <- H1_mean + H1_RMSE +
  plot_layout(nrow = 2, guides = "collect") &
  theme(legend.position = "bottom")
ggsave('HyperCube_mean_alpha_plot.png',width = 10, height = 10)
#hypersphere datasets=======================
set.seed(345)
registerDoRNG(345)
HyperBall <- foreach(i = 1:nrow(N1_grid), .packages = 'MASS') %dopar% {
  row <- N1_grid[i, ]
  lapply(1:n_sim, function(j)(
   intrinsicDimension :: hyperBall(row$N_tot, d=row$d, n = (row$d +1), sd = 0)
  ))
}

HyperBall_results <- res_function(alpha_values = alpha_values1, datasets = HyperBall, N_grid = N1_grid)

#summaries 
HyperBall_summaries <- HyperBall_results %>%
 group_by(N_tot, d, alpha) %>%
  summarize(
    RMSE = sqrt(mean((ID_estimate - d)^2, na.rm = TRUE)),
    mean_ID = mean(ID_estimate, na.rm = TRUE),
    sd_ID = sd(ID_estimate, na.rm = TRUE),
    .groups = 'drop'
  )

#mean ID
H2_mean<- HyperBall_summaries %>%
  filter(alpha != 2) %>%
  ggplot(aes(x = alpha, y = mean_ID, color = factor(N_tot))) +
    geom_line(linewidth = 0.25) +
    facet_grid(~d, scales = "free_y", labeller = label_both) +
    geom_hline(aes(yintercept = d), linetype = 'dashed', linewidth = 0.25, color = 'black') +
    scale_x_continuous(breaks = pretty(Hyp_summaries$alpha, n = 10)) +
    labs(
      x = expression(alpha),
      y = 'ID estimated',
      color = "N",
      title = ' Hyperball' 
    ) +
    theme_bw() +
    theme( aspect.ratio = 1,
      legend.position = c(0.98, 0.98), # upper right inside
      legend.justification = c("right", "top"),
      legend.background = element_rect(fill = "white", color = "black"),
      plot.title = element_text(hjust = 0.1, size = 11)
    )
    
H2_RMSE <- HyperBall_summaries %>%
filter(alpha != 2) %>%
  ggplot(aes(x = alpha, y = RMSE, color = factor(N_tot))) +
    geom_line(linewidth = 0.25) +
    facet_grid(~d, scales = "free_y", labeller = label_both) +
    scale_x_continuous(breaks = pretty(Hyp_summaries$alpha, n = 10)) +
    labs(
      x = expression(alpha),
      y = 'RMSE',
      color = "N"
    ) +
    theme_bw() +
    theme( aspect.ratio = 1,
      legend.position = c(0.98, 0.98), # upper right inside
      legend.justification = c("right", "top"),
      legend.background = element_rect(fill = "white", color = "black")
    )
HyperBall_alpha_plot <- H2_mean + H2_RMSE +
  plot_layout(nrow = 2, guides = "collect") &
  theme(legend.position = "bottom")

ggsave('HyperBall_alpha_plot.png',width = 10, height = 10)

HyperCube_alpha_plot + HyperBall_alpha_plot +
  plot_layout(ncol = 2, guides = "collect") &
  theme(legend.position = "bottom")

#=======================================================
# OPTIMAL ALPHA FOR GAUSSIAN MANIFOLDS 
#=======================================================
'ALPHA > 1 '
'AND IT also says it is better to have an high value of alpha '
N_tot_values <- c(500,1000,2000,5000)
d_tot_values <- c(3,10,30)
alpha_values <- c(3,4,5,10,15,20,25,30,40)

#Grid with each combination of N and d we want to test 
N_grid <- expand.grid(N_tot = N_tot_values, d = d_tot_values)

#Gaussian datasets for each N and d 
set.seed(234)
registerDoRNG(234)
datasets<-foreach(i = 1:nrow(N_grid), .export = 'generate_datasets', .packages = 'MASS') %dopar% {
  row <- N_grid[i, ]
  datasets <- generate_datasets("normal", row$N_tot, row$d, n_sim = 200)
  }

#check all the datasets
lapply(datasets, function(datasets) lapply(datasets, tail)) 

#on these datasets, we test the ID estimator for different values of alpha
#chose the alpha values that are common to all datasets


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
        id_est <- tryCatch(ID_est(data_i, alpha, N_tot, p = 1))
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

#apply the function for alpha_values==========
alpha2_results <- res_function(alpha_values = alpha_values, datasets = datasets, N_grid = N_grid)

save(alpha2_results, file = "Alpha2_results.RData")
load("/Users/erica/Library/CloudStorage/OneDrive-USI/RESEARCH FOLDER/Alpha2_results.RData")
'add the results for alpha = 30'
#summaries=========================
#outliers
outliers <- alpha2_results %>%
filter(ID_estimate >4*d | ID_estimate < 0) %>%
  group_by(alpha) %>%
  summarize(
    outliers = n()
  )

alpha2_summaries <- alpha2_results %>%
  group_by (N_tot, d, alpha) %>%
  summarize(
    RMSE = sqrt(mean (ID_estimate - d)^2), 
    MAE = abs(mean (ID_estimate - d)^2),
    MedAE = median(abs(ID_estimate - d), na.rm = TRUE),
    MedRE = median(abs((ID_estimate - d) / d), na.rm = TRUE),
    mean_ID = mean(ID_estimate, na.rm = TRUE),
    median = median(ID_estimate, na.rm = TRUE),
 .groups = 'drop')

min_RMSE <-  alpha2_summaries %>%
  group_by(d, N_tot) %>%
  arrange(RMSE, .by_group = TRUE) %>%
  slice_head(n = 1) %>%
  select(d, N_tot, alpha, min_RMSE = RMSE, mean_ID) %>%
  mutate(RMSE_rank = row_number())

min_MedAE <-  alpha2_summaries %>%
  group_by(d, N_tot) %>%
  arrange(MedAE, .by_group = TRUE) %>%
  slice_head(n = 1) %>%
  select(d, N_tot, alpha, min_MedAE = MedAE, mean_ID) %>%
  mutate(MedAE_rank = row_number())


# 1. Crea una tabella con alpha ottimale per RMSE e MedRE
library(dplyr)
library(tidyr)
library(knitr)

# 1. Compute optimal alphas for each metric
tab_alpha <- alpha2_summaries %>%
  group_by( d , N_tot) %>%
  summarize(
    alpha_r = alpha[which.min(RMSE)],
    alpha_m = alpha[which.min(MedAE)]
  ) %>%
  ungroup()
library(kableExtra)
kable(tab_alpha)



median_plot <- ggplot(alpha2_summaries, aes(x = N_tot, y = median, color = factor(alpha))) +
  geom_point(size = 1) +
  geom_line(size = 0.3) +
  facet_wrap(~d, labeller = label_bquote(cols = d == .(d)), scales = "free_y") +
  labs( x = "N", y = "Median ID Estimate", color = "alpha") +
  theme_bw()+
  theme(aspect.ratio = 1)
#plots==================================
#plot the RMSE=======
RMSE_alpha2_plot <- ggplot(alpha2_summaries, aes(x = N_tot, y = RMSE, color = factor(alpha))) +
  geom_point(size = 1) +
  geom_line(size = 0.3) +
  facet_wrap(~d, labeller = label_bquote(cols = d == .(d)), scales = "free_y") +
  labs( x = "N", y = "RMSE", color = "alpha") +
  theme_bw()+
  theme(aspect.ratio = 1, legend.position = "right")

ggsave("RMSE_alpha_plot.png", width = 10, height = 4)

RMSE_N_alpha2_plot <- ggplot(alpha2_summaries, aes(x = alpha, y = RMSE, color = factor(N_tot))) +
  geom_point(size = 1) +
  geom_line( linewidth = 0.3) +
  facet_wrap(~d, labeller = label_bquote(cols = d == .(d)), scales = "free_y") +
  labs( x = "d", y = "RMSE", color = "alpha") +
  theme_bw()+
  theme(aspect.ratio = 1)
ggsave("RMSE_N_plot.png", width = 10, height = 6)
#plot the mean ID estimate =============
MEAN_alpha_plot <- ggplot(alpha2_summaries, aes(x = N_tot, y = mean_ID, color = factor(alpha))) +
  geom_point(size=1) +
  geom_line(size=0.3) +
  facet_wrap(~d, labeller = label_bquote(cols = d == .(d)), as.table = TRUE, scales = "free_y" ) +
  scale_color_discrete() +
  geom_hline(aes(yintercept = d), linetype = 'dashed', color = 'black', linewidth = 0.25) +
  labs(
    x = "N",
    y = "ID estimated",
    color = "alpha"
  ) +
  theme_bw() +  # This gives grey facet backgrounds
  theme(aspect.ratio = 1)

ggsave("MEAN_alpha_plot.png", width = 10, height = 4)

# Plot for d = 3
p3 <- ggplot(filter(alpha2_summaries, d == 3), aes(x = N_tot, y = mean_ID, color = factor(alpha))) +
  geom_point(size = 0.5) +
  facet_wrap(~d, labeller = label_bquote(cols = d == .(d)), scales = "free_y") +
  geom_line(size = 0.25) +
  geom_hline(aes(yintercept = 3), linetype = 'dashed', color = 'black') +
  scale_y_continuous(limits = c(2.5, 4))+
  labs( x='none' y = "d", color = "alpha") +
  theme_bw() +
  theme(aspect.ratio = 1, legend.position = "none")

# Plot for d = 10
p10 <- ggplot(filter(alpha2_summaries, d == 10), aes(x = N_tot, y = mean_ID, color = factor(alpha))) +
  geom_point(size = 0.25) +
  geom_line(size = 0.3) +
  facet_wrap(~d, labeller = label_bquote(cols = d == .(d)), scales = "free_y") +
  geom_hline(aes(yintercept = 10), linetype = 'dashed', color = 'black') +
  scale_y_continuous(limits = c(5, 11), breaks = seq(5,11, 1)) +
  labs( x = "N", y = "d", color = "alpha") +
  theme_bw() +
  theme(aspect.ratio = 1 , legend.position = "right")

# Plot for d = 30
p30 <- ggplot(filter(alpha2_summaries, d == 30), aes(x = N_tot, y = mean_ID, color = factor(alpha))) +
  geom_point(size = 0.25) +
  geom_line(size = 0.3) +
  geom_hline(aes(yintercept = 30), linetype = 'dashed', color = 'black') +
   facet_wrap(~d, labeller = label_bquote(cols = d == .(d)), scales = "free_y") +
  scale_y_continuous(limits = c(10, 35), breaks = seq(10, 35, 5)) +
  labs(  x= 'none'y = "d", color = "alpha") +
  theme_bw() +
  theme(aspect.ratio = 1, legend.position = "none")

# Arrange plots side by side
library(patchwork)
Mean2_alpha_plot <- (p3 + p10 + p30) + 
  plot_layout(ncol = 3, guides = "collect")

ggsave("Mean2_alpha_plot.png", width = 10, height = 4)


 wrap_plots(
  Mean2_alpha_plot, 
  RMSE_alpha2_plot,
  ncol = 1,
  heights = unit(c(10, 10), "cm"),
  guides = "collect"
) 

ggsave("Mean2_RMSE_alpha_plot.png", width = 10, height = 10)
#plot alpha optimal for each N
library(ggplot2)

ggplot(min_MedAE, aes(x = N_tot, y = alpha)) +
  geom_point(size = 2) +
  geom_line( linewidth = 0.25) +
  facet_wrap(~d, labeller = label_bquote(cols = d == .(d)), scales = "free_y") +
  labs( x = "N", y = "alpha", color = "alpha") +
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

#========================================================
registerDoRNG(123)
datasets2<-foreach(i = 1:nrow(N_grid), .export = 'generate_datasets', .packages = 'MASS') %dopar% {
  row <- N_grid[i, ]
  datasets <- generate_datasets("normal", row$N_tot, row$d, n_sim = 50)
  }

prova <- res_function(alpha_values = c(2,5,9, 20,30, 50, 60,100), datasets = datasets2, N_grid = N_grid)
prova_summaries <- prova %>%
  group_by (N_tot, d, alpha) %>%
  summarize(
    RMSE = sqrt(mean (ID_estimate - d)^2), 
    medAE = mean(abs(ID_estimate - d), na.rm = TRUE),
    mean_ID = mean(ID_estimate, na.rm = TRUE),
 .groups = 'drop')

 ggplot(prova_summaries, aes(x = N_tot, y = RMSE, color = factor(alpha))) +
  geom_point(size = 2) +
  geom_line() +
  facet_wrap(~d, labeller = label_bquote(cols = d == .(d)), scales = "free_y") +
  labs( x = "N", y = "RMSE", color = "alpha") +
  theme_minimal()+
  theme(aspect.ratio = 1)

 ggplot(prova_summaries, aes(x = alpha, y = RMSE)) +
  geom_point(size = 2) +
  geom_line() +
  facet_wrap(~d, labeller = label_bquote(cols = d == .(d)), scales = "free_y") +
  labs( x = "N", y = "RMSE")+
  theme_minimal()+
  theme(aspect.ratio = 1)

ggplot(alpha2_summaries, aes(x = alpha, y = mean_ID, color = factor(d))) +
  geom_line() +
  geom_point() +
  facet_wrap(~N_tot, scales = "free_y") +
  labs(
    x = "Alpha",
    y = "Mean ID estimate",
    title = "Convergenza della media ID stimata al variare di alpha"
  ) +
  theme_minimal()+
  theme(aspect.ratio = 1)

 prova_min_RMSE <- prova_summaries %>%
  group_by(d, N_tot) %>%
  arrange(RMSE, .by_group = TRUE) %>%
  slice_head(n = 2)
prova_min_MedAE <- prova_summaries %>%
  group_by(d, N_tot) %>%
  arrange(medAE, .by_group = TRUE) %>%
  slice_head(n = 2)
#========================================================

  
  
d <- 3
N_tot <- 5000
data1 <- generate_datasets("normal", N= 5000, d = 3, n_sim = 20)
rmse_alpha <- function(alpha, datasets, N_tot, d) {
    message("Running with alpha =", alpha)
    res <- foreach(data_i = datasets, .combine = c, .export = 'ID_est', .packages = c("MASS", "transport")) %dopar% {
    tryCatch(ID_est(data_i, alpha, N_tot, p = 2), error = function(e) NA)
  }
  return(sqrt(mean((res - d)^2, na.rm = TRUE)))
}
rmse_alpha( 4,datasets = normal, N_tot = 5000, d = 3)

# Optimize alpha for the given datasets
opt<-optim(
    par = 3,
    fn = rmse_alpha,
    datasets = normal,
    N_tot = 5000,
    d = 3,
    method = "L-BFGS-B",
    lower = ,
    upper = 100
)
alphas <- seq(2, 100, by = 1)
rmse_vals <- sapply(alphas, function(a) rmse_alpha(a, normal, 5000, 3))
plot(alphas, rmse_vals, type = "b")
best_alpha <- alphas[which.min(rmse_vals)]
#function to minimize
N_tot = 5000
alpha = 100

#=========================================================
ID_est <- function (data, alpha, N_tot, p = 1){
    n = N_tot/(2 * (alpha + 1))
    sample1 <- data[1:n, ]
    sample2 <- data[(n + 1):(2 * n), ]
    sample3 <- data[(2 * n + 1):(2 * n + alpha * n), ]
    sample4 <- data[(2 * n + alpha * n + 1):nrow(data), ]
    W1 <- transport :: wasserstein(pp(sample1), pp(sample2), p = p)
    W2 <- transport :: wasserstein(pp(sample3), pp(sample4), p = p)
    d_est <- log(alpha)/(log(W1) - log(W2))
    return(d_est)
}
#swissroll
Swissroll <- Swissroll(n = 1000)
set.seed(123)
norm <- mvrnorm(1000, mu = rep(0,3), Sigma = diag(3))
hist(norm,  breaks = 500)
plot(Swissroll, col = "blue", pch = 19, main = "Swiss Roll Data")

ID_est(norm, alpha = 100, N_tot = 1000, p = 1)

curve(dbeta(x, shape1 = 6, shape2 =6), from = 0, to = 1, n = 1000, col = "blue", lwd = 2,
      main = "Beta Distribution with shape1=2 and shape2=5")
