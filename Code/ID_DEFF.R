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
library('foreach')
library('doParallel')
library('doRNG')
library("rsimsum")

# ==================================================================


# PARAMETERS ================================
n <- 500      # Pn and P'n sample size 
d <- 6          # Intrinsic dimension 
D <- 20         # Ambient Dimension
alpha <- 4
N_tot <- 2*(alpha +1)*n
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

ID_est(data = data, alpha = alpha, n = n, p = 2) # test the function on the data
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

#parallel loop for n_sim datasets ==========
ID_simulation <- function(n_sim, n, alpha, mu, sigma, p=2){
  foreach(i = 1:n_sim, .combine=c , .export= "ID_est", .packages = c("MASS", "transport")) %dorng% {   #the foreach package stores the output in a list
    #generate multivariate data 
    data_i <- mvrnorm( 2*(alpha +1)*n, mu, sigma)
    #estimate the intrinsic dimension
    ID_est(data_i, alpha,n, p=2)
    }
}
ID_sim_results <- ID_simulation (n_sim, n, alpha, mu,sigma, p=2)
ID_results_df <-data.frame (ID_estimate = ID_sim_results , d =d)
 stopCluster(c1)
#ID sim results for different number of simulations
"save(ID_rep_outputs_df, session=sessionInfo(),) #save the results"

# PLOT ==================================
# Sort the dataframe in ascending order
ID_results_df_sorted <- data.frame(ID_estimate=ID_results_df[order(ID_results_df$ID_estimate), ])
View(ID_results_df_sorted)
# Line plot of estimated ID across simulations
# Histogram with density curve
ggplot(ID_results_df_sorted, aes(x = ID_estimate)) +
  geom_histogram(aes(y = ..density..), bins = 50, fill = "skyblue", color = "black", alpha = 0.7) +
  geom_vline(xintercept=6, color='blue', linetype='dashed', size=0.5) +
  geom_density(color = "red", size = 0.5) +
  labs(title = "Empirical Distribution of Estimated Intrinsic Dimension",
       x = "Estimated ID",
       y = "Density") +
  theme_minimal()

plot(
   1:n_sim,
   ID_results_df$ID_estimate,
   type = "l",
   xlab = "number of simulations",
   ylab = "estimate of ID",
   main = "Computing ID by Monte Carlo"
)
abline(d, 0,
       col = "red")
#save the plot in the environment

#==============================================================
#1st EXPERIMENT
#==============================================================
"This experiment analyses the robustness of the ID estimator
going into high dimensionality"

#values of d
d_values <- c(2,3,6,10,20,30,60)

d_values <- c(2:5)
#ID function for each d ================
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
ID_d_function(d = 2, n_sim, n, alpha, p=2) 

#apply the function to all d values ==================
all_d_results <- foreach (d = d_values, .combine = rbind, .export = c("ID_d_function"), .packages = c("MASS", "transport")) %dorng% {
  all_res <- ID_d_function(d, n_sim, n, alpha, p=2)
}
save(all_d_results, file = "all_d_results.RData") #save the results
View(all_d_results)

#outliers ? 
all_d_results %>%
group_by(d) %>%
filter(ID_estimate > 3*d | ID_estimate < d/3)

#find the mean and MSE for each d ======================
d_summaries <- all_d_results %>%
group_by(d) %>%
summarise(
  mean = mean(ID_estimate),
  bias = mean(ID_estimate - d),
  sd = sd(ID_estimate, na.rm = TRUE),
  MSE = mean((ID_estimate - d)^2),
  RMSE = sqrt (MSE)
) %>% 
as.data.frame()
View(d_summaries)

#Plot of the summaries ===================================
d_plot <- ggplot(d_summaries, aes(x = d)) +
  geom_point(aes(y = mean, color = "Mean ID"), size = 2) +
  labs(
    title = NULL,
    x = "Intrinsic Dimension (d)",
    y = "Value",
  ) +
  #plot values 
  geom_point(aes(x = d, y= d), size = 2) +
  geom_line(aes(y = mean, color = "Mean ID")) +
  geom_line(aes(y = RMSE, color = "RMSE")) +
  geom_line(aes(y = d, color = "True d"), size = 1) +
  geom_errorbar(
    aes(ymin = mean - 1.96*sd, ymax = mean + 1.96*sd),
    width = 0.2, color = "blue", size = 0.5
  ) +
  scale_color_manual(
    name = "Values",
    values = c("Mean ID" = "blue", "RMSE" = "red", "True d" = "black")
  ) +
  scale_x_continuous(
    breaks = d_values,         
    labels = d_values) +
  scale_y_continuous(
    breaks = d_values,         
    labels = d_values) +
  theme_light()
print(d_plot)
ggsave('d_ID_Plot.png', plot = d_plot, width = 10, height = 6)
#fit the MSE to a function of d
fit <- lm(MSE_ID ~ d, data = d_summaries)
summary(fit)
plot(d_values, fit$fitted.values, type = "b", col = "red",
     xlab = "Intrinsic Dimension (d)", ylab = "Fitted MSE",
     main = "Fitted MSE vs Intrinsic Dimension")


#================================================================
# 2nd EXPERIMENT
# ===============================================================
'Analysis of the asymptotic behavior of the ID estimator.
Fixed d, how MSE varies at the increase of n'
alpha <-4 
d <- 3
n_sim <- 500  #nr of simulations
N_tot_values <- c(500,
  1000, 2000, 3000, 5000) #N = 2*(alpha +1)*n



#parallel loop ID estimation for all N_tot values ===========================
all_asymptotic_results <- foreach (N_tot_values = N_tot_values, .combine = rbind, .export=c("ID_d_function", "ID_est"), .packages = c("MASS", "transport")) %dorng%{
      n_i <- N_tot_values / (2 * (alpha + 1)) # n for each N_tot
      #ID estimation funciton on n_sim datasets
      all_n_res<- ID_d_function( d, n_sim, n=n_i, alpha, p=2)  
      return(all_n_res)
  }
View(all_asymptotic_results)
save(all_asymptotic_results, file = "all_asymptotic_results.RData")

#===========================================================
# Data analysis ============================================

filter(all_asymptotic_results, ID_estimate < 0)     #nr of negative estimates, all at low N_tot
filter (all_asymptotic_results, ID_estimate > 4 * d) %>%
group_by(N_tot) %>% 
  summarise(n = n()) #nr of outliers for each N_tot, we can see that they belong to low values of N_tot
quantile(all_asymptotic_results$ID_estimate, c(0.95, 0.99))   #quantile of ID_estimate

filter(all_asymptotic_results, ID_estimate > 0 & ID_estimate > 4 * d) # Filter out negative estimates and outliers

filter(all_asymptotic, ID_estimate < 0 )

filtered_results <- all_asymptotic_results %>%
  filter(ID_estimate > 0) %>% # Filter out negative estimates
  filter(ID_estimate < 4 * d) # Filter out outliers

# Data frame with summaries =======================================
n_summaries_df1 <- all_asymptotic_results %>% 
  filter(ID_estimate > 0)  %>% # Filter out negative estimates
  filter (ID_estimate < 4 * d) %>% # Filter out outliers
  group_by(N_tot) %>%
  summarise(
    mean_ID = mean(ID_estimate, na.rm = TRUE),
    MSE_ID = mean((ID_estimate - d)^2, na.rm = TRUE),
    RMSE_ID = sqrt(mean((ID_estimate - d)^2, na.rm = TRUE)),
  ) %>% 
  as.data.frame()
View(n_summaries_df1)

n_summaries_df <- all_asymptotic_results %>%
  filter(ID_estimate > 0)  %>% # Filter out negative estimates
  group_by(N_tot) %>%
  summarise(
    mean_ID = mean(ID_estimate, na.rm = TRUE),
    MSE_ID = mean((ID_estimate - d)^2, na.rm = TRUE),
    RMSE_ID = sqrt(mean((ID_estimate - d)^2, na.rm = TRUE)),
  ) %>% 
  as.data.frame()
View(n_summaries_df)

  'in n_summaries we just keep the estimates that are not negative and not outliers'

fit <- lm(mean_ID ~ N_tot, n_summaries_df)
summary(fit)
plot(fit)
# Plot the MSE and RMSE against N_tot
ggplot(n_summaries_df, aes(x = N_tot)) +
  geom_line(aes(y = MSE_ID, color = "MSE"), size = 1) +
  geom_line(aes(y = RMSE_ID, color = "RMSE"), size = 1) +
  labs(title = "MSE and RMSE vs N_tot",
       x = "N_tot",
       y = "Value") +
  scale_color_manual(
    name = "Metrics",
    values = c("MSE" = "red", "RMSE" = "blue")
  ) +
  theme_minimal()


#Plot all results=====================================

Positive_results <- all_asymptotic_results %>%
  filter(ID_estimate > 0)
# Plot 1: ID estimate vs N_tot



#2
plot(Positive_results$N_tot, Positive_results$ID_estimate, type = 'o', col = 'red',
     xlab = 'N_tot', ylab = 'MSE', main = 'MSE vs N_tot')

## PLOT summaries ==================================
N_plot <- ggplot(n_summaries_df, aes(x=N_tot, y=mean_ID)) +
geom_errorbar(aes(ymin = mean_ID - sqrt(MSE_ID), ymax = mean_ID + sqrt(MSE_ID)), width = 0.2, color = '#50a2ab') +
geom_point(color='#106568') +
geom_line( color='#106568', size = 1) +
geom_hline(aes(yintercept = d), color = 'black') +
scale_x_log10(  breaks = c(100, 200, 300, 400, 500, 1000, 2000, 3000, 5000),
                 labels = c("100", "200", "300", "400", "500", "1000", "2000", "3000", "5000")) +
labs( title = NULL,
     x = "N",
     y = "ID Estimate") +
     theme_light() +
     theme(aspect.ratio = 1/2, 
          plot.margin = margin(0.1, 10, 10, 0.1),
           plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
           axis.title.x = element_text(size = 12),
           axis.title.y = element_text(size = 12),
           axis.text.x = element_text(size = 10),
           axis.text.y = element_text(size = 10)) 
View(N_plot)
ggsave("N_ID_plot.png", plot = N_plot, width = 6, height = 4, units = "in", dpi = 300)




'all_asymptotic_results$method <- "ID_estimator"
s1 <- simsum(all_asymptotic_results, estvarname = "ID_estimate", se= NULL, true = 3, methodvar = "N_tot", by = c('ID_estimate', 'N_tot'))
summary (s1)
View(all_asymptotic_results)
autoplot(s1, type='est_density')'
#dataset without methods column
all_asymptotic_results_no_method <- all_asymptotic_results %>%
  select(-method)


'NEXT:
- How to fit MSE and RMSE to a function of N_tot and compare it with 1/sqrt(N_tot) ?
- how to plot the MSE and RMSE against N_tot?'

'NEXT:
- NOISE: generate random n_sim data with noise ( / 10^x) and estimate ID
- plot the ID estimates against noise levels
- compare the results with the clean data'


#===========================================================================
#NOISE EXPERIMENT
#===========================================================================
#ADD NOISE  ===============================
dataNoise <- addNoise(data, D, sd = sigma/100)
ID_noise <- numeric(length(sigma_noise))
sigma_noise <-10^seq(1, 6, 1) 

# ID for different noise variance levels
foreach(i in seq_along(sigma_noise)) {

  dataNoise <- addNoise(data, D, sd= sigma_2 /sigma_noise[i])  #noise added

  ID_noise[i]<- ID_est(dataNoise, alpha, p=2)
  }

ID_noise_results <- data.frame(sigma_noise, ID_noise)
print(ID_noise_results)
# PLOT ==================================

plot(ID_noise_results$sigma_noise, ID_noise_results$ID_noise, type='l', col='blue'
     , xlab='Noise level (sigma)', ylab='Estimated ID', main='ID Estimation with Noise')
#sequence of noise levels scaled by ^10


all_noise_function < - foreach (sigma_noise = seq(10, 10^6, 10), .combine = rbind, .export=c("addNoise", "ID_est"), .packages = c("MASS", "transport")) %dorng% {
  #generate multivariate data
  data_i <- mvrnorm(2 * (alpha + 1) * n, mu, sigma)
  #add noise
  dataNoise_i <- addNoise(data_i, D, sd=sigma_noise)
  #estimate ID
  ID_est(dataNoise_i, alpha, p=2)
}





ID_noise_results <- matrix(nrow=n_sim, ncol=length(sigma_noise))
  #loop for datasets 
    for (i in 1:n_sim) {
      data_i <- mvrnorm(2 * (alpha + 1) * n, mu, sigma)
      #loop for noise variance levels
        for (j in seq_along(sigma_noise)) {
         dataNoise_i <- addNoise(data_i, D, sd=sigma_noise[j])  # noise added
  #ID results
  ID_noise_results[i, j] <- ID_est(dataNoise_i, alpha, p=2)
  }
}











data <- data.frame(time = rep(1:100, 3), value = cumsum(rnorm(300)), group = rep(letters[1:3], each = 100))

# Create a line plot with multiple lines
ggplot(data, aes(x = time, y = value, color = group)) +
  geom_line() +
  labs(title = "Line Plot with Multiple Lines", x = "Time", y = "Value")

###############
## Example 6 ##
###############
# Show multi-dimensional data with simple models (OLS regression)
# Create some simulated data
set.seed(123)
data <- data.frame(x = rnorm(100), y = rnorm(100), z = rnorm(100), group = sample(letters[1:3], 100, replace = TRUE))

# Create a combined plot with multiple geometries
ggplot(data, aes(x = x, y = y, color = group)) +
  geom_point() +
  geom_smooth(method = "lm", se = FALSE) +
  labs(title = "Combined Plot with Multiple Geometries", x = "X-axis", y = "Y-axis")



save(sessionInfo(), file = "session_info.RData") 