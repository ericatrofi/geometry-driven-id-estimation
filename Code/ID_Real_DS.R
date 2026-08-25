library(dslabs)
library(R.matlab)
library(dplyr)
library(tidyr)
library(ggplot2)
source("Code/ID_functions.R")
source("Code/ID_plot_style.R")

set.seed(123)
project_root <- getwd()
data_dir <- file.path(project_root, "Data")
dir.create(data_dir, showWarnings = FALSE, recursive = TRUE)
#  set the place to download the data on the folder 'Data'

timed_estimator <- function(data, dataset_name, estimator_name, alpha = 3, k = 300) {
  start_time <- Sys.time()
  value <- tryCatch(
    estimators_function(
      data,
      alpha = alpha,
      k = k,
      estimators = estimator_name
    ),
    error = function(e) e
  )
  end_time <- Sys.time()
  elapsed_sec <- as.numeric(difftime(end_time, start_time, units = "secs"))

  if (inherits(value, "error")) {
    return(data.frame(
      dataset = dataset_name,
      estimator = estimator_name,
      estimate = NA_real_,
      time_sec = elapsed_sec,
      status = "failed",
      message = conditionMessage(value),
      stringsAsFactors = FALSE
    ))
  }

  # estrai il numero dalla lista/oggetto ritornato
  est_num <- suppressWarnings(as.numeric(unlist(value)[1]))

  data.frame(
    dataset = dataset_name,
    estimator = estimator_name,
    estimate = est_num,
    time_sec = elapsed_sec,
    status = "ok",
    message = NA_character_,
    stringsAsFactors = FALSE
  )
}

run_all_estimators <- function(data, dataset_name, alpha = 3, k = 100) {
  estimator_list <- c("Wasserstein", "global FCI", "ABID", "RABID", "ABIDE")
  do.call(
    rbind,
    lapply(estimator_list, function(est) {
      timed_estimator(data, dataset_name, est, alpha = alpha, k = k)
    })
  )
}

library(dplyr)
library(knitr)
library(kableExtra)

make_id_table <- function(results, dataset_name, caption, label, filename) {

  table <- results %>%
    filter(dataset == dataset_name) %>%
    mutate(
      estimator = recode(
        estimator,
        "global FCI" = "FCI"
      )
    ) %>%
    select(
      Estimator = estimator,
      `ID` = estimate,
      `Time (s)` = time_sec
    ) %>%
    mutate(
      `ID` = round(`ID`, 2),
      `Time (s)` = round(`Time (s)`, 2)
    ) %>%
    kable(
      format = "latex",
      booktabs = TRUE,
      caption = caption,
      label = label,
      align = c("l", "c", "c")
    ) %>%
    kable_styling(
      latex_options = "hold_position"
    )

  # Save the .tex file inside data_dir
  writeLines(
    as.character(table),
    file.path(data_dir, filename)
  )
}

# Tabella riassuntiva LaTeX + CSV: righe = dataset, prima colonna dopo
# il dataset (opzionale) = d atteso/range, poi una colonna per stimatore
# con solo la stima (nessun tempo). Salva sia <filename>.tex che
# <filename>.csv dentro data_dir.
make_id_latex_table <- function(results, filename, estimator_order = NULL,
                                 dataset_order = NULL, dataset_labels = NULL,
                                 d_ref = NULL, d_ref_header = "d atteso",
                                 digits = 2,
                                 caption = "Intrinsic dimension estimates on real datasets.",
                                 label = "tab:real_datasets") {

  wide <- results %>%
    mutate(estimator = recode(estimator,
                               "global FCI" = "FCI (global)",
                               "local FCI"  = "FCI (local)")) %>%
    select(dataset, estimator, estimate) %>%
    pivot_wider(names_from = estimator, values_from = estimate)

  has_dref <- !is.null(d_ref)
  if (has_dref) {
    # d_ref: vettore nominato dataset -> stringa (es. "9-13"), assegnato
    # sulla base dei valori grezzi di 'dataset' PRIMA di dataset_labels
    wide <- wide %>% mutate(.d_ref = unname(d_ref[as.character(dataset)]))
  }

  est_cols <- setdiff(names(wide), c("dataset", ".d_ref"))
  if (!is.null(estimator_order)) est_cols <- estimator_order
  wide <- wide %>% select(dataset, dplyr::any_of(".d_ref"), all_of(est_cols))

  if (!is.null(dataset_order)) {
    wide <- wide %>% mutate(dataset = factor(dataset, levels = dataset_order)) %>% arrange(dataset)
  }
  if (!is.null(dataset_labels)) {
    wide <- wide %>% mutate(dataset = recode(as.character(dataset), !!!dataset_labels))
  }

  wide <- wide %>% mutate(across(all_of(est_cols), ~ round(.x, digits)))

  out <- wide %>% rename(Dataset = dataset)
  if (has_dref) {
    out <- out %>% mutate(.d_ref = ifelse(is.na(.d_ref), "--", .d_ref))
    names(out)[names(out) == ".d_ref"] <- d_ref_header
  }

  write.csv(out, file.path(data_dir, paste0(filename, ".csv")), row.names = FALSE)

  align <- c("l", rep("c", ncol(out) - 1))
  tex <- out %>%
    kable(format = "latex", booktabs = TRUE, caption = caption, label = label,
          align = align, digits = digits) %>%
    kable_styling(latex_options = c("hold_position", "scale_down"))

  writeLines(as.character(tex), file.path(data_dir, paste0(filename, ".tex")))
  message("Salvati: ", filename, ".tex e ", filename, ".csv in ", data_dir)
  invisible(out)
}
# IMAGE REPRESENTATION DATASETS ==================================================

# =======================================
# 1st DATASET - MNIST 1 digits 
# =======================================
mnist_dir <- file.path(data_dir, "mnist")
dir.create(mnist_dir, showWarnings = FALSE, recursive = TRUE)

mnist <- read_mnist(
  path = NULL,
  download = FALSE,
  destdir = tempdir(),
  url ="https://web.archive.org/web/20200623002706/http://yann.lecun.com/exdb/mnist/",
  keep.files = TRUE
)

str(mnist)
# merge train and test sets
mnist$train$images <- rbind(mnist$train$images, mnist$test$images)
mnist$train$labels <- c(mnist$train$labels, mnist$test$labels)
mnist$test <- NULL
# select just the 1s 
X <- mnist$train$images
y <- mnist$train$labels
X <- X[y == 1,, drop = FALSE]
y <- y[y == 1]
dim(X)

# ID estimates 
mnist_results <- run_all_estimators(X, "MNIST_1_digits", alpha = 3, k = 100L)
print(mnist_results)

# latex table to include in the thesis
make_id_table(
  results = mnist_results,
  dataset_name = "MNIST_1_digits",
  caption = "Intrinsic dimension estimates and computational time for the MNIST dataset.",
  label = "tab:mnist_id",
  filename = "table_mnist.tex"
)

# image of the first 20 digits
png(file.path(data_dir, "mnist_1_digits.png"), width = 800, height = 400)
par(mfrow = c(2, 10), mar = c(0.5, 0.5, 0.5, 0.5))
for (i in 1:20) {
  image(matrix(X[i, ], nrow = 28, byrow = TRUE)[, 28:1], col = gray.colors(256), axes = FALSE)
}
dev.off()

# 2nd DATASET - ISOMAP =================================================
library(RnavGraphImageData)

# read dataset
iso_dir <- file.path(data_dir, "isomap")
dir.create(iso_dir, showWarnings = FALSE, recursive = TRUE)

isomap <- readMat(file.path(iso_dir, "face_data.mat"))

# prepare dataset
str(isomap)  
names(isomap)

isomap <- t(isomap$images)
str(isomap)
dim(isomap)

# estimate ID with each estimator, including computing time ======

isomap_results <- run_all_estimators(isomap, "ISOMAP_faces", alpha = 3, k = 100L)
print(isomap_results)

make_id_table(
  results = isomap_results,
  dataset_name = "ISOMAP_faces",
  caption = "Intrinsic dimension estimates and computational time for the ISOMAP faces dataset.",
  label = "tab:isomap_id",
  filename = "table_isomap.tex"
)


# 3rd DATASET - CIFAR-10 ================



# Protein and genomics ===========================
# 2nd DATASET - HIVA ================
hiva_dir <- file.path(data_dir, "hiva")
dir.create(hiva_dir, showWarnings = FALSE, recursive = TRUE)
hiva <- readMat(file.path(hiva_dir, "hiva.mat"))
str(hiva)
print(object.size(hiva), units = "Gb")
str(hiva$data)


hiva_res <- estimators_function(hiva$data, alpha = 3, k = 300)

hiva_sub <- hiva$data[sample.int(nrow(hiva$data), 2000), , drop = FALSE]

hiva_results <- run_all_estimators(hiva_sub, "HIVA_sample_2000", alpha = 3, k = 100L)
# 3rd DATASET - GENOMICS ========




# 4th DATASET - breast cancer ===================
wisc_dir <- file.path(data_dir, "wdbc")
dir.create(wisc_dir, showWarnings = FALSE, recursive = TRUE)

# get dataset 
url <- "https://archive.ics.uci.edu/ml/machine-learning-databases/breast-cancer-wisconsin/wdbc.data"
wdbc_data <- read.csv(file.path(wisc_dir, "wdbc.data"), header = FALSE)

# train data: remove first two columns (ID and diagnosis), scale the rest
X <- as.matrix(wdbc_data[, -c(1, 2)])
X_scaled <- scale(X)
dim(X_scaled)

# estimate ID 
wdbc_results <- run_all_estimators(X_scaled, "Breast_cancer", alpha = 3, k = 100L)
print(wdbc_results)

make_id_table(
  results = wdbc_results,
  dataset_name = "Breast_cancer",
  caption = "Intrinsic dimension estimates and computational time for the Breast Cancer Wisconsin dataset.",
  label = "tab:wdbc_id",
  filename = "table_wdbc.tex"
)


# ECONOMICS DATA =====================

# ============================================================
# STEP 1 — Download current FRED-MD
# ============================================================
library(BVAR)
fred_raw <- read_csv("Data/Fred_md/2018-09.csv", show_col_types = FALSE)
dim(fred_raw) 
head(fred_raw)

# First row contains the McCracken-Ng transformation codes
# First column contains the observation date

fred_data <- fred_raw[-1, -1]

fred_data <- as.data.frame(
  lapply(fred_data, as.numeric)
)

colnames(fred_data) <- colnames(fred_raw)[-1]


# ============================================================
# STEP 2 — Apply McCracken–Ng transformations
# ============================================================

fred_stationary <- fred_transform(
  fred_data,
  type = "fred_md",
  na.rm = FALSE
)

cat("After transformation:",
    nrow(fred_stationary), "×",
    ncol(fred_stationary), "\n")


# ============================================================
# STEP 3 — Remove outliers
# McCracken–Ng: > 10 IQR from median
# ============================================================

remove_outliers <- function(x) {

  med <- median(x, na.rm = TRUE)
  iqr <- IQR(x, na.rm = TRUE)

  if (is.na(iqr) || iqr == 0) {
    return(x)
  }

  x[abs(x - med) > 10 * iqr] <- NA

  return(x)
}

fred_clean <- as.data.frame(
  lapply(fred_stationary, remove_outliers)
)



# ============================================================
# STEP 4 — Remove variables with >5% missing values
# ============================================================

na_fraction <- colMeans(is.na(fred_clean))

fred_clean <- fred_clean[
  ,
  na_fraction <= 0.05,
  drop = FALSE
]

cat("Variables remaining:",
    ncol(fred_clean), "\n")


# ============================================================
# STEP 5 — Remove observations containing remaining NA
# ============================================================

fred_complete <- fred_clean[
  complete.cases(fred_clean),
  ,
  drop = FALSE
]

cat("Complete observations:",
    nrow(fred_complete), "\n")


# ============================================================
# STEP 6 — Standardize
# ============================================================

fred_scaled <- scale(fred_complete)

# Convert to matrix
data_fredmd <- as.matrix(fred_scaled)

rownames(data_fredmd) <- NULL

cat("FINAL DIMENSIONS:",
    nrow(data_fredmd), "×",
    ncol(data_fredmd), "\n")

# ══════════════════════════════════════════════════════════════════════════════
# ID estimation

fredmd_results <- run_all_estimators(fred_scaled, "fred-md", alpha = 3, k = 100L)
print(fredmd_results)



# POLISHED RESULTS ==========================================================

all_results <- rbind(mnist_results, isomap_results,  wdbc_results)

summary_table <- aggregate(
  cbind(estimate, time_sec) ~ dataset + estimator,
  data = all_results,
  FUN = function(x) c(mean = mean(x, na.rm = TRUE), sd = sd(x, na.rm = TRUE))
)
library(dplyr)
library(tidyr)
library(stringr)

# colonne pulite per i nomi degli stimatori
all_results2 <- all_results %>%
  mutate(estimator = str_replace_all(estimator, " ", "_"))

# stime: una colonna per stimatore
summary_estimates <- mnist_results %>%
  select(dataset, estimator, estimate) %>%
  pivot_wider(
    names_from = estimator,
    values_from = estimate
  )

# tempi: una colonna per stimatore
summary_times <- mnist_results %>%
  select(dataset, estimator, time_sec) %>%
  pivot_wider(
    names_from = estimator,
    values_from = time_sec,
    names_prefix = "time_"
  )

# tabella finale
summary_table <- summary_estimates %>%
  left_join(summary_times, by = "dataset") %>%
  mutate(across(where(is.numeric), ~ round(.x, 2)))

summary_table


library(knitr)
library(kableExtra)

tex_tab <- summary_table %>%
  kable(
    format = "latex",
    booktabs = TRUE,
    row.names = FALSE,
    caption = "Real datasets: ID estimates and computation times"
  ) %>%
  add_header_above(c(
    " " = 1,
    "Wasserstein" = 2,
    "global FCI" = 2,
    "ABID" = 2,
    "RABID" = 2,
    "ABIDE" = 2
  )) %>%
  kable_styling(latex_options = c("hold_position", "scale_down"))

cat(as.character(tex_tab), file = file.path(data_dir, "real_datasets_table.tex"))



######## POSTER
d_ref <- c(
  MNIST_1_digits = "8-12",
  ISOMAP_faces   = "3",
  Breast_cancer  = "5-8"
)
make_id_latex_table(
  all_results, "real_datasets_table",
  d_ref = d_ref,
  caption = "Intrinsic dimension estimates on real datasets.",
  label = "tab:real_datasets"
)
