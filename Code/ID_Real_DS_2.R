#!/usr/bin/env Rscript
# Real-data intrinsic-dimension estimates.  This file is self-contained apart
# from Code/ID_functions.R, which only contains function definitions.

options(warn = 1)

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_path <- normalizePath(sub("^--file=", "", script_arg[[1]]), mustWork = TRUE)
project_dir <- dirname(dirname(script_path))
setwd(project_dir)

required_packages <- c("dslabs", "R.matlab", "FNN", "transport", "reticulate")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) {
  stop("Missing required R package(s): ", paste(missing_packages, collapse = ", "))
}

source(file.path("Code", "ID_functions.R"))

data_dir <- file.path(project_dir, "Data")
output_dir <- file.path(project_dir, "Output")
dir.create(data_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
Sys.setenv(MPLCONFIGDIR = file.path(project_dir, ".cache", "matplotlib"))
dir.create(Sys.getenv("MPLCONFIGDIR"), showWarnings = FALSE, recursive = TRUE)

# Keep reticulate on the project Python environment used by the existing code.
python_bin <- file.path(project_dir, "Code", "venv", "bin", "python3")
if (!file.exists(python_bin)) stop("Project Python executable not found: ", python_bin)
reticulate::use_python(python_bin, required = TRUE)
if (!reticulate::py_module_available("pyFCI") || !reticulate::py_module_available("dadapy")) {
  stop("The project Python environment must contain both pyFCI and dadapy.")
}
pyfci <- reticulate::import("pyFCI", convert = FALSE)
dadapy <- reticulate::import("dadapy", convert = FALSE)

safe_estimate <- function(expr, name) {
  tryCatch(expr, error = function(e) {
    message(name, " failed: ", conditionMessage(e))
    NA_real_
  })
}

compute_FCI_py <- function(data, samples = 1000L) {
  data <- unname(as.matrix(data))
  storage.mode(data) <- "double"
  x_norm <- pyfci$center_and_normalize(reticulate::r_to_py(data))
  rho <- pyfci$FCI_MC(x_norm, samples = as.integer(samples))
  fit <- reticulate::py_to_r(pyfci$fit_FCI(rho, samples = as.integer(samples)))
  as.numeric(fit[[1]])
}

compute_ABIDE <- function(data, n_iter = 5L, maxk = min(nrow(data) - 1L, 1000L)) {
  data <- unname(as.matrix(data))
  storage.mode(data) <- "double"
  data_obj <- dadapy$Data(data)
  data_obj$compute_distances(maxk = as.integer(maxk))
  result <- data_obj$return_ids_kstar_binomial(n_iter = as.integer(n_iter))
  ids <- reticulate::py_to_r(result[[1]])
  as.numeric(tail(ids, 1L))
}

abid <- function(x, i, k, nn, raw = FALSE) {
  point <- x[i, , drop = FALSE]
  neighbors <- x[nn[i, ], , drop = FALSE] - point[rep(1L, k), , drop = FALSE]
  norms <- sqrt(rowSums(neighbors^2))
  neighbors <- neighbors[norms > 0, , drop = FALSE]
  norms <- norms[norms > 0]
  if (!length(norms)) return(NA_real_)
  neighbors <- neighbors / norms
  n_neighbors <- nrow(neighbors)
  sum_sq_eigenvalues <- if (n_neighbors <= ncol(neighbors)) {
    sum(tcrossprod(neighbors)^2)
  } else {
    sum(crossprod(neighbors)^2)
  }
  if (raw) (n_neighbors^2 - n_neighbors) / (sum_sq_eigenvalues - n_neighbors) else n_neighbors^2 / sum_sq_eigenvalues
}

compute_ABID <- function(data, k, raw = FALSE) {
  nn <- FNN::get.knn(data, k = k)$nn.index
  estimates <- vapply(seq_len(nrow(data)), abid, numeric(1), x = data, k = k, nn = nn, raw = raw)
  estimates <- estimates[is.finite(estimates)]
  if (!length(estimates)) return(NA_real_)
  mean(estimates)
}

estimators_function <- function(data, alpha = 3, k = 300L) {
  data <- as.matrix(data)
  storage.mode(data) <- "double"
  if (nrow(data) <= k) stop("k (", k, ") must be smaller than the number of observations (", nrow(data), ").")
  c(
    Wasserstein = safe_estimate(ID_est(data, alpha = alpha, N_tot = nrow(data), p = 1), "Wasserstein"),
    FCI_global = safe_estimate(compute_FCI_py(data), "global FCI"),
    ABID = safe_estimate(compute_ABID(data, k = k, raw = FALSE), "ABID"),
    RABID = safe_estimate(compute_ABID(data, k = k, raw = TRUE), "RABID"),
    ABIDE = safe_estimate(compute_ABIDE(data), "ABIDE")
  )
}

output_file <- file.path(output_dir, "ID_Real_DS_results.rds")
results <- list()
save_progress <- function() saveRDS(results, output_file)
validate_dataset <- function(data, name) {
  if (!is.matrix(data) && !inherits(data, "Matrix")) stop(name, " is not a matrix.")
  if (nrow(data) < 2L || ncol(data) < 1L) stop(name, " has invalid dimensions.")
  if (any(!is.finite(data))) stop(name, " contains missing or non-finite values.")
  data
}
run_dataset <- function(name, data) {
  data <- validate_dataset(data, name)
  message("\n=== ", name, " (", nrow(data), " x ", ncol(data), ") ===")
  results[[name]] <<- list(
    status = "completed",
    dimensions = dim(data),
    estimates = estimators_function(data, alpha = 3, k = 300L)
  )
  save_progress()
}

subsample_rows <- function(data, max_rows, seed = 20260814L) {
  if (nrow(data) <= max_rows) return(data)
  set.seed(seed)
  data[sample.int(nrow(data), max_rows), , drop = FALSE]
}

download_with_retry <- function(urls, destination, attempts = 3L) {
  if (file.exists(destination) && file.info(destination)$size > 0L) return(invisible(destination))
  for (url in urls) {
    for (attempt in seq_len(attempts)) {
      temporary <- paste0(destination, ".part")
      unlink(temporary)
      message("Downloading ", basename(destination), " (attempt ", attempt, "): ", url)
      ok <- tryCatch({
        utils::download.file(url, temporary, mode = "wb", method = "libcurl", quiet = FALSE)
        file.exists(temporary) && file.info(temporary)$size > 0L
      }, error = function(e) FALSE, warning = function(w) FALSE)
      if (ok) {
        if (!file.rename(temporary, destination)) stop("Could not move downloaded file to ", destination)
        return(invisible(destination))
      }
    }
  }
  stop("Could not download ", basename(destination), ". Check your internet connection and try again.")
}

record_failure <- function(name, error) {
  results[[name]] <<- list(status = "failed", error = conditionMessage(error))
  save_progress()
  message("\n=== ", name, " failed: ", conditionMessage(error))
}
load_and_run <- function(name, loader) {
  tryCatch(run_dataset(name, loader()), error = function(e) record_failure(name, e))
}

# MNIST: cache the four original byte files.  The original Harvard mirror is
# unreliable, so use the maintained Google-hosted copies instead.
mnist_dir <- file.path(data_dir, "mnist")
dir.create(mnist_dir, showWarnings = FALSE, recursive = TRUE)
mnist_files <- c("train-images-idx3-ubyte.gz", "train-labels-idx1-ubyte.gz",
                 "t10k-images-idx3-ubyte.gz", "t10k-labels-idx1-ubyte.gz")
for (filename in mnist_files) {
  download_with_retry(
    paste0("https://storage.googleapis.com/cvdf-datasets/mnist/", filename),
    file.path(mnist_dir, filename)
  )
}
load_and_run("MNIST_ones", function() {
  mnist <- dslabs::read_mnist(path = mnist_dir)
  mnist$train$images[mnist$train$labels == 1L, , drop = FALSE]
})

load_and_run("ISOMAP_faces", function() {
  R.matlab::readMat(file.path(project_dir, "face_data.mat"))$images |> t()
})

# Full HIVA is 42,678 x 1,617. Exhaustive k-NN and ABIDE distances at that
# size are not practical; use a reproducible 2,000-row sample instead.
load_and_run("HIVA_sample_2000", function() {
  hiva <- R.matlab::readMat(file.path(project_dir, "hiva.mat"))$data
  subsample_rows(hiva, max_rows = 2000L)
})

wdbc_cache <- file.path(data_dir, "wdbc.data")
download_with_retry(
  "https://archive.ics.uci.edu/ml/machine-learning-databases/breast-cancer-wisconsin/wdbc.data",
  wdbc_cache
)
load_and_run("Breast_cancer", function() {
  wdbc <- utils::read.csv(wdbc_cache, header = FALSE)
  scale(as.matrix(wdbc[, -c(1, 2)]))
})

save_progress()
message("\nCompleted. Results saved to: ", output_file)
