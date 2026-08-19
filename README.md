# Geometry-Driven Intrinsic Dimension Estimation

R implementation and empirical benchmarking of several intrinsic dimension (ID)
estimators, developed as part of a bachelor's thesis at Università della
Svizzera italiana (USI).

**Thesis title:** Recent Advances in Geometry-Driven Intrinsic Dimension Estimation
**Author:** Erica Trofimov
**Supervisors:** Prof. Antonietta Mira, Dr. Antonio Di Noia

## Overview

This repository implements and compares multiple approaches to intrinsic
dimension (ID) estimation, with a focus on how geometric assumptions
(Euclidean vs. geodesic distances, local vs. global neighborhood structure)
affect estimation quality. A key contribution is extending adaptive
neighborhood-size (k) selection — originally proposed for GRIDE/ABIDE — to
estimators that typically rely on a fixed or globally-averaged k.

## Estimators implemented

- **GRIDE** (Generalized Ratios ID Estimator)
- **ABIDE** (Adaptive Binomial ID Estimator) — pointwise adaptive k selection
- **FCI** (Full Correlation Integral), including multiscale local variant
- **ABID / RABID** (Angle-Based ID, and its curvature-robust variant)
- **Wasserstein-based estimator** (Block et al., 2022), Euclidean and geodesic
  versions, with adaptively calibrated Sinkhorn regularization

Python-based implementations (via [DADApy](https://github.com/sissa-data-science/DADApy))
are called from R using `reticulate`.

## Data

- Simulated data: Gaussian, Swiss roll, and other synthetic manifolds with
  known ground-truth dimension
- Real datasets: MNIST, Isomap faces, Wisconsin breast cancer, FRED-MD

## Repository structure

├── R/              # estimator implementations and pipeline code
├── data/           # real datasets (or scripts to fetch them)
├── results/        # output tables and figures
├── scripts/        # entry-point scripts to reproduce experiments
└── README.md

## Requirements

- R (version...)
- Python via `reticulate`, with `dadapy` installed
- R packages: `foreach`, `doRNG`, `T4transport`, IntrinsicDimension`, # geometry-driven-id-estimation
R implementation and benchmarking of geometry-driven intrinsic dimension estimators (GRIDE, ABIDE, FCI, ABID/RABID, Wasserstein-based), including an extension of adaptive k-selection across estimators. Bachelor's thesis, USI.
