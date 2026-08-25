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
neighborhood-size (k) selection, originally proposed for ABIDE, to
estimators that typically rely on a fixed or globally-averaged k.

## Estimators empirically analyzed:

- **ABIDE** (Adaptive Binomial ID Estimator) — pointwise adaptive k selection
- **FCI** (Full Correlation Integral), including multiscale local variant
- **ABID / RABID** (Angle-Based ID, and its curvature-robust variant)
- **Wasserstein-based estimator** (Block et al., 2022), Euclidean and geodesic
  variants are implemented, extending the theoretical implementation of the authors.
  
Python-based implementations (via [DADApy](https://github.com/sissa-data-science/DADApy))
are called from R using `reticulate`.

## Data

- Simulated data: Gaussian, Swiss roll, and other synthetic manifolds with
  known ground-truth dimension
- Real datasets: MNIST, Isomap faces, Wisconsin breast cancer, FRED-MD

## Repository structure

```text
├── Code/           # real datasets (or scripts to fetch them)
├── Data/        # output tables and figures
├── Results/        # entry-point scripts to reproduce experiments
└── README.md
```

## Requirements

- R
- Python via `reticulate`, with `dadapy` installed
- R packages: `foreach`, `doRNG`, `T4transport`, IntrinsicDimension`
