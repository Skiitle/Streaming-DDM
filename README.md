# Streaming-DDM

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![R](https://img.shields.io/badge/R-%3E%3D%204.0-blue)](https://www.r-project.org/)
[![Paper](https://img.shields.io/badge/Paper-结题报告-red)](docs/final_report.pdf)

DDM-based drift detection and Bayesian updating for streaming data. Official implementation for the project *"面向流数据的概率密度更新算法研究"* (2025-2026).

---

## Overview

We propose a unified framework combining **Drift Detection Method (DDM)** and **Bayesian conjugate priors** for online monitoring of normally distributed streaming data. Inspired by the need for real-time adaptation in data streams (e.g., transaction data, medical monitoring), our method detects sudden drift in distribution parameters and updates posterior estimates incrementally.

### Key Contributions

- **Improved DDM for normal distributions** – Extends classical DDM (Gama et al., 2004) to detect mean and variance drift in Gaussian streams.
- **Bayesian conjugate updating** – Leverages Normal and Normal-Inverse-Gamma priors for efficient posterior updates upon drift detection.
- **Multi-drift support** – Handles sequential drift events by resetting detection statistics and reusing posterior estimates as new priors.
- **Visualization tools** – Built-in plotting for tracking drift detection points and posterior parameter evolution.

---

## Repository Structure
Streaming-DDM/
├── R/
│ ├── ddm_normal.R # DDM for mean drift detection
│ ├── ddm_variance.R # DDM for variance drift detection
│ ├── update_mean_only.R # Bayesian update (mean only, fixed variance)
│ ├── update_mean_var.R # Bayesian update (mean + variance)
│ └── update_var_only.R # Bayesian update (variance only)
├── docs/
│ ├── ddm_normal_guide.pdf # Algorithm documentation (in Chinese)
│ ├── bayesian_update_guide.pdf
│ └── final_report.pdf # Project conclusion report
├── examples/ # Usage examples and visualizations
└── README.md


---

## Quick Start

### Prerequisites

```r
install.packages(c("R6", "ggplot2", "gridExtra"))
```
Mean Drift Detection

source("R/ddm_normal.R")

set.seed(13)
data_stream <- c(rnorm(800, mean = 0), rnorm(400, mean = 3))

detector <- DDMNormal$new(min_num_instances = 30)

for (x in data_stream) {
  detector$add_element(x)
  if (detector$detected_change()) {
    print(paste("Drift detected at sample", detector$sample_count))
    break
  }
}
