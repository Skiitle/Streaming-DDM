# Streaming-DDM (Public)

Official code for SRTP project "Probability Density Update Algorithm for Streaming Data" (Southeast University, 2024-2025).

## Overview

This project improves the DDM (Drift Detection Method) algorithm to detect mean and variance drift in normal distributions for streaming data, with Bayesian posterior updates for real-time parameter estimation.

### Key contributions:

- **Algorithm**: Extended DDM from binomial to normal distribution for mean/variance drift detection
- **Bayesian inference**: Derived conjugate prior updates for posterior mean and variance under normal and inverse-gamma priors
- **Implementation**: Both batch and point-wise updating strategies in R
- **Validation**: Simulation experiments demonstrating successful drift detection and parameter recovery under sudden drift scenarios

## Project structure
Streaming-DDM/

├── R/

│ ├── ddm_normal.R # DDM for mean drift detection

│ ├── ddm_variance.R # DDM for variance drift detection

│ ├── update_mean_only.R # Bayesian update (mean only)

│ ├── update_mean_var.R # Bayesian update (mean + variance)

│ └── update_var_only.R # Bayesian update (variance only)

├── docs/

│ ├── ddm_normal_guide.pdf

│ ├── bayesian_update_guide.pdf

│ └── project_report.pdf

├── examples/

└── README.md


---

## Quick Start

### Prerequisites

```r
install.packages(c("R6", "ggplot2", "gridExtra"))
```

### Mean Drift Detection
```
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
```

### Bayesian Update
```
source("R/update_mean_only.R")

processor <- BayesianDDM$new()
processor$process_stream(data_stream)
processor$plot()
```

### License
MIT

## Demo

Run `update_mean_only.R` to see the algorithm in action:

<img width="478" height="589" alt="Image" src="https://github.com/user-attachments/assets/fafb55d7-246e-4c84-bf8e-45040da5732b" />

*Figure: Mean shift detection (red/warning, blue/drift) with sequential Bayesian posterior updates (green).*
