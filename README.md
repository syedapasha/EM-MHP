<p align="center">
  <h1>EM-MHP</h1>
  <p>Parameter estimation for marked Hawkes processes.</p>
  <p align="center">
    <a href="https://github.com/your-org/EM-MHP/actions/workflows/build.yml">
      <img src="https://img.shields.io/github/actions/workflow/status/your-org/EM-MHP/build.yml?branch=main&label=Build&logo=github&style=for-the-badge" alt="Build Status">
    </a>
    <a href="https://github.com/your-org/EM-MHP/blob/main/LICENSE">
      <img src="https://img.shields.io/github/license/your-org/EM-MHP?style=for-the-badge" alt="License">
    </a>
    <a href="https://github.com/your-org/EM-MHP/pulls">
      <img src="https://img.shields.io/badge/PRs-Welcome-brightgreen.svg?style=for-the-badge" alt="PRs Welcome">
    </a>
    <a href="https://github.com/your-org/EM-MHP/stargazers">
      <img src="https://img.shields.io/github/stars/your-org/EM-MHP?style=for-the-badge" alt="GitHub Stars">
    </a>
  </p>
</p>

## The Strategic "Why"

> The accurate modeling and prediction of event sequences, particularly those where events carry specific attributes or "marks," poses a significant challenge in fields ranging from finance to neuroscience. Traditional methods often struggle with the complexity of marked Hawkes processes, leading to suboptimal parameter estimation, reduced predictive power, and a limited understanding of underlying interaction mechanisms. This gap hinders robust decision-making and scientific discovery.

**EM-MHP** addresses this critical need by providing a robust and efficient Expectation-Maximization (EM) algorithm specifically designed for marked Hawkes processes. This solution enables researchers and practitioners to achieve superior parameter estimation, unlocking a more profound, data-driven understanding of dynamic event cascades and empowering more accurate forecasting and analysis.

## Key Features

*   ✨ **Robust EM Algorithm**: Implements an Expectation-Maximization algorithm for precise and stable parameter estimation of marked Hawkes processes.
*   📊 **Synthetic Data Generation**: Includes tools (`data_gen.r`) for generating realistic marked Hawkes process data, ideal for testing, simulation, and educational purposes.
*   📈 **Comprehensive Plotting Utilities**: Offers a suite of R scripts (`plots.r`, `gen_mpp_plots.r`) to visualize event sequences, intensity functions, and model diagnostics for insightful analysis.
*   ✅ **Model Validation & Residual Analysis**: Incorporates residual analysis capabilities (`residual.r`) to rigorously assess model fit and identify areas for improvement, ensuring model reliability.
*   🚀 **Streamlined Workflow**: Provides a clear `main.r` script to orchestrate the entire process from data generation to parameter estimation and visualization, simplifying user interaction.
*   🔄 **Reproducible Research**: Designed with clear modularity, facilitating easy extension, modification, and reproduction of results for academic and industrial applications.

## Technical Architecture

EM-MHP is built upon the statistical computing environment of R.

```
.
├── 📄 data_gen.r          # Script for generating synthetic marked Hawkes process data.
├── 📄 em.r                # Core implementation of the EM algorithm for parameter estimation.
├── 📄 gen_mpp_plots.r     # Utilities for generating specific plots related to marked point processes.
├── 📄 main.r              # Main script to orchestrate the workflow (data generation, EM, plotting).
├── 📄 mpp.RData           # Example or generated data file (RData format) for marked point processes.
├── 📄 plots.r             # General plotting functions for visualizing results and data.
└── 📄 residual.r          # Script for performing residual analysis to validate model fit.
```

## Operational Setup

### Prerequisites

To run EM-MHP, you need to have R installed on your system.

*   **R**: Download and install the latest version of R from the [CRAN website](https://cran.r-project.org/).

### Installation

Follow these steps to get EM-MHP up and running on your local machine:

1.  **Clone the repository**:
    ```bash
    git clone https://github.com/your-org/EM-MHP.git
    cd EM-MHP
    ```

2.  **Install R packages**:
    The project relies on several R packages. While specific dependencies are not listed in the manifest, common packages for statistical modeling and plotting often include `ggplot2`, `dplyr`, and `stats`. You may need to install them if you encounter errors:
    ```R
    # Open R console
    install.packages("ggplot2")
    install.packages("dplyr")
    # Add any other specific packages required by the scripts (e.g., 'MASS', 'optimx', etc.)
    ```
    *Note: Please refer to the individual R scripts for exact package dependencies, which may need to be installed using `install.packages()`.*

3.  **Run the main script**:
    Execute the `main.r` script from your R console to run the EM algorithm, generate data, and produce plots.
    ```R
    # Open R console in the project directory or set working directory
    # setwd("/path/to/EM-MHP") # if not already in the directory
    source("main.r")
    ```
    This will execute the full workflow as defined in `main.r`.

