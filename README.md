# STH Survey Design Reproducibility Code

This repository contains public code and derived outputs for reproducing the decision efficiency analysis (DEA) figure from the soil-transmitted helminth survey design analysis.

## Associated Article

This repository accompanies:

> **ARTICLE TITLE PLACEHOLDER**  
> Authors: **AUTHOR LIST PLACEHOLDER**  
> Journal/preprint: **JOURNAL OR PREPRINT SERVER PLACEHOLDER**  
> DOI/link: **ARTICLE DOI OR URL PLACEHOLDER**

The original survey, school, geospatial, and treatment coverage inputs are not redistributed because they are owned by third parties and require permission from the data providers. The repository therefore supports two reproducibility levels:

1. Recreate `figures/dea.pdf` from aggregated public outputs in `data/derived_public/`.
2. Run a small end-to-end demonstration using synthetic data in `data/synthetic/`.

The full raw-data pipeline can be rerun only by users who have obtained the restricted inputs independently and place them in the expected private data locations.

## Contents

- `R/simulation_helpers.R`: shared helper functions used by the demo simulation and figure scripts.
- `scripts/01_make_synthetic_data.R`: creates synthetic school-level inputs with the same schema required by the simulation.
- `scripts/02_run_simulations_demo.R`: runs a small synthetic simulation study.
- `scripts/03_aggregate_simulations.R`: aggregates per-simulation results into a public summary table.
- `scripts/04_make_dea_figure.R`: recreates `figures/dea.pdf` from the aggregated public outputs.
- `data/derived_public/public_dea_simulation_results.rds`: de-identified aggregated simulation results used by the DEA figure script.

## Quick Start

```r
install.packages(c("dplyr", "ggplot2", "ggpubr", "mgcv", "readr", "scales", "tidyr"))
source("scripts/01_make_synthetic_data.R")
source("scripts/02_run_simulations_demo.R")
source("scripts/03_aggregate_simulations.R")
source("scripts/04_make_dea_figure.R")
```

The demo aggregation is written to `outputs/demo_simulation_results.rds`. The DEA figure script reads the curated public results in `data/derived_public/` and writes `figures/dea.pdf`.

To aggregate a different folder of `simulations*.rds` files, set:

```r
Sys.setenv(SIMULATION_INPUT_DIR = "path/to/results")
Sys.setenv(SIMULATION_OUTPUT_DIR = "outputs")
Sys.setenv(SIMULATION_OUTPUT_NAME = "my_results")
source("scripts/03_aggregate_simulations.R")
```

## Restricted Data

The following are deliberately excluded:

- raw individual survey data
- real school coordinates and school-level covariates
- source geospatial layers
- treatment coverage spreadsheets
- fitted model objects and per-scenario outputs containing sampled school rows

See `data/restricted_PLACEHOLDER.md` for the expected private input categories.
