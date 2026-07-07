# Restricted Inputs

The original analysis used restricted data that are not redistributed in this public repository.

Private inputs required for a full rerun include:

- individual-level STH survey observations
- school location lists
- geospatial boundaries and raster covariates
- treatment coverage records
- fitted geostatistical model objects derived from restricted inputs

The restricted rerun script expects:

- `data/restricted/schools_with_true_prevalence.rds`
- `data/restricted/baseline_sth_geostat_fit.rds`

The public scripts use synthetic data for demonstration and aggregated simulation outputs for figure reproduction.
