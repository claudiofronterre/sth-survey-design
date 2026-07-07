source("R/simulation_helpers.R")

ensure_dir("data/synthetic")

schools <- make_synthetic_schools()
saveRDS(schools, "data/synthetic/synthetic_schools.rds")

message("Wrote data/synthetic/synthetic_schools.rds")
