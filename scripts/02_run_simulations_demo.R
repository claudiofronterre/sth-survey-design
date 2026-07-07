source("R/simulation_helpers.R")

ensure_dir("outputs/demo_simulations")

schools_path <- "data/synthetic/synthetic_schools.rds"
if (!file.exists(schools_path)) {
  source("scripts/01_make_synthetic_data.R")
}

schools <- readRDS(schools_path)

scenarios <- expand.grid(
  prop_schools = c(0.3, 0.6, 1.0),
  children = c(30, 50, 100),
  spcorr = c("random", "regular"),
  design = "not_stratified",
  KEEP.OUT.ATTRS = FALSE
)
scenarios$ID <- seq_len(nrow(scenarios))

n_iterations <- 25
for (iteration in seq_len(n_iterations)) {
  results <- do.call(
    rbind,
    lapply(seq_len(nrow(scenarios)), function(i) {
      run_demo_scenario(schools, scenarios[i, ], iteration)
    })
  )
  saveRDS(results, file.path("outputs/demo_simulations", paste0("simulations", iteration, ".rds")))
}

message("Wrote demo simulation outputs to outputs/demo_simulations")
