source("R/simulation_helpers.R")

input_dir <- Sys.getenv("SIMULATION_INPUT_DIR", unset = "outputs/demo_simulations")
output_dir <- Sys.getenv("SIMULATION_OUTPUT_DIR", unset = "outputs")
output_name <- Sys.getenv("SIMULATION_OUTPUT_NAME", unset = "demo_simulation_results")

ensure_dir(output_dir)

paths <- list.files(input_dir, pattern = "^simulations[0-9]+\\.rds$", full.names = TRUE)
if (length(paths) == 0) {
  stop("No simulation result files found in ", input_dir, ". Run scripts/02_run_simulations_demo.R first or set SIMULATION_INPUT_DIR.")
}

results <- do.call(rbind, lapply(paths, readRDS))
saveRDS(results, file.path(output_dir, paste0(output_name, ".rds")))
readr::write_csv(results, file.path(output_dir, paste0(output_name, ".csv")))

message("Wrote ", file.path(output_dir, paste0(output_name, ".rds")))
