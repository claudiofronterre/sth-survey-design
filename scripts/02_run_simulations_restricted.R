# This script mirrors the production HPC simulation workflow.
# It requires restricted inputs that are not distributed in this repository.

library(PrevMap)
library(dplyr)
library(geoR)

source("R/prevmap_functions.R")

task_id <- as.integer(Sys.getenv("SGE_TASK_ID", unset = "1"))
job_id <- Sys.getenv("JOB_ID", unset = "local")
job_name <- Sys.getenv("JOB_NAME", unset = "restricted")

output_dir <- file.path("outputs", job_name, job_id)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

schools <- readRDS("data/restricted/schools_with_true_prevalence.rds")
fit <- readRDS("data/restricted/baseline_sth_geostat_fit.rds")

cov_names <- c("evi", "lst_day", "lst_night", "ph_soil", "region")

f_linear <- as.formula(paste("logitp ~", paste(cov_names, collapse = "+")))
f_binom <- update(f_linear, prev ~ .)
f_geo_binom <- update(f_linear, positive ~ .)

phi <- coef(fit)[["phi"]]

scenarios <- expand.grid(
  prop_schools = c(0.3, seq(0.4, 1, by = 0.2)),
  children = c(30, 50, 70, 100),
  spcorr = c("random", 0.37),
  design = "not_stratified",
  KEEP.OUT.ATTRS = FALSE
)
scenarios$ID <- seq_len(nrow(scenarios))
schools$ID <- seq_len(nrow(schools))

children_values <- unique(scenarios$children)
schools_data <- lapply(children_values, function(children) {
  schools$examined <- children
  schools$positive <- rbinom(nrow(schools), size = schools$examined, prob = schools$true_prev)
  as.data.frame(schools)
})

for (i in seq_len(nrow(scenarios))) {
  message("Task ", task_id, ": scenario ", scenarios$ID[i])

  geo_binomial3 <- NULL
  while (is.null(geo_binomial3)) {
    schools_i <- schools_data[[which(scenarios$children[i] == children_values)]]
    nschools <- round(scenarios$prop_schools[i] * 180)

    if (scenarios$spcorr[i] == "random") {
      sample_id <- sample(nrow(schools_i), nschools)
    } else {
      delta <- practicalRange(
        cov.model = "exp",
        phi = phi,
        correlation = as.numeric(as.character(scenarios$spcorr[i]))
      )
      sample_id <- geo_sample(
        xy.all = schools_i[c("utm_x", "utm_y")],
        n = nschools,
        delta = delta,
        k = 0,
        id = TRUE
      )
    }

    sampled <- schools_i[sample_id, ]
    sampled$logitp <- with(sampled, elogit(positive, examined))
    sampled$prev <- sampled$positive / sampled$examined

    fit_binom <- glm(f_binom, family = "binomial", weights = examined, data = sampled)

    try({
      geo_linear <- linear.model.MLE(
        formula = f_linear,
        coords = ~ utm_x + utm_y,
        data = sampled,
        start.cov.pars = c(phi, 0.5),
        kappa = 0.5,
        messages = FALSE,
        method = "nlminb"
      )

      cmcmc <- list(
        control.mcmc.MCML(n.sim = 10000, burnin = 2000, thin = 8),
        control.mcmc.MCML(n.sim = 10000, burnin = 2000, thin = 8),
        control.mcmc.MCML(n.sim = 65000, burnin = 5000, thin = 6)
      )

      par0 <- as.numeric(coef(fit_binom))
      p <- length(par0)
      par0 <- c(par0, as.numeric(coef(geo_linear)[(p + 1):(p + 3)]))

      for (j in seq_along(cmcmc)) {
        init_cov_pars <- c(par0[p + 2], par0[p + 3] / par0[p + 1])
        model <- binomialMCML(
          formula = f_geo_binom,
          units.m = ~ examined,
          coords = ~ utm_x + utm_y,
          data = sampled,
          par0 = par0,
          control.mcmc = cmcmc[[j]],
          kappa = 0.5,
          start.cov.pars = init_cov_pars,
          method = "nlminb",
          messages = FALSE,
          plot.correlogram = FALSE
        )
        par0 <- as.numeric(coef(model))
      }

      geo_binomial3 <- model
    })
  }

  predictions <- spatial_pred(
    geo_binomial3,
    grid.pred = schools_i[c("utm_x", "utm_y")],
    predictors = schools_i,
    control.mcmc = cmcmc[[3]],
    save.sim = FALSE,
    type = "joint",
    messages = FALSE,
    plot.correlogram = FALSE
  )

  prev_samples <- plogis(predictions$samples)
  county_prev <- data.frame(county = schools_i$county, prev_samples) |>
    joint_aprev()

  out <- list(
    summaries = county_prev,
    fitted_coef = coef(geo_binomial3),
    predicted = rowMeans(prev_samples),
    scenario = scenarios[i, ],
    task_id = task_id
  )

  saveRDS(out, file.path(output_dir, paste0("scenario", scenarios$ID[i], "_iteration", task_id, ".rds")))
}
