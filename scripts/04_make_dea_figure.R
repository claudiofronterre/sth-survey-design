library(dplyr)
library(ggplot2)
library(mgcv)
library(ggpubr)

source("R/simulation_helpers.R")

ensure_dir("figures")

results <- readRDS("data/derived_public/public_dea_simulation_results.rds")

cost <- function(schools, children) {
  schools * 200 + schools * children * 10
}

dea_panel <- function(results, country, total_schools, total_children,
                      min_schools, max_schools, min_children, max_children,
                      regular_spcorr = 0.5, label_nudge_x = c(0, 0),
                      label_nudge_y = 2.5, scale = 1) {
  res <- results |>
    filter(country == !!country, design == "not_stratified", spcorr %in% c("random", regular_spcorr)) |>
    group_by(prop_schools, children, spcorr, design) |>
    summarise(
      accuracy_geo = mean(accuracy_geo_naive),
      accuracy_naive = mean(accuracy_naive),
      .groups = "drop"
    )

  target_accuracy <- res |>
    filter(spcorr == "random", children == total_children, prop_schools == 1) |>
    summarise(target = mean(accuracy_naive), .groups = "drop") |>
    pull(target)

  if (length(target_accuracy) != 1 || is.na(target_accuracy)) {
    stop("Could not derive target accuracy for ", country)
  }

  grid <- expand.grid(
    children = seq(min_children, max_children, by = 1),
    schools = seq(min_schools, max_schools, by = 1)
  )

  find_design <- function(spcorr_value, method) {
    df <- res |>
      filter(spcorr == spcorr_value) |>
      group_by(prop_schools, children) |>
      summarise(accuracy = mean(accuracy_geo), .groups = "drop") |>
      mutate(schools = round(prop_schools * total_schools)) |>
      select(children, schools, accuracy)

    fit <- gam(accuracy ~ s(children, schools, k = 10), data = df, method = "REML")
    surface <- grid
    surface$accuracy <- as.numeric(predict(fit, newdata = surface))
    surface$survey_cost <- cost(surface$schools, surface$children)

    candidates <- surface[abs(surface$accuracy - target_accuracy) <= 0.001, ]
    if (nrow(candidates) == 0) {
      candidates <- surface[which.min(abs(surface$accuracy - target_accuracy)), , drop = FALSE]
    }

    best <- candidates[which.min(candidates$survey_cost), , drop = FALSE]
    best$method <- method
    list(best = best, surface = surface)
  }

  regular <- find_design(regular_spcorr, "MBG - Regular")
  random <- find_design("random", "MBG - Random")

  classical <- data.frame(
    children = total_children,
    schools = total_schools,
    accuracy = target_accuracy,
    survey_cost = cost(total_schools, total_children),
    method = "Classical"
  )

  labels <- rbind(regular$best, classical, random$best)
  labels$label <- paste0(labels$method, " (S = ", labels$schools, ", C = ", labels$children, ")")

  ggplot(regular$surface, aes(x = schools, y = children, fill = survey_cost)) +
    geom_raster() +
    geom_point(data = labels[1:2, ], aes(x = schools, y = children), inherit.aes = FALSE) +
    geom_label(
      data = labels[1:2, ],
      aes(x = schools, y = children, label = label),
      inherit.aes = FALSE,
      nudge_x = label_nudge_x,
      nudge_y = label_nudge_y,
      size = 2.5
    ) +
    scale_fill_viridis_c("Survey cost ($)", direction = -1, labels = scales::comma) +
    scale_y_continuous(expand = c(0, 0)) +
    scale_x_continuous(expand = c(0, 0)) +
    labs(
      x = "Number of schools (S)",
      y = "Number of children (C)",
      title = paste0(country, " - Designs with Equivalent Accuracy of ", round(target_accuracy, 2) * 100, "%")
    ) +
    theme_bw(base_size = 10 * scale)
}

gken <- dea_panel(
  results,
  country = "Kenya",
  total_schools = 180,
  total_children = 70,
  min_schools = 30,
  max_schools = 200,
  min_children = 25,
  max_children = 100,
  label_nudge_x = c(11, -7),
  label_nudge_y = 3
)

gzim <- dea_panel(
  results,
  country = "Zimbabwe",
  total_schools = 336,
  total_children = 50,
  min_schools = 30,
  max_schools = 350,
  min_children = 25,
  max_children = 100,
  label_nudge_x = c(54, -32),
  label_nudge_y = 2.5
)

gsle <- dea_panel(
  results,
  country = "Sierra Leone",
  total_schools = 73,
  total_children = 50,
  min_schools = 30,
  max_schools = 100,
  min_children = 25,
  max_children = 75,
  label_nudge_y = 2
)

dea <- ggarrange(gken, gzim, gsle)
ggsave(dea, filename = "figures/dea.pdf", width = 12.5, height = 9)

message("Wrote figures/dea.pdf")
