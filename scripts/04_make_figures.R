library(dplyr)
library(ggplot2)
library(tidyr)

source("R/simulation_helpers.R")

ensure_dir("figures")

results_path <- "data/derived_public/public_simulation_results.rds"
if (!file.exists(results_path)) {
  source("scripts/03_aggregate_simulations.R")
}

results <- readRDS(results_path)

plot_data <- results |>
  mutate(
    sampling = ifelse(spcorr == "random", "Random", "Spatially regular"),
    children = factor(children),
    prop_schools = factor(prop_schools)
  )

p1 <- ggplot(plot_data, aes(x = prop_schools, y = accuracy_geo, fill = sampling)) +
  geom_boxplot(outlier.alpha = 0.25) +
  facet_wrap(~ children, labeller = labeller(children = function(x) paste("Children:", x))) +
  labs(x = "Proportion of schools sampled", y = "Classification accuracy", fill = "Sampling") +
  theme_bw(base_size = 12)

ggsave("figures/random_regular_accuracy.pdf", p1, width = 9, height = 5)

p2 <- plot_data |>
  select(accuracy_geo, accuracy_naive, children, sampling) |>
  pivot_longer(starts_with("accuracy"), names_to = "method", values_to = "accuracy") |>
  mutate(method = recode(method, accuracy_geo = "Model-based", accuracy_naive = "Naive")) |>
  ggplot(aes(x = factor(children), y = accuracy, fill = method)) +
  geom_boxplot(outlier.alpha = 0.25) +
  facet_wrap(~ sampling) +
  labs(x = "Children examined per school", y = "Classification accuracy", fill = "Method") +
  theme_bw(base_size = 12)

ggsave("figures/model_vs_naive_accuracy.pdf", p2, width = 9, height = 5)

message("Wrote figures/random_regular_accuracy.pdf and figures/model_vs_naive_accuracy.pdf")
