ensure_dir <- function(path) {
  if (!dir.exists(path)) dir.create(path, recursive = TRUE, showWarnings = FALSE)
  invisible(path)
}

elogit <- function(y, m) {
  log((y + 0.5) / (m - y + 0.5))
}

cut_class <- function(x, thresholds = c(0, 0.02, 0.1, 0.2, 0.5, 1)) {
  cut(x, breaks = thresholds, include.lowest = TRUE, right = FALSE, labels = FALSE)
}

make_synthetic_schools <- function(n_schools = 180, n_counties = 16, seed = 20260707) {
  set.seed(seed)

  county <- sprintf("county_%02d", rep(seq_len(n_counties), length.out = n_schools))
  region <- rep(c("COAST", "NYANZA", "RIFT VALLEY", "WESTERN"), length.out = n_schools)
  county_shift <- rnorm(n_counties, 0, 0.35)
  names(county_shift) <- sprintf("county_%02d", seq_len(n_counties))

  dat <- data.frame(
    school_id = seq_len(n_schools),
    county = county,
    region = factor(region),
    utm_x = runif(n_schools, 0, 220),
    utm_y = runif(n_schools, 0, 160),
    evi = rnorm(n_schools),
    lst_day = rnorm(n_schools),
    lst_night = rnorm(n_schools),
    ph_soil = rnorm(n_schools)
  )

  eta <- -1.5 +
    0.35 * dat$evi -
    0.08 * dat$lst_day +
    0.25 * dat$lst_night -
    0.05 * dat$ph_soil +
    county_shift[dat$county]

  dat$true_prev <- plogis(eta)
  dat$exprob <- as.numeric(dat$true_prev >= 0.2)
  dat
}

regular_sample <- function(xy, n, delta) {
  remaining <- seq_len(nrow(xy))
  selected <- integer()

  while (length(selected) < n && length(remaining) > 0) {
    id <- sample(remaining, 1)
    selected <- c(selected, id)
    dist_to_id <- sqrt((xy$utm_x[remaining] - xy$utm_x[id])^2 +
      (xy$utm_y[remaining] - xy$utm_y[id])^2)
    remaining <- setdiff(remaining[dist_to_id >= delta], selected)
  }

  if (length(selected) < n) {
    selected <- c(selected, sample(setdiff(seq_len(nrow(xy)), selected), n - length(selected)))
  }

  selected
}

county_prevalence <- function(data, value_col) {
  stats::aggregate(data[[value_col]], list(county = data$county), mean) |>
    stats::setNames(c("county", value_col))
}

scenario_accuracy <- function(truth, estimate, thresholds = c(0, 0.02, 0.1, 0.2, 0.5, 1)) {
  merged <- merge(truth, estimate, by = "county", all.x = TRUE)
  mean(cut_class(merged$true_prev, thresholds) == cut_class(merged$estimate, thresholds), na.rm = TRUE)
}

run_demo_scenario <- function(schools, scenario, iteration, thresholds = c(0, 0.02, 0.1, 0.2, 0.5, 1)) {
  set.seed(100000 + iteration * 1000 + scenario$ID)

  nschools <- round(scenario$prop_schools * nrow(schools))
  schools$examined <- scenario$children
  schools$positive <- stats::rbinom(nrow(schools), schools$examined, schools$true_prev)

  if (scenario$spcorr == "random") {
    sample_id <- sample(seq_len(nrow(schools)), nschools)
  } else {
    sample_id <- regular_sample(schools[c("utm_x", "utm_y")], nschools, delta = 25)
  }

  sampled <- schools[sample_id, ]
  sampled$prev <- sampled$positive / sampled$examined

  fit <- stats::glm(
    cbind(positive, examined - positive) ~ evi + lst_day + lst_night + ph_soil + region,
    family = stats::binomial(),
    data = sampled
  )

  schools$estimate <- as.numeric(stats::predict(fit, newdata = schools, type = "response"))

  truth <- county_prevalence(schools, "true_prev")
  model_estimate <- county_prevalence(schools, "estimate")

  naive <- stats::aggregate(sampled$prev, list(county = sampled$county), mean) |>
    stats::setNames(c("county", "estimate"))

  data.frame(
    accuracy_geo = scenario_accuracy(truth, model_estimate, thresholds),
    accuracy_naive = scenario_accuracy(truth, naive, thresholds),
    accuracy_geo_naive = scenario_accuracy(truth, model_estimate, thresholds),
    prop_schools = scenario$prop_schools,
    children = scenario$children,
    spcorr = scenario$spcorr,
    design = scenario$design,
    ID = scenario$ID,
    iteration = iteration
  )
}
