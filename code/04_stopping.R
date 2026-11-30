# 04_stopping.R
# Stopping point: how many respondents each Phase 1 sample needed before its
# Penta3 estimate (and its OPV3 and MCV1 estimates) was both stable and precise
# Reproduces: no report item; writes output/clean/stopping.rds, the stopping
# points that 13_cost.R reports in Table 14, Figures 18 and 21 and Annex Table
# L2, and the RDS paths that 09_rds_vbs.R draws in Annex Figure E2; writes the
# design-consistent stopping point to output/results/
# Runtime: about 35 minutes on 15 cores (several hours on one)

# Setup ----

pacman::p_load(survey, RDS, parallel, tidyverse)

source("code/functions.R")

# Data ----

frames <- read_rds("output/clean/frames.rds")
estimates <- read_rds("output/clean/estimates.rds")
variance <- read_rds("output/clean/variance.rds")

# the Phase 1 samples, the tracer antigen and the other primary antigens followed along the same
# orders, and the outcomes traced along the realised RDS orders
samples <- c(
  "eth_phase1_hh", "eth_phase1_cbe", "eth_phase1_rds", "eth_phase1_vbs",
  "som_phase1_hh", "som_phase1_cbe", "som_phase1_rds", "som_phase1_vbs"
)
rds_samples <- c("eth_phase1_rds", "som_phase1_rds")
tracer <- "penta_3p_clean"
order_outcomes <- c(tracer, "opv_3p_clean", "measles_1p_clean")
realised_outcomes <- c(tracer, "opv_3p_clean", "measles_1p_clean", "zero_dose")

# stopping criterion: within 5 pp of the final estimate and a 95% CI at most 10 pp wide,
# counted from 10% of the sample (at least 50 respondents)
max_drift <- 0.05
max_ci_width <- 0.10
floor_share <- 0.10
floor_min <- 50

# 200 random enrolment orders per sample; RDS, whose estimator is slow, uses
# 100 orders and refits every 10th respondent
n_orders <- c(hh = 200, cbe = 200, rds = 100, vbs = 200)
n_step <- c(hh = 1, cbe = 1, rds = 10, vbs = 1)

# a VBS interview site used on at most a quarter of the field days is an
# excursion, and its consecutive days move together
excursion_share <- 0.25

# a modelled stopping point is not estimated beyond 1.5 times the sample
extrapolation_cap <- 1.5

# fits run in parallel, one R session per core but one
cores <- max(1L, detectCores() - 1L)

# Analysis ----

## Enrolment order ----
# Respondents in enrolment order: field day, consent time, record. CBE was keyed in later, so
# within a day it is ordered by record, and records without a recoverable day come last.
enrolment_order <- function(sample) {
  respondents <- analytic_respondents(frames[[sample]], sample)
  if (str_detect(sample, "cbe")) respondents$t_end_consent <- as.POSIXct(NA)
  arrange(respondents, is.na(date), date, is.na(t_end_consent), t_end_consent, key)
}

# order every sample
orders <- map(set_names(samples), enrolment_order)

# each sample's directly reported children, keyed by respondent
cohorts <- map(set_names(samples), \(sample) {
  cohort <- direct_cohort(frames[[sample]], sample)
  cohort$key <- if (str_detect(sample, "cbe")) cohort$record_id else cohort$record_ix
  cohort
})

## Prefix estimates ----
# One outcome among the children of a set of respondents, by each method's own estimator; in RDS
# a respondent whose recruiter is not in the set is a seed, and zero-dose shares the Penta1 seed.
fit_prefix <- function(sample, keys, outcome = tracer) {
  cohort <- cohorts[[sample]][cohorts[[sample]]$key %in% keys, ]
  method <- str_extract(sample, "[a-z]+$")
  if (method %in% c("hh", "cbe")) {
    if (method == "cbe") cohort <- mutate(cohort, cluster_id = cluster, record_ix = record_id)
    design <- svydesign(id = ~ cluster_id + record_ix, weights = ~weight, nest = TRUE, data = mutate(cohort, weight = 1))
    result <- survey_proportion(design, outcome)
  } else if (method == "vbs") {
    cohort$weight <- vbs_weight(cohort, sample)
    design <- svydesign(id = ~record_ix, weights = ~weight, data = cohort)
    result <- survey_proportion(design, outcome)
  } else {
    orphan <- cohort$seed_participant == "No" & !cohort$id_referring %in% cohort$id_participant_calc
    cohort$seed_participant[orphan] <- "Yes"
    cohort$id_referring[orphan] <- NA
    nodes <- rds_network(cohort, outcome)
    design <- as.rds.data.frame(
      nodes,
      id = "id_participant_calc", recruiter.id = "id_referring",
      network.size = "degree", population.size = population_size[[sample]]
    )
    seed_field <- if (outcome == "zero_dose") "penta_1p_clean" else outcome
    seed <- derived_seed(sample_seed(sample), paste0("rds_outcome/", seed_field))
    result <- suppressWarnings(rds_proportion(design, cohort, outcome, population_size[[sample]], seed))
  }
  c(estimate = result$estimate, standard_error = result$standard_error, ci_lower = result$ci_lower, ci_upper = result$ci_upper, ci_width_pp = 100 * (result$ci_upper - result$ci_lower))
}

# sample sizes at which the estimate is refitted, from the floor to the full sample
prefix_grid <- function(n_final, step = 1) {
  start <- ceiling(max(floor_min, floor_share * n_final))
  unique(c(seq(start, n_final, by = step), n_final))
}

# refit along one enrolment order (a vector of respondent keys)
fit_path <- function(sample, keys, grid, outcome) {
  map(grid, \(n) fit_prefix(sample, keys[seq_len(n)], outcome)) |>
    reduce(rbind) |>
    as_tibble() |>
    mutate(n = grid, .before = 1)
}

# refit the first n respondents of the realised order, or along a random order
fit_realised <- function(n, sample, outcome) fit_prefix(sample, orders[[sample]]$key[seq_len(n)], outcome)
fit_order <- function(perm, sample, grid, outcome) fit_path(sample, orders[[sample]]$key[perm], grid, outcome)

## Stopping criteria ----
# Stability: first n after the last excursion of more than 5 pp from the final estimate; precision: first n
# after the last CI wider than 10 pp. The stopping point is the later, missing if either still fails at the end.
first_stable <- function(n, estimate) {
  outside <- which(abs(estimate - estimate[length(estimate)]) > max_drift)
  if (length(outside) == 0) n[1] else if (max(outside) >= length(n)) NA_real_ else n[max(outside) + 1]
}

first_precise <- function(n, ci_width_pp) {
  above <- which(ci_width_pp / 100 > max_ci_width)
  if (length(above) == 0) n[1] else if (max(above) >= length(n)) NA_real_ else n[max(above) + 1]
}

stopping_points <- function(path) {
  stability_n <- first_stable(path$n, path$estimate)
  precision_n <- first_precise(path$n, path$ci_width_pp)
  tibble(stability_n, precision_n, stopping_n = if_else(is.na(stability_n) | is.na(precision_n), NA_real_, pmax(stability_n, precision_n)))
}

## Parallel sessions ----
# Each session loads the estimators and the cohorts once.
# start the sessions and give them what the fits need
sessions <- makeCluster(cores)
invisible(clusterEvalQ(sessions, {
  pacman::p_load(survey, RDS, tidyverse)
  source("code/functions.R")
}))
clusterExport(sessions, c("cohorts", "orders", "tracer", "fit_prefix", "fit_path", "fit_realised", "fit_order"))

## Realised enrolment order ----
# Estimate and 95% CI at every sample size along the realised order: Penta3 in every sample,
# and OPV3, MCV1 and zero-dose in RDS.
realised_path <- function(sample, outcome) {
  grid <- prefix_grid(nrow(orders[[sample]]))
  fits <- parLapplyLB(sessions, grid, fit_realised, sample = sample, outcome = outcome)
  tibble(
    sample = sample, outcome = outcome, n = grid, estimate = map_dbl(fits, "estimate"),
    ci_lower = map_dbl(fits, "ci_lower"), ci_upper = map_dbl(fits, "ci_upper"), ci_width_pp = map_dbl(fits, "ci_width_pp")
  )
}

# refit Penta3 in every sample and the other outcomes in RDS
realised <-
  c(
    map(samples, \(sample) realised_path(sample, tracer)),
    map(rds_samples, \(sample) map(setdiff(realised_outcomes, tracer), \(outcome) realised_path(sample, outcome))) |> list_flatten()
  ) |>
  list_rbind()

## Random enrolment orders ----
# Only the order is redrawn, keeping field logistics: HH cluster-days to realised day slots; CBE within day;
# RDS seeds in place, recruits after their recruiter; VBS day blocks (excursion runs together). One seed per order.
shuffle <- function(rows) rows[sample.int(length(rows))]

# field day of each respondent in realised order (undated CBE records last)
field_day <- function(order) {
  day <- as.integer(factor(order$date))
  day[is.na(day)] <- max(c(0L, day), na.rm = TRUE) + 1L
  day
}

# HH: cluster-days to daily slots, then respondents within days
permute_hh <- function(order) {
  day <- field_day(order)
  unit_key <- paste(day, order$cluster_id)
  unit <- match(unit_key, unique(unit_key))
  n_units <- max(unit)
  first_row <- match(seq_len(n_units), unit)
  unit_day <- day[first_row]
  unit_cluster <- order$cluster_id[first_row]
  unit_rows <- split(seq_along(unit), factor(unit, levels = seq_len(n_units)))
  slots <- sort(unit_day)
  for (attempt in 1:1000) {
    assigned <- integer(n_units)
    assigned[sample.int(n_units)] <- slots
    if (!anyDuplicated(paste(assigned, unit_cluster))) break
  }
  map(seq_len(max(day)), \(d) shuffle(unlist(unit_rows[which(assigned == d)], use.names = FALSE))) |> unlist()
}

# CBE: respondents within each field day
permute_cbe <- function(order) {
  day <- field_day(order)
  split(seq_along(day), factor(day, levels = seq_len(max(day)))) |>
    map(shuffle) |>
    unlist(use.names = FALSE)
}

# VBS: blocks of field days (a run of consecutive days at an excursion site
# is one block), then respondents within each day
venue_day_blocks <- function(day, site) {
  days <- sort(unique(day))
  block <- set_names(seq_along(days), days)
  for (s in unique(na.omit(site))) {
    site_days <- sort(unique(day[!is.na(site) & site == s]))
    if (length(site_days) / length(days) > excursion_share) next
    runs <- split(site_days, cumsum(c(1, diff(site_days) != 1)))
    for (run in runs[lengths(runs) >= 2]) {
      merged <- unique(block[as.character(run)])
      block[block %in% merged] <- min(merged)
    }
  }
  split(days, match(block, sort(unique(block))))
}

permute_vbs <- function(order) {
  day <- field_day(order)
  day_rows <- split(seq_along(day), factor(day, levels = seq_len(max(day))))
  blocks <- venue_day_blocks(day, order$int_location)
  perm <- integer(0)
  for (block in blocks[sample.int(length(blocks))]) {
    for (d in sort(block)) perm <- c(perm, shuffle(day_rows[[d]]))
  }
  perm
}

# RDS: seeds in place, recruits drawn from those whose recruiter is enrolled
permute_rds <- function(order) {
  n <- nrow(order)
  is_seed <- is.na(order$id_referring)
  recruiter <- match(order$id_referring, order$id_participant_calc)
  recruits <- split(which(!is_seed), factor(recruiter[!is_seed], levels = seq_len(n)))
  perm <- integer(n)
  available <- integer(0)
  for (slot in seq_len(n)) {
    if (is_seed[slot]) {
      pick <- slot
    } else {
      j <- sample.int(length(available), 1)
      pick <- available[j]
      available[j] <- available[length(available)]
      available <- available[-length(available)]
    }
    perm[slot] <- pick
    available <- c(available, recruits[[pick]])
  }
  perm
}

# draw the orders of one sample, each under its own seed
draw_orders <- function(sample) {
  method <- str_extract(sample, "[a-z]+$")
  permute <- switch(method, hh = permute_hh, cbe = permute_cbe, rds = permute_rds, vbs = permute_vbs)
  map(seq_len(n_orders[[method]]), \(b) {
    seed <- derived_seed(study_seed, sprintf("stopping_rule_resampling/%s/%04d", str_replace(sample, "phase", "phase_"), b))
    withr::with_seed(seed, permute(orders[[sample]]), .rng_kind = "Mersenne-Twister", .rng_normal_kind = "Inversion", .rng_sample_kind = "Rejection")
  })
}

# draw every sample's orders
permutations <- map(set_names(samples), draw_orders)

# refit each sample along each of its random orders, for Penta3, OPV3 and MCV1
resampled <- imap(permutations, \(perms, sample) {
  method <- str_extract(sample, "[a-z]+$")
  grid <- prefix_grid(nrow(orders[[sample]]), n_step[[method]])
  map(order_outcomes, \(outcome) {
    paths <- parLapplyLB(sessions, perms, fit_order, sample = sample, grid = grid, outcome = outcome)
    list_rbind(set_names(paths, seq_along(paths)), names_to = "order") |> mutate(outcome = outcome, order = as.integer(order), .before = 1)
  }) |>
    list_rbind()
})


## Stopping point over orders ----
# Median, 10th and 90th percentile over orders; an order that never meets the criterion counts at the
# full sample, and a percentile falling among those orders is missing.
order_stopping <-
  resampled |>
  imap(\(paths, sample) {
    paths |>
      group_by(outcome, order) |>
      group_modify(\(path, key) stopping_points(path)) |>
      ungroup() |>
      mutate(sample = sample, .before = 1)
  }) |>
  list_rbind()

# median and range of the Penta3 stopping point over orders
observed <-
  order_stopping |>
  filter(outcome == tracer) |>
  left_join(map_dfr(orders, \(o) tibble(n_final = nrow(o)), .id = "sample"), by = "sample") |>
  summarise(
    stopping_n_q10 = order_percentile(stopping_n, 0.1, n_final[1]),
    stopping_n_q90 = order_percentile(stopping_n, 0.9, n_final[1]),
    stability_n_median = order_percentile(stability_n, 0.5, n_final[1]),
    stopping_n = order_percentile(stopping_n, 0.5, n_final[1]),
    .by = sample
  )

## Modelled stopping point ----
# Where the Penta3 CI was still wider than 10 pp, the SE is projected as 1/sqrt(sampling units) at a fixed design
# effect, with the design's t critical value; the first whole number of units meeting it (beyond 1.5x: not estimable).
wilson_width <- function(p, se, crit) {
  n_eff <- p * (1 - p) / se^2
  (crit / n_eff) * sqrt(4 * n_eff * p * (1 - p) + crit^2) / (1 + crit^2 / n_eff)
}

# sampling units: clusters, venue-days (any interview at a venue on a day,
# whether or not it found an eligible caregiver) or respondents
sampling_units <- function(sample) {
  method <- str_extract(sample, "[a-z]+$")
  switch(
    method,
    hh = n_distinct(orders[[sample]]$cluster_id),
    cbe = n_distinct(orders[[sample]]$cluster),
    rds = nrow(orders[[sample]]),
    vbs = frames[[sample]] |> distinct(record_ix, .keep_all = TRUE) |> filter(!is.na(date), !is.na(int_location)) |> distinct(int_location, date) |> nrow()
  )
}

# project the stopping point of one sample
model_stopping <- function(sample, stability_n) {
  method <- str_extract(sample, "[a-z]+$")
  primary <- filter(estimates, sample == .env$sample, antigen == "Penta3")
  units <- sampling_units(sample)
  per_unit <- nrow(orders[[sample]]) / units
  df <- function(u) switch(method, hh = , cbe = u - 1, vbs = u * per_unit - 1, rds = Inf)
  crit <- function(u) if (method == "rds") 1.96 else qt(0.975, pmax(df(u), 1))
  candidates <- (units + 1):floor(extrapolation_cap * units + 1e-9)
  width <- map_dbl(candidates, \(u) wilson_width(primary$estimate, primary$standard_error * sqrt(units / u), crit(u)))
  precise_units <- candidates[which(width <= max_ci_width + 1e-9)[1]]
  stable_units <- if (is.na(stability_n)) 0 else ceiling(stability_n / per_unit - 1e-9)
  model_units <- max(precise_units, stable_units)
  if (is.na(model_units) || model_units > extrapolation_cap * units + 1e-9) model_units <- NA_real_
  tibble(n_units_final = units, respondents_per_unit = per_unit, n_units_at_stopping = model_units, modelled_n = model_units * per_unit)
}

## Stopping point ----
# Observed where the median order met the criterion within the sample, modelled otherwise.
stopping <-
  observed |>
  mutate(
    n_final = map_int(sample, \(s) nrow(orders[[s]])),
    map2_dfr(sample, stability_n_median, model_stopping),
    stopping_basis = case_when(!is.na(stopping_n) ~ "observed", !is.na(modelled_n) ~ "modelled", .default = "not_estimable"),
    n_units_at_stopping = if_else(stopping_basis == "observed", stopping_n / respondents_per_unit, n_units_at_stopping),
    stopping_n = if_else(stopping_basis == "modelled", modelled_n, stopping_n)
  ) |>
  left_join(
    estimates |>
      filter(antigen == "Penta3") |>
      transmute(sample, country, method = str_to_lower(method), final_estimate = estimate, final_ci_width_pp = 100 * (ci_upper - ci_lower)),
    by = "sample"
  ) |>
  select(
    sample, country, method, n_final, final_estimate, final_ci_width_pp, stopping_basis, stopping_n, stopping_n_q10,
    stopping_n_q90, stability_n_median, n_units_final, respondents_per_unit, n_units_at_stopping
  )

## Design-consistent stopping point ----
# The stopping point when a smaller survey is a prefix of whole design units:
# RDS truncated by wave, and random orders of whole clusters (HH, CBE) or trees (RDS).
dc_samples <- c("eth_phase1_hh", "eth_phase1_cbe", "eth_phase1_rds", "som_phase1_hh", "som_phase1_cbe", "som_phase1_rds")
dc_outcomes <- c(opv_3 = "opv_3p_clean", penta_3 = "penta_3p_clean", measles_1 = "measles_1p_clean", zero_dose = "zero_dose")
dc_bases <- c("el_nominal", "gile_ss", "baraff_tree", "seed_chain")
dc_orders <- 200
dc_chain_reps <- c(wave = 2000, tree = 500)

# all four outcomes on a set of respondents (row positions in the realised order)
dc_fit <- function(sample, rows) {
  fits <- map(dc_outcomes, \(field) fit_prefix(sample, orders[[sample]]$key[rows], field))
  list(estimate = map_dbl(fits, "estimate"), standard_error = map_dbl(fits, "standard_error"), ci_width_pp = map_dbl(fits, "ci_width_pp"))
}

# 95% Wilson width (pp) at 1.96 for an estimate and SE
dc_width <- function(estimate, se) {
  map2_dbl(estimate, se, \(p, s) if (is.na(p) || is.na(s)) NA_real_ else if (s == 0 || p <= 0 || p >= 1) 0 else 100 * diff(wilson_interval(p, s)))
}

# wave of each respondent in the realised order (0 for a root) and its tree
dc_waves <- function(order) {
  parent <- match(order$id_referring, order$id_participant_calc)
  wave <- if_else(is.na(parent), 0L, NA_integer_)
  while (anyNA(wave)) wave[is.na(wave) & !is.na(wave[parent])] <- wave[parent[is.na(wave) & !is.na(wave[parent])]] + 1L
  root <- seq_along(parent)
  for (pass in seq_len(max(wave) + 1)) root <- if_else(is.na(parent[root]), root, parent[root])
  list(wave = wave, tree = root)
}

# stability and precision points over a path, and the later of the two
dc_criteria <- function(n, estimate, width) {
  stability <- first_stable(n, estimate)
  keep <- !is.na(width)
  precision <- if (any(keep)) first_precise(n[keep], width[keep]) else NA_real_
  c(stability = stability, precision = precision, both = if (is.na(stability) || is.na(precision)) NA_real_ else max(stability, precision))
}

# Gile SS and Baraff tree ratios of each RDS sample, floored at 1
dc_ratios <- map(c(eth = "eth", som = "som"), \(country) {
  gile <- filter(variance$rds_se_bootstrap, bootstrap_method == "gile_ss", .data$country == .env$country)
  tree <- filter(variance$baraff_tree, .data$country == .env$country)
  list(gile_ss = pmax(1, gile$se_ratio[match(names(dc_outcomes), gile$outcome)]), baraff_tree = pmax(1, tree$se_ratio[match(names(dc_outcomes), tree$outcome)]))
})

# children, outcomes, full-sample weights and seed chain of each Phase 1 RDS sample, for the seed-chain SD
dc_chains <- map(set_names(rds_samples), \(sample) {
  cohort <- cohorts[[sample]]
  nodes <- rds_network(cohort, dc_outcomes) |> as.data.frame()
  design <- as.rds.data.frame(nodes, id = "id_participant_calc", recruiter.id = "id_referring", network.size = "degree", population.size = population_size[[sample]])
  weights <- sapply(dc_outcomes, \(field) {
    seed <- derived_seed(sample_seed(sample), paste0("rds_outcome/", if (field == "zero_dose") "penta_1p_clean" else field))
    rds_child_weights(design, cohort, field, population_size[[sample]], seed)
  })
  roots <- chain_root(nodes)
  list(id = as.character(cohort$id_participant_calc), y = sapply(dc_outcomes, \(field) cohort[[field]]), w = weights, unit = roots[match(as.character(cohort$id_participant_calc), as.character(nodes$id_participant_calc))])
})

# bootstrap SD of each outcome over whole seed chains, among the children of the given respondents
dc_chain_sd <- function(sample, ids, reps, seed) {
  d <- dc_chains[[sample]]
  keep <- d$id %in% ids
  y <- d$y[keep, , drop = FALSE]
  w <- d$w[keep, , drop = FALSE]
  unit <- factor(d$unit[keep], levels = unique(d$unit[keep]))
  usable <- !is.na(y) & !is.na(w)
  draws <- boot_draw(rowsum(ifelse(usable, y * w, 0), unit), rowsum(ifelse(usable, w, 0), unit), seed, reps)
  apply(draws, 2, sd, na.rm = TRUE)
}

# floor of the prefix grid
dc_floor <- function(sample) max(floor_min, floor_share * nrow(orders[[sample]]))
dc_key <- function(sample) str_replace(sample, "phase1", "phase_1")

# the sessions also need the design-consistent helpers
clusterExport(sessions, c("dc_outcomes", "dc_fit", "dc_width", "dc_chains", "dc_chain_sd", "dc_floor", "dc_key", "dc_chain_reps", "floor_min", "floor_share"))

### Wave truncation ----
# Every respondent up to wave w of the realised recruitment trees, for each w.
wave_truncation <- map(set_names(rds_samples), \(sample) {
  waves <- dc_waves(orders[[sample]])
  ratios <- dc_ratios[[str_sub(sample, 1, 3)]]
  above_floor <- \(rows) length(rows) >= dc_floor(sample)
  parLapplyLB(sessions, 0:max(waves$wave), \(k) {
    rows <- which(waves$wave <= k)
    # a prefix below the floor may not be estimable for every outcome
    missing <- list(estimate = rep(NA_real_, 4), standard_error = rep(NA_real_, 4), ci_width_pp = rep(NA_real_, 4))
    fit <- if (above_floor(rows)) dc_fit(sample, rows) else tryCatch(dc_fit(sample, rows), error = \(e) missing)
    seed <- derived_seed(study_seed, paste0("stopping_rule_design_consistent/seed_chain/", dc_key(sample), "/wave_", k))
    chain_sd <- tryCatch(dc_chain_sd(sample, orders[[sample]]$id_participant_calc[rows], dc_chain_reps[["wave"]], seed), error = \(e) if (above_floor(rows)) stop(e) else rep(NA_real_, 4))
    tibble(
      country = str_sub(sample, 1, 3), wave = k, n_respondents = length(rows), n_trees_present = n_distinct(waves$tree[rows]), outcome = names(dc_outcomes),
      estimate = fit$estimate, standard_error_el = fit$standard_error, seed_chain_sd = unname(chain_sd), ci_width_el_nominal_pp = fit$ci_width_pp,
      ci_width_gile_ss_pp = dc_width(fit$estimate, fit$standard_error * ratios$gile_ss),
      ci_width_baraff_tree_pp = dc_width(fit$estimate, fit$standard_error * ratios$baraff_tree),
      ci_width_seed_chain_pp = dc_width(fit$estimate, pmax(fit$standard_error, chain_sd)), at_or_above_floor = above_floor(rows)
    )
  }) |>
    list_rbind()
}) |>
  list_rbind()

### Whole-unit orders ----
# 200 random orders of whole clusters (HH, CBE) or recruitment trees (RDS), the
# prefixes cut at unit boundaries from two units and the floor up.
unit_orders <- map(set_names(dc_samples), \(sample) {
  method <- str_extract(sample, "[a-z]+$")
  order <- orders[[sample]]
  unit <- as.character(switch(method, hh = order$cluster_id, cbe = order$cluster, rds = dc_waves(order)$tree))
  units <- unique(unit)
  ratios <- dc_ratios[[str_sub(sample, 1, 3)]]
  replicates <- parLapplyLB(sessions, seq_len(dc_orders), \(b) {
    seed <- derived_seed(study_seed, paste0("stopping_rule_design_consistent/", dc_key(sample), "/", b))
    order_units <- withr::with_seed(seed, units[sample.int(length(units))])
    sizes <- cumsum(as.numeric(table(factor(unit, levels = order_units))))
    ks <- which(sizes >= dc_floor(sample) & seq_along(sizes) >= 2L)
    fits <- map(seq_along(ks), \(j) {
      rows <- which(unit %in% order_units[seq_len(ks[[j]])])
      fit <- dc_fit(sample, rows)
      fit$chain_sd <- if (method == "rds") dc_chain_sd(sample, order$id_participant_calc[rows], dc_chain_reps[["tree"]], seed + j) else rep(NA_real_, 4)
      fit
    })
    list(n = sizes[ks], fits = fits)
  })
  stopifnot(length(replicates) == dc_orders, all(map_lgl(replicates, is.list)))
  bases <- if (method == "rds") dc_bases else "el_nominal"
  expand_grid(basis = bases, outcome = seq_along(dc_outcomes)) |>
    pmap(\(basis, outcome) {
      both <- map_dbl(replicates, \(r) {
        estimate <- map_dbl(r$fits, \(f) f$estimate[[outcome]])
        se <- map_dbl(r$fits, \(f) f$standard_error[[outcome]])
        width <- switch(
          basis,
          el_nominal = map_dbl(r$fits, \(f) f$ci_width_pp[[outcome]]),
          gile_ss = dc_width(estimate, se * ratios$gile_ss[[outcome]]),
          baraff_tree = dc_width(estimate, se * ratios$baraff_tree[[outcome]]),
          seed_chain = dc_width(estimate, pmax(se, map_dbl(r$fits, \(f) f$chain_sd[[outcome]])))
        )
        dc_criteria(r$n, estimate, width)[["both"]]
      })
      tibble(basis, outcome = names(dc_outcomes)[[outcome]], both = list(both))
    }) |>
    list_rbind()
})

stopCluster(sessions)

### Design-consistent stopping table ----
# The median stopping point over orders, or the single wave-truncation path;
# where the criterion is not met, the n at which the width would reach 10 pp (width as n^-1/2).
dc_label <- function(met, final_width, modelled_n, n_final) {
  case_when(met ~ "observed", final_width > 10 & modelled_n <= extrapolation_cap * n_final ~ "modelled_unvalidated", final_width > 10 ~ "not_estimable", .default = "not_met_stability")
}
dc_final_width <- function(sample, outcome, basis) {
  p <- filter(estimates, .data$sample == .env$sample, antigen == primary_outcomes[match(outcome, c("penta_3", "opv_3", "measles_1", "zero_dose"))])
  ratios <- dc_ratios[[str_sub(sample, 1, 3)]]
  k <- match(outcome, names(dc_outcomes))
  switch(
    basis,
    el_nominal = 100 * (p$ci_upper - p$ci_lower),
    gile_ss = dc_width(p$estimate, p$standard_error * ratios$gile_ss[[k]]),
    baraff_tree = dc_width(p$estimate, p$standard_error * ratios$baraff_tree[[k]]),
    seed_chain = filter(wave_truncation, country == str_sub(sample, 1, 3), outcome == .env$outcome) |> filter(wave == max(wave)) |> pull(ci_width_seed_chain_pp)
  )
}
headline <- function(sample, outcome) {
  h <- filter(stopping, .data$sample == .env$sample)
  if (outcome == "penta_3") list(n = h$stopping_n, basis = h$stopping_basis) else list(n = NA_real_, basis = NA_character_)
}

stopping_design_consistent <-
  bind_rows(
    imap(unit_orders, \(results, sample) {
      n_final <- nrow(orders[[sample]])
      pmap(results, \(basis, outcome, both) {
        median_n <- order_percentile(both, 0.5, n_final)
        final_width <- dc_final_width(sample, outcome, basis)
        modelled_n <- n_final * (final_width / 10)^2
        stopping_basis <- dc_label(!is.na(median_n), final_width, modelled_n, n_final)
        tibble(
          sample, scheme = if (str_detect(sample, "rds")) "rds_whole_tree" else "cluster_permutation", variance_basis = basis, outcome,
          n_final_respondents = n_final, final_ci_width_pp = final_width, stopping_basis, stability_n = NA_real_, precision_n = NA_real_,
          stopping_n = case_when(!is.na(median_n) ~ median_n, stopping_basis == "modelled_unvalidated" ~ ceiling(modelled_n)),
          stopping_n_q10 = order_percentile(both, 0.1, n_final), stopping_n_q90 = order_percentile(both, 0.9, n_final),
          share_replicates_meeting = mean(!is.na(both)), n_replicates = length(both), wave_at_stopping = NA_real_, n_modelled = modelled_n
        )
      }) |>
        list_rbind()
    }) |>
      list_rbind(),
    expand_grid(sample = rds_samples, basis = dc_bases, outcome = names(dc_outcomes)) |>
      pmap(\(sample, basis, outcome) {
        n_final <- nrow(orders[[sample]])
        p <- filter(wave_truncation, country == str_sub(sample, 1, 3), .data$outcome == .env$outcome, at_or_above_floor) |> arrange(wave)
        width <- p[[str_c("ci_width_", basis, "_pp")]]
        criteria <- dc_criteria(p$n_respondents, p$estimate, width)
        final_width <- last(width)
        modelled_n <- n_final * (final_width / 10)^2
        stopping_basis <- dc_label(!is.na(criteria[["both"]]), final_width, modelled_n, n_final)
        tibble(
          sample, scheme = "rds_wave_truncation", variance_basis = basis, outcome, n_final_respondents = n_final, final_ci_width_pp = final_width,
          stopping_basis, stability_n = criteria[["stability"]], precision_n = criteria[["precision"]],
          stopping_n = case_when(!is.na(criteria[["both"]]) ~ criteria[["both"]], stopping_basis == "modelled_unvalidated" ~ ceiling(modelled_n)),
          stopping_n_q10 = NA_real_, stopping_n_q90 = NA_real_, share_replicates_meeting = NA_real_, n_replicates = NA_integer_,
          wave_at_stopping = p$wave[match(criteria[["both"]], p$n_respondents)], n_modelled = modelled_n
        )
      }) |>
      list_rbind()
  ) |>
  left_join(sample_parts(dc_samples), by = "sample") |>
  mutate(
    final_estimate_pct = 100 * map2_dbl(sample, outcome, \(s, o) estimates$estimate[estimates$sample == s & estimates$antigen == primary_outcomes[match(o, c("penta_3", "opv_3", "measles_1", "zero_dose"))]]),
    stopping_pct_of_final_sample = 100 * stopping_n / n_final_respondents,
    headline_stopping_n = map2_dbl(sample, outcome, \(s, o) headline(s, o)$n),
    headline_stopping_basis = map2_chr(sample, outcome, \(s, o) headline(s, o)$basis)
  ) |>
  arrange(country, match(method, c("hh", "cbe", "rds")), scheme, match(variance_basis, dc_bases), match(outcome, c("penta_3", "opv_3", "measles_1", "zero_dose"))) |>
  select(
    country, method, scheme, variance_basis, outcome, n_final_respondents, final_estimate_pct, final_ci_width_pp, stopping_basis, stability_n,
    precision_n, stopping_n, stopping_n_q10, stopping_n_q90, share_replicates_meeting, n_replicates, wave_at_stopping, stopping_pct_of_final_sample,
    n_modelled, headline_stopping_n, headline_stopping_basis
  )

# full wave prefix reproduces the primary RDS estimates
stopifnot(all(map_lgl(rds_samples, \(sample) {
  last_wave <- filter(wave_truncation, country == str_sub(sample, 1, 3)) |> filter(wave == max(wave))
  primary <- filter(estimates, .data$sample == .env$sample)
  all(abs(last_wave$estimate - primary$estimate[match(c("OPV3", "Penta3", "MCV1", "Zero-dose"), primary$antigen)]) < 1e-9)
})))

# Save ----

write_rds(
  list(stopping = stopping, realised = realised, order_stopping = order_stopping, wave_truncation = wave_truncation, design_consistent = stopping_design_consistent),
  "output/clean/stopping.rds"
)

dir.create("output/results", showWarnings = FALSE, recursive = TRUE)
write_csv(stopping_design_consistent, "output/results/stopping_rule_design_consistent.csv")
write_csv(wave_truncation, "output/results/rds_wave_truncation_phase1.csv")
