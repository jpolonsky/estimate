# 03_variance.R
# Alternative variances for the Phase 1 RDS and VBS samples
# Reproduces: no report item; writes output/clean/variance.rds (read by 04, 07,
# 10 and 11) and four result files in output/results/
# Runtime: about 3 minutes on 15 cores

# Setup ----

pacman::p_load(survey, RDS, parallel, tidyverse)

source("code/functions.R")

dir.create("output/results", showWarnings = FALSE, recursive = TRUE)

# Data ----

frames <- read_rds("output/clean/frames.rds")
estimates <- read_rds("output/clean/estimates.rds")

# the four outcomes, keyed as in the seed labels
variance_outcomes <- c(penta_3 = "Penta3", opv_3 = "OPV3", measles_1 = "MCV1", zero_dose = "Zero-dose")
rds_samples <- c(eth = "eth_phase1_rds", som = "som_phase1_rds")
vbs_samples <- c(eth = "eth_phase1_vbs", som = "som_phase1_vbs")
bootstrap_reps <- 2000
cores <- max(1L, detectCores() - 1L)

# Analysis ----

## RDS networks ----
# The primary network and its successive-sampling fit for each outcome, at the
# outcome's own seed (zero-dose shares the Penta1 seed).
rds_fits <- map(rds_samples, \(sample) {
  cohort <- direct_cohort(frames[[sample]], sample)
  nodes <- rds_network(cohort, antigen_outcomes) |> as.data.frame()
  population <- population_size[[sample]]
  design <- as.rds.data.frame(nodes, id = "id_participant_calc", recruiter.id = "id_referring", network.size = "degree", population.size = population)
  ids <- as.character(design$id_participant_calc)
  stopifnot(identical(ids, as.character(nodes$id_participant_calc)))
  fits <- imap(variance_outcomes, \(antigen, key) {
    field <- antigen_outcomes[[antigen]]
    seed <- derived_seed(sample_seed(sample), paste0("rds_outcome/", if (field == "zero_dose") "penta_1p_clean" else field))
    fit <- withr::with_seed(seed, RDS.SS.estimates(design, outcome.variable = field, N = population))
    list(field = field, seed = seed, weights = as.numeric(fit$weights), children = node_children(cohort, ids, field))
  })
  list(sample = sample, cohort = cohort, nodes = nodes, design = design, population = population, chain = chain_root(nodes), fits = fits)
})

# primary estimate and standard error of a Phase 1 sample and outcome
primary_value <- function(sample, antigen, column) estimates[[column]][estimates$sample == sample & estimates$antigen == antigen]

## Gile's successive-sampling bootstrap ----
# RDS.bootstrap.intervals(uncertainty = "Gile") resimulates successive sampling; its SE for an
# indicator that all the caregiver's children have the outcome is set against that indicator's EL SE.
gile_ss <- imap(rds_fits, \(r, country) {
  imap(variance_outcomes, \(antigen, key) {
    f <- r$fits[[key]]
    node_mean <- r$nodes[[f$field]]
    binary <- r$design
    binary[[f$field]] <- if_else(is.na(node_mean), NA_real_, as.numeric(node_mean >= 1 - 1e-12))
    el <- withr::with_seed(f$seed, RDS.SS.estimates(binary, outcome.variable = f$field, N = r$population))
    # the seed label predates the gile_ss name and is kept so the values do not move
    boot_seed <- derived_seed(study_seed, paste0("rds_se_bootstrap/", country, "_phase_1_rds/", key, "/recruitment_tree"))
    boot <- withr::with_seed(boot_seed, {
      capture.output(result <- suppressMessages(suppressWarnings(RDS.bootstrap.intervals(
        binary, outcome.variable = f$field, weight.type = "Gile's SS", uncertainty = "Gile", N = r$population, number.of.bootstrap = bootstrap_reps
      ))))
      result
    })
    comparator <- as.data.frame(el$interval)[["s.e."]][[1]]
    bootstrap_se <- as.data.frame(boot$interval)[["s.e."]][[1]]
    tibble(
      bootstrap_method = "gile_ss", country, outcome = key, estimate = primary_value(r$sample, antigen, "estimate"),
      standard_error_el = primary_value(r$sample, antigen, "standard_error"), comparator_se_el = comparator, bootstrap_se,
      se_ratio = bootstrap_se / comparator, n_chains = n_distinct(r$chain),
      n_nodes_recoded = sum(!is.na(node_mean) & node_mean > 0 & node_mean < 1), seed = boot_seed
    )
  }) |>
    list_rbind()
}) |>
  list_rbind()

## Seed-chain bootstrap ----
# Whole recruitment chains resampled with replacement, the successive-sampling
# weights held fixed: an upper bound, since chains are not independent clusters.
seed_chain <- imap(rds_fits, \(r, country) {
  imap(variance_outcomes, \(antigen, key) {
    f <- r$fits[[key]]
    child_weight <- f$weights * f$children
    y <- as.numeric(r$design[[f$field]])
    usable <- !is.na(child_weight) & !is.na(y)
    chains <- unique(r$chain)
    numerator <- map_dbl(chains, \(ch) sum(y[usable & r$chain == ch] * child_weight[usable & r$chain == ch]))
    denominator <- map_dbl(chains, \(ch) sum(child_weight[usable & r$chain == ch]))
    seed <- derived_seed(study_seed, paste0("rds_se_bootstrap/", country, "_phase_1_rds/", key, "/seed_chain"))
    replicates <- withr::with_seed(seed, map_dbl(seq_len(bootstrap_reps), \(b) {
      draw <- sample.int(length(chains), length(chains), replace = TRUE)
      sum(numerator[draw]) / sum(denominator[draw])
    }))
    estimate <- sum(numerator) / sum(denominator)
    stopifnot(abs(estimate - primary_value(r$sample, antigen, "estimate")) < 1e-9)
    se_el <- primary_value(r$sample, antigen, "standard_error")
    tibble(
      bootstrap_method = "seed_chain", country, outcome = key, estimate, standard_error_el = se_el, comparator_se_el = se_el,
      bootstrap_se = sd(replicates), se_ratio = sd(replicates) / se_el, n_chains = length(chains), n_nodes_recoded = NA_integer_, seed = seed
    )
  }) |>
    list_rbind()
}) |>
  list_rbind()

rds_se_bootstrap <- bind_rows(gile_ss, seed_chain) |> mutate(n_nodes = map_int(country, \(k) nrow(rds_fits[[k]]$nodes)), .after = n_chains)

## Baraff tree bootstrap ----
# Roots drawn with replacement, then each drawn node's recruits wave by wave (Baraff et al.
# 2016); Gile SS weights re-estimated on each replicate.
tree_index <- function(parent) {
  n <- length(parent)
  ord <- order(parent, seq_len(n))
  ord <- ord[parent[ord] > 0L]
  child_count <- tabulate(parent[parent > 0L], nbins = n)
  list(roots = which(parent == 0L), child_flat = ord, child_count = child_count, child_start = c(1L, cumsum(child_count)[-n] + 1L))
}

# one replicate's nodes, a node drawn twice counted twice
tree_draw <- function(idx) {
  current <- idx$roots[sample.int(length(idx$roots), length(idx$roots), replace = TRUE)]
  drawn <- list(current)
  repeat {
    k <- idx$child_count[current]
    if (sum(k) == 0L) break
    k_rep <- rep(k[k > 0L], k[k > 0L])
    start_rep <- rep(idx$child_start[current][k > 0L], k[k > 0L])
    current <- idx$child_flat[start_rep + floor(runif(sum(k)) * k_rep)]
    drawn[[length(drawn) + 1L]] <- current
  }
  unlist(drawn, use.names = FALSE)
}

# child-level means of every outcome over the drawn nodes
tree_hajek <- function(w, y, m, draw) {
  cw <- w * m[draw, , drop = FALSE]
  yy <- y[draw, , drop = FALSE]
  ok <- !is.na(yy)
  colSums(ifelse(ok, cw * yy, 0)) / colSums(ifelse(ok, cw, 0))
}

baraff_tree <- imap(rds_fits, \(r, country) {
  ids <- as.character(r$design$id_participant_calc)
  parent <- coalesce(match(as.character(r$design$id_referring), ids), 0L)
  idx <- tree_index(parent)
  degree <- as.numeric(r$design$degree)
  ss_infinity <- control.rds.estimates()$SS.infinity
  y <- sapply(r$fits, \(f) as.numeric(r$design[[f$field]]))
  m <- sapply(r$fits, \(f) as.numeric(f$children))
  full <- map_dbl(names(variance_outcomes), \(key) {
    w <- withr::with_seed(r$fits[[key]]$seed, as.numeric(gile.ss.weights(degree, r$population, SS.infinity = ss_infinity)))
    keep <- !is.na(y[, key])
    sum((w * m[, key] * y[, key])[keep]) / sum((w * m[, key])[keep])
  })
  primary <- map_dbl(variance_outcomes, \(antigen) primary_value(r$sample, antigen, "estimate"))
  stopifnot(all(abs(full - primary) < 1e-10))
  base_seed <- derived_seed(study_seed, paste0("rds_tree_bootstrap/", country, "_phase_1_rds"))
  replicates <- mclapply(seq_len(bootstrap_reps), \(b) {
    withr::with_seed(base_seed + b, {
      draw <- tree_draw(idx)
      w <- as.numeric(gile.ss.weights(degree[draw], r$population, SS.infinity = ss_infinity))
      c(tree_hajek(w, y, m, draw), n_draw = length(draw))
    })
  }, mc.cores = cores, mc.set.seed = FALSE)
  stopifnot(length(replicates) == bootstrap_reps, all(map_lgl(replicates, is.numeric)))
  replicates <- reduce(replicates, rbind)
  boot <- replicates[, names(variance_outcomes), drop = FALSE]
  se_el <- map_dbl(variance_outcomes, \(antigen) primary_value(r$sample, antigen, "standard_error"))
  tibble(
    country, outcome = names(variance_outcomes), estimate = primary, standard_error_el = se_el,
    tree_bootstrap_se = apply(boot, 2, sd, na.rm = TRUE), se_ratio = tree_bootstrap_se / standard_error_el,
    tree_bootstrap_p2_5 = apply(boot, 2, quantile, 0.025, na.rm = TRUE, names = FALSE),
    tree_bootstrap_p97_5 = apply(boot, 2, quantile, 0.975, na.rm = TRUE, names = FALSE),
    tree_bootstrap_mean = colMeans(boot, na.rm = TRUE), bootstrap_reps = bootstrap_reps, n_failed_reps = colSums(!is.finite(boot)),
    n_nodes = nrow(r$design), n_trees = length(idx$roots), n_isolated_trees = sum(idx$child_count[idx$roots] == 0L),
    mean_replicate_nodes = mean(replicates[, "n_draw"])
  )
}) |>
  list_rbind()

## VBS venue-day clustering ----
# The primary VBS cohort and weights with venue-days (venue by interview date)
# as the clusters instead of caregivers.
vbs_venue_day <- imap(vbs_samples, \(sample, country) {
  cohort <- direct_cohort(frames[[sample]], sample)
  cohort$weight <- vbs_weight(cohort, sample)
  cohort$venue_day <- paste(cohort$int_location, as.character(cohort$date), sep = "|")
  stopifnot(!anyNA(cohort$int_location), !anyNA(cohort$date))
  caregiver <- svydesign(id = ~record_ix, weights = ~weight, data = cohort)
  venue_day <- svydesign(id = ~venue_day, weights = ~weight, data = cohort)
  imap(variance_outcomes, \(antigen, key) {
    field <- antigen_outcomes[[antigen]]
    a <- survey_proportion(caregiver, field)
    b <- survey_proportion(venue_day, field)
    stopifnot(abs(b$estimate - primary_value(sample, antigen, "estimate")) < 1e-9)
    observed <- !is.na(cohort[[field]])
    tibble(
      country, outcome = key, estimate = a$estimate, n_caregivers = n_distinct(cohort$record_ix[observed]),
      n_venue_days = n_distinct(cohort$venue_day[observed]), n_venues = n_distinct(cohort$int_location[observed]),
      standard_error_caregiver = a$standard_error, ci_lower_caregiver = a$ci_lower, ci_upper_caregiver = a$ci_upper,
      ci_width_caregiver_pp = 100 * (a$ci_upper - a$ci_lower),
      standard_error_venue_day = b$standard_error, ci_lower_venue_day = b$ci_lower, ci_upper_venue_day = b$ci_upper,
      ci_width_venue_day_pp = 100 * (b$ci_upper - b$ci_lower), df_venue_day = degf(venue_day),
      se_ratio = b$standard_error / a$standard_error, deff_ratio = se_ratio^2
    )
  }) |>
    list_rbind() |>
    # venue-day variance enters the later bases only where it raises a primary antigen's SE by more than 15%
    mutate(max_primary_se_ratio_country = max(se_ratio[outcome != "zero_dose"]), carry_into_bases = max_primary_se_ratio_country > 1.15)
}) |>
  list_rbind()

## Phase 1 RDS intervals under each variance ----
# The primary SE times each bootstrap ratio (floored at 1), with the Wilson
# interval at 1.96, as the primary RDS interval.
ratios <- bind_rows(
  rds_se_bootstrap |> select(basis = bootstrap_method, country, outcome, se_ratio),
  baraff_tree |> transmute(basis = "baraff_tree", country, outcome, se_ratio)
)
rds_ci_width <-
  estimates |>
  filter(sample %in% rds_samples, antigen %in% variance_outcomes) |>
  transmute(country, outcome = names(variance_outcomes)[match(antigen, variance_outcomes)], estimate, standard_error, ci_lower, ci_upper) |>
  mutate(ci_width_pp = 100 * (ci_upper - ci_lower), ci_width_le_10 = ci_width_pp <= 10 + 1e-9)
for (basis in c("gile_ss", "seed_chain", "baraff_tree")) {
  ratio <- ratios$se_ratio[ratios$basis == basis][match(paste(rds_ci_width$country, rds_ci_width$outcome), paste(ratios$country, ratios$outcome)[ratios$basis == basis])]
  interval <- map2(rds_ci_width$estimate, pmax(1, ratio) * rds_ci_width$standard_error, wilson_interval)
  rds_ci_width[[str_c(basis, "_se_ratio")]] <- ratio
  rds_ci_width[[str_c(basis, "_multiplier")]] <- pmax(1, ratio)
  rds_ci_width[[str_c(basis, "_ci_lower")]] <- map_dbl(interval, 1)
  rds_ci_width[[str_c(basis, "_ci_upper")]] <- map_dbl(interval, 2)
  rds_ci_width[[str_c(basis, "_ci_width_pp")]] <- 100 * (map_dbl(interval, 2) - map_dbl(interval, 1))
  rds_ci_width[[str_c(basis, "_ci_width_le_10")]] <- rds_ci_width[[str_c(basis, "_ci_width_pp")]] <= 10 + 1e-9
}

# Save ----

write_csv(rds_se_bootstrap, "output/results/rds_se_bootstrap.csv")
write_csv(baraff_tree, "output/results/rds_tree_bootstrap.csv")
write_csv(vbs_venue_day, "output/results/vbs_venue_day_variance.csv")
write_csv(rds_ci_width, "output/results/phase1_rds_ci_width_inflated.csv")
write_rds(
  list(rds_se_bootstrap = rds_se_bootstrap, baraff_tree = baraff_tree, vbs_venue_day = vbs_venue_day, rds_ci_width = rds_ci_width),
  "output/clean/variance.rds"
)
