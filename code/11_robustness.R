# 11_robustness.R
# Post hoc robustness of the Phase 1 verdicts: equivalence tests, bootstrap
# support for the accuracy standard, the logit scale, a relative zero-dose
# margin and interval widths at the household survey's sample size
# Reproduces: no report item yet (Annex H.9); writes five result files in output/results/

# Setup ----

pacman::p_load(tidyverse)

source("code/functions.R")

dir.create("output/results", showWarnings = FALSE, recursive = TRUE)

# Data ----

estimates <- read_rds("output/clean/estimates.rds")
variance <- read_rds("output/clean/variance.rds")
validity <- read_rds("output/clean/validity_bootstrap.rds")
frames <- read_rds("output/clean/frames.rds")

performance <- validity$performance
targets <- variance_targets(estimates, variance)
replicates <- map(targets, \(target) imap(validity$draws, \(draws, sample) rescale_replicates(draws, validity$estimates[[sample]], target[[sample]][colnames(draws)])))
primary_antigens <- c("Penta3", "OPV3", "MCV1")
methods <- c("cbe", "rds", "vbs")

# one value of the comparison with the household survey
cell <- function(country, method, antigen, column) {
  performance[[column]][performance$country == country & performance$method == str_to_upper(method) & performance$antigen == antigen]
}

# replicate differences from the household survey (pp) under a basis
replicate_difference <- function(basis, country, method, antigen) {
  100 * (replicates[[basis]][[str_c(country, "_phase1_", method)]][, antigen] - replicates[[basis]][[str_c(country, "_phase1_hh")]][, antigen])
}

# Analysis ----

## Design degrees of freedom ----
# The degrees of freedom behind each Phase 1 primary interval, recovered from
# the interval itself (RDS uses the normal 1.96).
design_df <- map(set_names(str_subset(study_samples, "phase1")), \(sample) {
  if (str_detect(sample, "rds")) return(Inf)
  rows <- filter(estimates, .data$sample == .env$sample, antigen %in% primary_outcomes)
  use <- which(rows$standard_error > 0 & rows$estimate > 0 & rows$estimate < 1)[[1]]
  z <- uniroot(\(z) wilson_interval(rows$estimate[use], rows$standard_error[use], z)[[2]] - rows$ci_upper[use], c(1, 10), tol = 1e-13)$root
  df <- round(uniroot(\(d) qt(0.975, d) - z, c(1, 1e6), tol = 1e-10)$root)
  check <- map(seq_len(nrow(rows)), \(i) wilson_interval(rows$estimate[i], rows$standard_error[i], qt(0.975, df)))
  stopifnot(all(abs(map_dbl(check, 1) - rows$ci_lower) < 1e-9 | rows$standard_error == 0))
  df
})
# the RDS 95% interval uses 1.96, as the primary estimate
critical <- function(df, level) if (is.infinite(df)) (if (level == 0.95) 1.96 else qnorm(1 - (1 - level) / 2)) else qt(1 - (1 - level) / 2, df)

## Equivalence tests ----
# Two one-sided tests per antigen: the 90% Newcombe interval lies within ±10 pp
# (±5 pp zero-dose); a method is equivalent when all three primary antigens are.
arm_interval <- function(estimate, se, df, n_domain, n_events, level) {
  interval <- wilson_interval(estimate, se, critical(df, level))
  boundary_arm(estimate, se, interval[[1]], interval[[2]], n_domain, n_events, z = qnorm(1 - (1 - level) / 2))
}

equivalence <-
  expand_grid(basis = names(variance_bases), method = methods, country = c("eth", "som")) |>
  pmap(\(basis, method, country) {
    if (!basis_applies(basis, country, method, variance)) return(NULL)
    arm <- str_c(country, "_phase1_", method)
    hh <- str_c(country, "_phase1_hh")
    df_arm <- design_df[[arm]]
    map(primary_outcomes, \(antigen) {
      if (basis == "venue_day") df_arm <- filter(variance$vbs_venue_day, country == .env$country, outcome_keys[outcome] == antigen)$df_venue_day
      estimate <- cell(country, method, antigen, "estimate")
      reference <- cell(country, method, antigen, "ref_estimate")
      se_arm <- targets[[basis]][[arm]][[antigen]]
      se_hh <- targets[[basis]][[hh]][[antigen]]
      a <- arm_interval(estimate, se_arm, df_arm, cell(country, method, antigen, "n_domain"), cell(country, method, antigen, "n_events"), 0.90)
      h <- arm_interval(reference, se_hh, design_df[[hh]], cell(country, method, antigen, "ref_n_domain"), cell(country, method, antigen, "ref_n_events"), 0.90)
      interval <- newcombe_interval(estimate, a$ci_lower, a$ci_upper, reference, h$ci_lower, h$ci_upper)
      if (basis == "primary_se") {
        a95 <- arm_interval(estimate, se_arm, df_arm, cell(country, method, antigen, "n_domain"), cell(country, method, antigen, "n_events"), 0.95)
        h95 <- arm_interval(reference, se_hh, design_df[[hh]], cell(country, method, antigen, "ref_n_domain"), cell(country, method, antigen, "ref_n_events"), 0.95)
        check <- newcombe_interval(estimate, a95$ci_lower, a95$ci_upper, reference, h95$ci_lower, h95$ci_upper)
        stopifnot(abs(100 * check$lower - cell(country, method, antigen, "difference_ci_lower_pp")) < 1e-7)
      }
      margin <- if (antigen == "Zero-dose") 5 else 10
      draws <- replicate_difference(basis, country, method, antigen)
      tibble(
        country, method, outcome = names(outcome_keys)[outcome_keys == antigen], variance_basis = basis,
        difference_pp = cell(country, method, antigen, "difference_pp"), margin_pp = margin,
        standard_error_method = se_arm, standard_error_hh = se_hh,
        critical_value_method = critical(df_arm, 0.90), critical_value_hh = critical(design_df[[hh]], 0.90),
        ci90_lower_pp = 100 * interval$lower, ci90_upper_pp = 100 * interval$upper,
        equivalent = 100 * interval$lower > -margin & 100 * interval$upper < margin,
        boundary_flag = cell(country, method, antigen, "boundary"),
        check_bootstrap_p5_pp = quantile(draws, 0.05, na.rm = TRUE, names = FALSE),
        check_bootstrap_p95_pp = quantile(draws, 0.95, na.rm = TRUE, names = FALSE)
      )
    }) |>
      list_rbind() |>
      mutate(
        n_primary_equivalent = sum(equivalent[outcome != "zero_dose"]), equivalent_on_accuracy_standard = n_primary_equivalent == 3,
        .before = check_bootstrap_p5_pp
      )
  }) |>
  list_rbind()

## Bootstrap support for the accuracy standard ----
# Share of paired replicates with every primary antigen within 10 pp of the
# household survey (and zero-dose within 5 pp); support, not a probability.
tolerance_share <-
  expand_grid(basis = names(variance_bases), method = methods, country = c("eth", "som", "pooled")) |>
  pmap(\(basis, method, country) {
    countries <- if (country == "pooled") c("eth", "som") else country
    if (!all(map_lgl(countries, \(k) basis_applies(basis, k, method, variance)))) return(NULL)
    cells <- expand_grid(k = countries, antigen = primary_antigens)
    d <- map2(cells$k, cells$antigen, \(k, a) replicate_difference(basis, k, method, a)) |> reduce(cbind)
    ok <- rowSums(!is.finite(d)) == 0
    within <- abs(d) <= 10
    marginal <- \(a) mean(apply(within[ok, cells$antigen == a, drop = FALSE], 1, all))
    zero_dose <- map(countries, \(k) replicate_difference(basis, k, method, "Zero-dose")) |> reduce(cbind) |> matrix(nrow = nrow(d))
    point <- map2_dbl(cells$k, cells$antigen, \(k, a) cell(k, method, a, "difference_pp"))
    zero_point <- map_dbl(countries, \(k) cell(k, method, "Zero-dose", "difference_pp"))
    tibble(
      country, method, variance_basis = basis, n_cells_primary = nrow(cells), bootstrap_reps = nrow(d), n_reps_ok = sum(ok),
      share_all_primary_within_10 = mean(apply(within[ok, , drop = FALSE], 1, all)),
      share_penta_3_within_10 = marginal("Penta3"), share_opv_3_within_10 = marginal("OPV3"), share_measles_1_within_10 = marginal("MCV1"),
      share_zero_dose_within_5 = mean(apply(abs(zero_dose[ok, , drop = FALSE]) <= 5, 1, all)),
      point_all_primary_within_10 = all(abs(point) <= 10), point_zero_dose_within_5 = all(abs(zero_point) <= 5),
      boundary_flag_zero_dose = any(map_lgl(countries, \(k) cell(k, method, "Zero-dose", "boundary")))
    )
  }) |>
  list_rbind()

## Logit scale ----
# Differences from the household survey as log odds ratios, with a MOVER
# interval on the logit of each arm's interval (count-based for a boundary arm).
logit <- \(p) log(p / (1 - p))
logit_differences <-
  performance |>
  mutate(
    outcome = names(outcome_keys)[match(antigen, outcome_keys)], method = str_to_lower(as.character(method)),
    delta_logit = logit(estimate) - logit(ref_estimate), odds_ratio = exp(delta_logit),
    logit_ci_lower = delta_logit - sqrt((logit(estimate) - logit(ci_lower_used))^2 + (logit(ref_upper_used) - logit(ref_estimate))^2),
    logit_ci_upper = delta_logit + sqrt((logit(ci_upper_used) - logit(estimate))^2 + (logit(ref_estimate) - logit(ref_lower_used))^2),
    distinguishable_logit = logit_ci_lower > 0 | logit_ci_upper < 0,
    hh_further_side = case_when(logit(ref_estimate) > 0 ~ "above_50", logit(ref_estimate) < 0 ~ "below_50"),
    # positive when the method is further from 50% than the household survey
    extremity_logit = sign(logit(ref_estimate)) * delta_logit, further_from_50 = extremity_logit > 0
  ) |>
  group_by(country, method) |>
  mutate(
    n_distinguishable_pp = sum(!not_different & antigen != "Zero-dose"), n_distinguishable_logit = sum(distinguishable_logit & antigen != "Zero-dose"),
    n_further_from_50 = sum(further_from_50 & antigen != "Zero-dose")
  ) |>
  ungroup() |>
  transmute(
    country, method, outcome, estimate, reference_estimate = ref_estimate, difference_pp, difference_ci_lower_pp, difference_ci_upper_pp,
    not_different, delta_logit, odds_ratio, logit_ci_lower, logit_ci_upper, distinguishable_logit, hh_further_side, extremity_logit,
    further_from_50, boundary_flag = boundary, n_distinguishable_pp, n_distinguishable_logit, n_further_from_50
  )
stopifnot(with(filter(logit_differences, outcome != "zero_dose"), all(sign(logit(estimate)) == sign(logit(reference_estimate)))))

## Relative zero-dose margin ----
# Zero-dose within min(5 pp, 25% of the household survey's prevalence), with
# the ratio to the household survey and its MOVER interval on the log scale.
zero_dose_relative <-
  performance |>
  filter(antigen == "Zero-dose") |>
  mutate(
    method = str_to_lower(as.character(method)), log_ratio = log(estimate) - log(ref_estimate),
    margin_relative_pp = 25 * ref_estimate, margin_pp = pmin(5, margin_relative_pp)
  ) |>
  transmute(
    country, method, estimate_pct = 100 * estimate, reference_estimate_pct = 100 * ref_estimate, difference_pp,
    margin_absolute_pp = 5, margin_relative_pp, margin_pp, within_absolute_5 = abs(difference_pp) <= 5,
    within_relative_criterion = abs(difference_pp) <= margin_pp, ratio = exp(log_ratio),
    ratio_ci_lower = exp(log_ratio - sqrt((log(estimate) - log(ci_lower_used))^2 + (log(ref_upper_used) - log(ref_estimate))^2)),
    ratio_ci_upper = exp(log_ratio + sqrt((log(ci_upper_used) - log(estimate))^2 + (log(ref_estimate) - log(ref_lower_used))^2)),
    boundary_flag = boundary, n_events, n_domain
  )

## Interval width at a common sample size ----
# Each method's 95% CI at the household survey's number of children, the
# design effect held fixed: SE times the root of the ratio of sample sizes.
phase1_estimates <-
  estimates |>
  filter(phase == 1, antigen %in% primary_outcomes) |>
  mutate(antigen = as.character(antigen), method = str_to_lower(as.character(method)), deff = standard_error^2 / (estimate * (1 - estimate) / n_observed))
ci_width_common_n <-
  expand_grid(country = c("eth", "som"), method = c("hh", methods)) |>
  pmap(\(country, method) {
    bases <- switch(method, rds = c("primary_se", "gile_ss", "seed_chain", "baraff_tree"), vbs = c("primary_se", "venue_day"), "primary_se")
    expand_grid(basis = bases, antigen = primary_outcomes) |>
      pmap(\(basis, antigen) {
        row <- filter(phase1_estimates, .data$country == .env$country, .data$method == .env$method, .data$antigen == .env$antigen)
        hh <- filter(phase1_estimates, .data$country == .env$country, .data$method == "hh", .data$antigen == .env$antigen)
        df <- design_df[[row$sample]]
        se <- row$standard_error
        if (basis %in% c("gile_ss", "seed_chain", "baraff_tree")) se <- targets[[basis]][[row$sample]][[antigen]]
        if (basis == "venue_day") {
          v <- filter(variance$vbs_venue_day, .data$country == .env$country, outcome_keys[outcome] == antigen)
          se <- max(v$standard_error_venue_day, v$standard_error_caregiver)
          df <- v$df_venue_day
        }
        z <- critical(df, 0.95)
        se_common <- se * sqrt(row$n_observed / hh$n_observed)
        width <- \(s) if (s == 0) 0 else 100 * diff(wilson_interval(row$estimate, s, z))
        deff <- row$deff * (se / row$standard_error)^2
        tibble(
          country, method, outcome = names(outcome_keys)[outcome_keys == antigen], variance_basis = basis, estimate = row$estimate, deff,
          n_basis = row$n_observed, n_basis_hh = hh$n_observed, n_eff = row$n_observed / deff, n_eff_at_common_n = hh$n_observed / deff,
          standard_error = se, standard_error_at_common_n = se_common, critical_value = z,
          ci_width_pp = width(se), ci_width_at_common_n_pp = width(se_common)
        )
      }) |>
      list_rbind()
  }) |>
  list_rbind() |>
  mutate(ci_width_at_common_n_le_10 = ci_width_at_common_n_pp <= 10 + 1e-9)

# Save ----

write_csv(equivalence, "output/results/phase1_equivalence_tost.csv")
write_csv(tolerance_share, "output/results/phase1_tolerance_bootstrap_share.csv")
write_csv(logit_differences, "output/results/phase1_logit_differences.csv")
write_csv(zero_dose_relative, "output/results/phase1_zero_dose_relative.csv")
write_csv(ci_width_common_n, "output/results/phase1_ci_width_common_n.csv")
