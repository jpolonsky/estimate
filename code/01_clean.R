# 01_clean.R
# Cleaning: one analysis frame per sample, and the supporting tables
# Reproduces: no report item; writes the clean files in output/clean/ that
# 02-14 read

# Setup ----

pacman::p_load(tidyverse)

source("code/functions.R")

dir.create("output/clean", showWarnings = FALSE, recursive = TRUE)

# Functions ----

## Participation status ----
# Enrolled: agreed and reported an eligible child (own or in the network module); a missing
# consent answer counts as enrolled only when the interview went on past consent.
classify_consent <- function(main, progressed) {
  consent <- str_to_lower(str_trim(as.character(main$consent)))
  own_children <- coalesce(as.numeric(as.character(main$hh_child_num)), 0)
  network_children <- coalesce(as.numeric(as.character(main$nsum_child_total)), 0)
  answered <-
    main |>
    select(any_of(c("hh_child_num", "nsum_child_total", "respondent_age", "respondent_sex", "relation_child"))) |>
    map(\(x) !is.na(x)) |>
    reduce(`|`)

  case_when(
    consent == "yes" & own_children == 0 & network_children == 0 ~ "Ineligible",
    consent == "yes" ~ "Enrolled",
    consent == "no" ~ "Refused",
    is.na(consent) & (answered | progressed) ~ "Enrolled",
    is.na(consent) ~ "Ineligible"
  )
}

## Caregiver relation ----
classify_relation <- function(relation) {
  relation <- str_trim(as.character(relation))
  case_when(
    relation == "Primary female caregiver" ~ "Female caregiver",
    relation == "Primary male caregiver (e.g. widower, single father, or other male relative)" ~ "Male caregiver",
    relation == "Other caregiver (e.g. grandmother, aunt, sibling, or non-parental guardian)" ~ "Other caregiver",
    relation == "Head of household" ~ "Head of household"
  ) |>
    factor(levels = c("Female caregiver", "Head of household", "Male caregiver", "Other caregiver"), ordered = TRUE)
}

## Dose counts ----
# Number of doses as asked on the form, and the labels used in the analysis.
dose_answers <- list(opv = c("1", "2", "3", "4 (or more)"), penta = c("1", "2", "3"), measles = c("1", "2 (or more)"))

classify_dose_count <- function(ever, n, family) {
  ever <- as.character(ever)
  n <- as.character(n)
  answered <- match(n, dose_answers[[family]])
  case_when(
    ever == "No" | is.na(ever) ~ "0",
    !is.na(answered) ~ dose_labels[[family]][answered + 1],
    n == "Do not know" ~ "Doses Unk",
    ever == "Do not know" ~ "Vacc Unk"
  ) |>
    factor(levels = dose_labels[[family]], ordered = TRUE)
}

# Dose-count labels and the threshold indicators built on them, for children
# reported directly (child) or through the network module (network).
classify_doses <- function(data, type = "child") {
  if (type == "network") {
    data$opv_ever <- data$nsum_opv_ever
    data$penta_ever <- data$nsum_penta_ever
    data$measles_ever <- data$nsum_measles_ever
    data$opv_n_raw <- data$nsum_opv_n
    data$penta_n_raw <- data$nsum_penta_n
    data$measles_n_raw <- data$nsum_measles_n
  } else {
    data$opv_n_raw <- data$opv_n
    data$penta_n_raw <- data$penta_n
    data$measles_n_raw <- data$measles_n
  }
  data$opv_n <- classify_dose_count(data$opv_ever, data$opv_n_raw, "opv")
  data$penta_n <- classify_dose_count(data$penta_ever, data$penta_n_raw, "penta")
  data$measles_n <- classify_dose_count(data$measles_ever, data$measles_n_raw, "measles")

  data |>
    mutate(
      opv_1p = as.numeric(opv_n %in% c("1", "2", "3", "4+")),
      opv_2p = as.numeric(opv_n %in% c("2", "3", "4+")),
      opv_3p = as.numeric(opv_n %in% c("3", "4+")),
      opv_4p = as.numeric(opv_n %in% "4+"),
      opv_n_dnk = as.numeric(opv_n %in% "Doses Unk"),
      opv_dnk = as.numeric(opv_n %in% "Vacc Unk"),
      penta_1p = as.numeric(penta_n %in% c("1", "2", "3")),
      penta_2p = as.numeric(penta_n %in% c("2", "3")),
      penta_3p = as.numeric(penta_n %in% "3"),
      penta_n_dnk = as.numeric(penta_n %in% "Doses Unk"),
      penta_dnk = as.numeric(penta_n %in% "Vacc Unk"),
      measles_1p = as.numeric(measles_n %in% c("1", "2+")),
      measles_2p = as.numeric(measles_n %in% "2+"),
      measles_n_dnk = as.numeric(measles_n %in% "Doses Unk"),
      measles_dnk = as.numeric(measles_n %in% "Vacc Unk")
    )
}


## Antigen indicators ----
# First doses come from the "ever received" answer; later doses also need the
# number of doses (any OPV dose counts, the birth dose included).
first_dose <- function(ever) {
  ever <- as.character(ever)
  case_when(ever == "Yes" ~ 1, ever == "No" ~ 0, .default = NA_real_)
}

later_dose <- function(ever, n, target, below) {
  ever <- as.character(ever)
  n <- as.character(n)
  case_when(
    ever == "No" ~ 0,
    ever == "Yes" & n %in% target ~ 1,
    ever == "Yes" & n %in% below ~ 0,
    .default = NA_real_
  )
}

derive_antigens <- function(data) {
  data |>
    mutate(
      opv_1p_clean = first_dose(opv_ever),
      opv_3p_clean = later_dose(opv_ever, opv_n, target = c("3", "4+"), below = c("1", "2")),
      penta_1p_clean = first_dose(penta_ever),
      penta_3p_clean = later_dose(penta_ever, penta_n, target = "3", below = c("1", "2")),
      measles_1p_clean = first_dose(measles_ever),
      measles_2p_clean = later_dose(measles_ever, measles_n, target = "2+", below = "1")
    )
}

## Never-vaccinated children ----
# On the household form, a caregiver without a card who said the child was never vaccinated
# skipped the dose questions; the child counts as unvaccinated for every antigen.
complete_never_vaccinated <- function(data) {
  never <- as.character(data$reason_no_card) %in% "Child has never been vaccinated"
  for (field in antigen_fields) {
    data[[field]][never] <- 0
  }
  data
}

## Source of each answer ----
# The source question was asked only for a reported dose (HH: only with a card), so a non-receipt
# takes the card for card holders and recall otherwise; on the HH form, no card means recall.
code_answer_source <- function(data, holder_field, household = FALSE) {
  holder <- as.character(data[[holder_field]])
  no_card <- !is.na(holder) & holder == "No"
  reason_never <- household & as.character(data$reason_no_card) %in% "Child has never been vaccinated"

  for (family in c("penta", "opv", "measles")) {
    ever <- as.character(data[[paste0(family, "_ever")]])
    field <- paste0(family, "_source")
    source <- as.character(data[[field]])
    not_received <- !is.na(ever) & ever == "No"
    source[not_received & !is.na(holder) & holder == "Yes"] <- "Vaccination card"
    source[not_received & no_card] <- "Respondent recall"
    if (household) {
      source[!is.na(ever) & ever == "Yes" & no_card & is.na(source)] <- "Respondent recall"
      source[is.na(ever) & no_card & reason_never & is.na(source)] <- "Respondent recall"
    }
    data[[field]] <- factor(source, levels = union(levels(data[[field]]), c("Vaccination card", "Respondent recall")))
  }
  data
}


## Interview venue ----
classify_venue <- function(venue, country) {
  venue <- str_trim(as.character(venue))
  if (country == "eth") {
    case_when(
      venue == "Worabe referral hospital" ~ "Worabe hospital",
      venue == "Worabe bus station" ~ "Worabe bus",
      venue %in% c("Inseno bus station", "In Inseno") ~ "Inseno bus",
      venue == "Inseno market" ~ "Inseno market",
      .default = "Other"
    )
  } else {
    case_when(
      venue == "Galkayo North MCH" ~ "G North MCH",
      venue == "Adado NIRA Center" ~ "Adado NIRA",
      venue == "Gaalkayo North market" ~ "G North market",
      .default = "Other"
    )
  }
}

## Earlier ESTIMATE interviews ----
# Where a Phase 1 VBS respondent had been interviewed before: at a venue, by
# phone (RDS) or at home (HH or CBE).
classify_previous_survey <- function(main, country) {
  venues <- if (country == "eth") {
    c("where_previous_survey_healthfac", "where_previous_survey_bus", "where_previous_survey_inseno", "where_previous_survey_market")
  } else {
    c("where_previous_survey_healthfac", "where_previous_survey_adado_nid", "where_previous_survey_market")
  }
  as_number <- \(x) as.numeric(as.character(x))
  main$previous_survey_vbs <- main[venues] |> map(as_number) |> as_tibble() |> rowSums(na.rm = TRUE) > 0
  main$previous_survey_rds <- as_number(main$where_previous_survey_phone) %in% 1
  main$previous_survey_hh <- as_number(main$where_previous_survey_home) %in% 1
  main
}

## VBS participation status ----
classify_participant_status <- function(hh_child_num) {
  n <- as.numeric(as.character(hh_child_num))
  case_when(
    n == 0 ~ "Enrolled without Eligible Child",
    n >= 1 ~ "Enrolled with Eligible Child",
    is.na(n) ~ "Not Enrolled"
  )
}

# Data ----

# read one file per form; the second Somalia Phase 2 RDS file keeps the records
# of the two enumerators excluded from the primary analysis
raw <- map(set_names(study_samples), \(sample) read_rds(file.path("data/raw", paste0(sample, ".rds"))))
raw$som_phase2_rds_all_enumerators <- read_rds("data/raw/som_phase2_rds_all_enumerators.rds")

# supporting tables: tracking sheet, cluster weights and places, record counts, tallies, card
# photographs, staff hours, budget lines, research-team cost, exchange rates and price index
tracking <- read_rds("data/raw/som_phase2_rds_tracking.rds")
cluster_weights <- read_rds("data/raw/cluster_weights.rds")
cluster_places <- read_rds("data/raw/cluster_places.rds")
kobo_record_counts <- read_rds("data/raw/kobo_record_counts.rds")
tallies <- read_rds("data/raw/tallies.rds")
card_photo_status <- read_rds("data/raw/card_photo_status.rds")
time_motion <- read_rds("data/raw/time_motion.rds")
cost_line_items <- read_rds("data/raw/cost_line_items.rds")
cost_shared_items <- read_rds("data/raw/cost_shared_items.rds")
research_team_cost <- read_rds("data/raw/research_team_cost.rds")
fx_cpi <- read_rds("data/raw/fx_cpi.rds")

# Analysis ----

## Respondents ----
# Participation status from the consent answer and the eligible children, and the relation to the children.
clean_respondents <- function(form) {
  main <- form$main
  main$consent <- classify_consent(main, progressed = main$record_ix %in% form$child$record_ix)
  if ("relation_child" %in% names(main)) main$relation_child <- classify_relation(main$relation_child)
  main
}

# clean every respondent table (all forms except CBE)
main <- map(raw[!str_detect(names(raw), "cbe")], clean_respondents)

# VBS Phase 1: interview venue (respondents were met in two towns) and earlier
# ESTIMATE interviews
for (sample in c("eth_phase1_vbs", "som_phase1_vbs")) {
  country <- str_sub(sample, 1, 3)
  main[[sample]]$int_location <- classify_venue(main[[sample]]$int_location, country)
  main[[sample]] <- classify_previous_survey(main[[sample]], country)
}

# VBS: whether the respondent had an eligible child
for (sample in str_subset(names(main), "vbs")) {
  main[[sample]]$participant_status <- classify_participant_status(main[[sample]]$hh_child_num)
}

## Children reported directly ----
# Dose counts and antigen indicators; on the household form, never-vaccinated children are
# coded unvaccinated and the source of each answer is completed.
clean_children <- function(child) {
  child |>
    classify_doses() |>
    derive_antigens()
}

# clean each form's child table
child <- map(raw[names(main)], \(form) clean_children(form$child))

# complete never-vaccinated children and answer sources (HH)
for (sample in c("eth_phase1_hh", "som_phase1_hh")) {
  child[[sample]] <-
    child[[sample]] |>
    complete_never_vaccinated() |>
    code_answer_source(holder_field = "has_card", household = TRUE)
}

# join each respondent to their children
frames <- map(set_names(names(main)), \(sample) {
  left_join(main[[sample]], select(child[[sample]], record_ix, !any_of(names(main[[sample]]))), by = "record_ix")
})

## Community-based enumeration ----
# One record per child. CBE was filled on paper and keyed in later: the date is the field day
# recovered for each record (missing where it could not be). Somalia Phase 2 asked about cards.
for (sample in str_subset(study_samples, "cbe")) {
  cbe <- raw[[sample]]
  if ("relation_child" %in% names(cbe)) cbe$relation_child <- classify_relation(cbe$relation_child)
  cbe <- clean_children(cbe)
  if (sample == "som_phase2_cbe") cbe <- code_answer_source(cbe, holder_field = "vaccination_card")
  frames[[sample]] <- cbe
}

## Children reported through the network module ----
# The same coding for each child reported through the network module.
network <- map(set_names(setdiff(names(main), "som_phase2_rds_all_enumerators")), \(sample) {
  children <-
    raw[[sample]]$network |>
    classify_doses(type = "network") |>
    derive_antigens()
  left_join(main[[sample]], select(children, record_ix, !any_of(names(main[[sample]]))), by = "record_ix")
})

## Analytic exclusions ----
# Flag the children left out of the directly reported analysis; the full frame stays for the fieldwork tables.
frames <- map(frames, \(frame) mutate(frame, analytic = TRUE))

# Ethiopia Phase 2 VBS screened caregivers of children under five, so its analysis keeps
# children aged 12-23 completed months (age_months = days / 30.4375)
eth_p2_vbs <- frames$eth_phase2_vbs
age_months <- eth_p2_vbs$age_months
screened <- eth_p2_vbs$consent %in% "Enrolled" & eth_p2_vbs$participant_status %in% "Enrolled with Eligible Child"
eth_p2_vbs$analytic <- !screened | (!is.na(age_months) & age_months >= 12 & age_months < 24)
frames$eth_phase2_vbs <- eth_p2_vbs

# one Somalia Phase 1 VBS form lists nine children born over eleven months; its children are
# left out of the direct analysis (the caregiver stays in the network module)
listed_nine <-
  raw$som_phase1_vbs$child |>
  count(record_ix) |>
  filter(n == 9) |>
  pull(record_ix)
frames$som_phase1_vbs$analytic[frames$som_phase1_vbs$record_ix %in% listed_nine] <- FALSE

## Field staff hours ----
# One row per person, day (or week) and activity: time-motion segments, the Somalia supervisor
# tracker and the coordinating staff's weekly timesheets.
segment_hours <-
  time_motion$segments |>
  transmute(
    source = "time-motion sheet", phase, country, method, role, person = person_id, date,
    activity = activity_category, segment, segment_order, hours, structural_absent, flag_negative, flag_long, flag_any
  )

# Somalia supervisor tracker
tracker_hours <-
  time_motion$supervisor_tracker |>
  transmute(source = "supervisor tracker", phase, country = "som", method, role = "supervisor", person, activity = "field work", hours)

# coordinator weekly timesheets
coordinator_hours <-
  time_motion$coordinator_weeks |>
  transmute(
    source = "coordinator timesheet", country = str_to_lower(country), method = str_to_lower(method),
    role = str_to_lower(role), person, organisation, date = week_start, activity = str_to_lower(activity), hours,
    hours_as_entered, activity_inferred, method_inferred
  )

# stack the three sources
hours <- bind_rows(segment_hours, tracker_hours, coordinator_hours)

## Cluster places ----
# The named place of each fielded HH and CBE cluster, capitalised as printed.
cluster_places <-
  cluster_places |>
  filter(fielded) |>
  mutate(place_name = str_replace(place_name, "^no named", "No named")) |>
  select(country, phase, method, cluster_id, place_name, place_type)

## Record counts ----
# Records in each KoboToolbox export before cleaning, one row per form.
# keep the form and its count
kobo_record_counts <- select(kobo_record_counts, country, phase, method, n_records)

## Tally sheets ----
# One row per tally sheet: households absent (Ethiopia Phase 1 HH), and absent, ineligible,
# refusing or completed (CBE), as numbers.
tallies <-
  tallies |>
  mutate(across(c(absent, ineligible, refused, completed), as.numeric)) |>
  arrange(phase, country, method, cluster)

## Card photographs ----
# One row per HH child with a coded photograph: photo counts and the status shown for Penta1,
# Penta3, OPV3 and MCV1 (yes, no or unknown), as plain text.
card_photo_status <-
  card_photo_status |>
  as_tibble() |>
  mutate(across(c(penta1, penta3, opv3, mcv1), as.character))

## Budget line items ----
# One row per budget line in the currency budgeted: birr (AAU), US dollars (SORDI, tablets) or
# Swiss francs by calendar-year column (UNIGE); Phase 1 at 2025 prices. Codes lower-cased.
cost_line_items <-
  cost_line_items |>
  as_tibble() |>
  mutate(country = str_to_lower(country), method = str_to_lower(method), study_phase = as.integer(study_phase))

## Shared budget lines ----
# The lines AAU and SORDI booked once for a country and phase, which each method's lines repeat
# (original currency); codes lower-cased.
cost_shared_items <-
  cost_shared_items |>
  as_tibble() |>
  mutate(country = str_to_lower(country), study_phase = as.integer(study_phase))

## Research-team cost ----
# UNIGE research-team Phase 1 hours at base day rates (8-hour day, 2025 US dollars, before
# overhead), summed by country (or both) and method (or cross-cutting).
research_team_cost <- research_team_cost |> as_tibble() |> mutate(day_rate_cost_usd = as.numeric(day_rate_cost_usd))

## Exchange rates and price index ----
# Mean mid-market rates over each fieldwork window or calendar year, and the US CPI-U means
# from 2025 to 2026 prices.
fx_cpi <- fx_cpi |> as_tibble() |> mutate(value = as.numeric(value))

# Save ----

# order the samples and write the clean files
frames <- frames[c(study_samples, "som_phase2_rds_all_enumerators")]
network <- network[intersect(study_samples, names(network))]

write_rds(frames, "output/clean/frames.rds")
write_rds(network, "output/clean/network.rds")
write_rds(tracking, "output/clean/rds_tracking.rds")
write_rds(cluster_weights, "output/clean/cluster_weights.rds")
write_rds(cluster_places, "output/clean/cluster_places.rds")
write_rds(kobo_record_counts, "output/clean/kobo_record_counts.rds")
write_rds(tallies, "output/clean/tallies.rds")
write_rds(card_photo_status, "output/clean/card_photo_status.rds")
write_rds(hours, "output/clean/hours.rds")
write_rds(cost_line_items, "output/clean/cost_line_items.rds")
write_rds(cost_shared_items, "output/clean/cost_shared_items.rds")
write_rds(research_team_cost, "output/clean/research_team_cost.rds")
write_rds(fx_cpi, "output/clean/fx_cpi.rds")
