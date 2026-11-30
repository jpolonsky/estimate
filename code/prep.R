# prep.R
# Builds the de-identified files in data/raw/ from the study team's internal
# data store. It cannot be run outside that store and is included to document
# how the released files are derived; helper and store names are illustrative.

pacman::p_load(sf, tidyverse)

# Corrected forms ----

# Each KoboToolbox form is read after the study's registered corrections
# (data-entry errors, deletions, retagged records and repaired RDS referrals),
# the assignment of household-survey clusters from the interview location, the
# normalisation of RDS participant codes and the Somalia Phase 2 RDS date
# cut-off, so the released records are exactly those the private estimates use.
# The classified and derived columns are then reverted to the answers as asked
# on the form, which 01_clean.R classifies and derives again.
forms <- read_corrected_forms()

# Identifiers ----

# integer codes that keep the C-locale sort order of the original values, so
# seeded draws, factor orders and fits are unchanged
recode_ids <- function(x, universe = x) {
  levels <- sort(unique(as.character(universe[!is.na(universe)])), method = "radix")
  match(as.character(x), levels)
}

# Removed from every table: names, form and device identifiers, location
# coordinates, photo links, free-text answers and the parts of RDS participant codes.
# Record, child, respondent, RDS participant and referral, and enumerator
# identifiers are recoded with recode_ids(); RDS participant and referral codes
# share one code list, as do the Somalia Phase 2 forms and tracking sheet.

# The Somalia village answer is free text and is released only as the place
# derived from it. Two Ethiopia Phase 2 VBS venues whose names reveal an
# institutional setting are released as "Institutional venue 1" and "2".

# Dates of birth and of doses ----

# No date of birth or dose date is released. Each child carries age_months
# (completed months at interview) and, per dose slot, its age at the dose in days.
# Ethiopian months are read at their middle day, Somali month labels at the 15th.
ethiopian_month_midpoint <- function(ec_year, ec_month) {
  new_year <- as.Date(sprintf("%04d-09-%02d", ec_year + 7L, ifelse(ec_year %% 4L == 0L, 12L, 11L)))
  start <- new_year + (ec_month - 1L) * 30L
  days <- ifelse(ec_month == 13L, ifelse(ec_year %% 4L == 3L, 6L, 5L), 30L)
  start + floor((days - 1L) / 2)
}

replace_birth_dates <- function(child, interview, birth, dose_dates) {
  child$age_months <- floor(as.numeric(as.Date(interview) - birth) / 30.4375)
  for (slot in names(dose_dates)) {
    child[[paste0(slot, "_age_days")]] <- as.numeric(dose_dates[[slot]]) - as.numeric(birth)
    child[[paste0(slot, "_dated")]] <- !is.na(dose_dates[[slot]])
  }
  child
}

# CBE was keyed in after fieldwork, so its date is the field day recovered for
# each record from the time-motion sheets and supervisor records.

# Forms ----

# HH, RDS and VBS forms are written as a list of main, child and network
# tables; CBE forms as one table, one row per child.
for (sample in names(forms)) write_rds(forms[[sample]], file.path("data/raw", paste0(sample, ".rds")))

# Supporting tables ----

# som_phase2_rds_tracking.rds: participant code, referral code and date only.
# cluster_weights.rds: the HH and CBE cluster frames, with the clusters fielded.
# tallies.rds: absent, ineligible, refusing and completed households per tally
# sheet, without device, staff or free-text fields.
# card_photo_status.rds: the status the coded card photographs show for Penta1,
# Penta3, OPV3 and MCV1, keyed on the recoded child identifier.
# cluster_places.rds: the gazetteer place name of each design cluster, no coordinates.
# kobo_record_counts.rds: records in each export before cleaning.

# Field staff hours ----

# Time-motion segments, supervisor tracker hours and coordinator timesheets,
# with every person replaced by one code across the three sources; the UNIGE
# research team's hours are summed over its members, so no member can be read.
time_motion <- read_time_motion()
people <- unique(c(time_motion$segments$person, time_motion$tracker$person, time_motion$coordinator$person))
time_motion <- map(time_motion, \(table) mutate(table, person = recode_ids(person, people)))
write_rds(time_motion, "data/raw/time_motion.rds")

# Costs ----

# Budget lines in the currency each partner budgeted in, recovered from the
# constant-2026-dollar line items by undoing the currency and price steps that
# 13_cost.R applies, and checked to convert back to them.
cost_line_items <- read_cost_line_items()

# Lines paying named roles are summed into one line per partner, role group,
# country, phase, method and every column the analysis reads, so no line gives one person's pay.
pay <- "fee|salary|payment|per.?diem|coodinator|officers|allowance"
personnel_group <- function(item, organisation, category) {
  x <- str_to_lower(item)
  group <- case_when(
    str_detect(x, "\\bpi\\b|co-pi|research assistant|\\bra\\b|central team|research coodinator|research officers") & str_detect(x, pay) ~ "research team personnel",
    str_detect(x, "supervisor") & (str_detect(x, pay) | organisation == "SORDI") & !str_detect(x, "flight|communication") ~ "field supervision personnel",
    str_detect(x, "field guide|facilitator") & str_detect(x, pay) ~ "field guide and facilitator personnel",
    category == "enumerator" & str_detect(x, paste0(pay, "|enumerators")) ~ "enumerator personnel"
  )
  if_else(is.na(group) | organisation == "UNIGE", NA_character_, paste(organisation, group))
}
cost_line_items <-
  cost_line_items |>
  mutate(group = personnel_group(item, organisation, cost_category)) |>
  summarise(amount = sum(amount), .by = c(country, organisation, method, item = coalesce(group, item), currency, fx_period, cost_category, cost_variability, cost_scope, study_phase))
write_rds(cost_line_items, "data/raw/cost_line_items.rds")

# cost_shared_items.rds: the lines AAU and SORDI booked once for a country and
# phase, which each method's lines repeat.
# research_team_cost.rds: the UNIGE research team's Phase 1 timesheet hours at
# each member's base day rate, summed over people and weeks by country and method.
# fx_cpi.rds: the exchange rates and US CPI-U values, with their public sources.

# Map layers ----

# data/geo/: the Figure 2 layers trimmed to the drawn panels, with OCHA's
# openly licensed Ethiopian admin 3 boundaries in place of FEWS NET's (Lake
# Tana cut out with Natural Earth lakes), and the town and field-base points.
