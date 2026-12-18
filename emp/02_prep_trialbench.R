#!/usr/bin/env Rscript
#
# 02_prep_trialbench.R
#
# Willem M. (Wim) Otte, w.m.otte@umcutrecht.nl
#
# TrialBench, mortality-event task (Chen et al. 2025): any death reported in
# a trial's posted results (0/1). The unit is a trial, not a patient. The
# TrialBench train/test files of all four phases are pooled; their random
# 80/20 split is not used. Predictors are 26 design columns built from the
# structured registry fields only (design, interventions, eligibility,
# sponsor, ICD-10 chapter of the condition): no free text and no
# DrugBank-derived SMILES. Split unit: registration period, from the
# sequential NCT number (NCT00 ... NCT05; NCT06 is pooled with NCT05).
# Outputs: emp/data/derived/trialbench.rds
# ==============================================================================

if (!exists("CFG")) source(file.path("emp", "00_config.R"))

dir <- file.path(CFG$dir_raw, "trialbench", "unzipped", "mortality-event-prediction")
read_part <- function(ph, part) {
  # files are parsed as data, every column as text
  x <- readr::read_csv(file.path(dir, ph, paste0(part, "_x.csv")),
                       col_types = readr::cols(.default = "c"),
                       name_repair = "minimal", show_col_types = FALSE)
  y <- readr::read_csv(file.path(dir, ph, paste0(part, "_y.csv")),
                       col_types = readr::cols(.default = "c"),
                       name_repair = "minimal", show_col_types = FALSE)
  names(x)[1] <- "nct"
  names(y) <- c("nct", "mortality_rate", "event")
  inner_join(x, y, by = "nct")
}
raw <- expand_grid(ph = paste0("Phase", 1:4), part = c("train", "test")) |>
  pmap_dfr(read_part)
stopifnot(!anyDuplicated(raw$nct))

# age limits in years ('18 Years', '6 Months', ...); no limit is NA
age_years <- function(x) {
  num <- readr::parse_number(x)
  unit <- stringr::str_remove(stringr::str_to_lower(stringr::str_extract(x, "[A-Za-z]+$")), "s$")
  num / dplyr::case_when(unit == "year" ~ 1, unit == "month" ~ 12, unit == "week" ~ 52,
                         unit == "day" ~ 365, unit == "hour" ~ 8760, TRUE ~ NA_real_)
}
num <- function(x) as.numeric(x)
any_n <- function(x) as.integer(dplyr::coalesce(num(x), 0) > 0)
icd_any <- function(codes, pattern) as.integer(stringr::str_detect(dplyr::coalesce(codes, ""), pattern))

d0 <- raw |>
  transmute(
    outcome = as.integer(event),
    # phase (reference: phase 1)
    x_phase2 = as.integer(phase == "Phase 2"), x_phase3 = as.integer(phase == "Phase 3"),
    x_phase4 = as.integer(phase == "Phase 4"),
    # size and design; enrollment in posted results is the actual enrollment,
    # used as a stand-in for the planned size (see the data card)
    x_log_enrol = log(num(enrollment)),
    x_log_arms = log(dplyr::coalesce(num(number_of_arms), 1)),
    x_random = as.integer(dplyr::coalesce(`study_design_info/allocation`, "") == "Randomized"),
    x_masking = dplyr::coalesce(num(`study_design_info/masking_num`), 0),
    x_placebo = any_n(`Placebo Comparator Arm Number`),
    x_treatment = as.integer(`study_design_info/primary_purpose` %in% "Treatment"),
    x_prevention = as.integer(`study_design_info/primary_purpose` %in% "Prevention"),
    # intervention types
    x_drug = any_n(`Drug intervention Number`),
    x_biological = any_n(`Biological intervention Number`),
    x_device = any_n(`Device intervention Number`),
    x_procedure = any_n(`Procedure intervention Number`),
    x_behavioral = any_n(`Behavioral intervention Number`),
    x_radiation = any_n(`Radiation intervention Number`),
    # eligibility
    x_healthy = as.integer(`eligibility/healthy_volunteers` %in% "Accepts Healthy Volunteers"),
    x_min_age = dplyr::coalesce(age_years(`eligibility/minimum_age`), 0),
    x_older = as.integer(is.na(`eligibility/maximum_age`) |
                           dplyr::coalesce(age_years(`eligibility/maximum_age`), Inf) >= 65),
    # oversight and sponsor
    x_dmc = as.integer(`oversight_info/has_dmc` %in% "Yes"),
    x_industry = as.integer(`sponsors/lead_sponsor/agency_class` %in% "Industry"),
    # ICD-10 chapter of the condition codes
    x_icd_cancer = icd_any(icdcode, "'C[0-9]"),
    x_icd_circ = icd_any(icdcode, "'I[0-9]"),
    x_icd_infect = icd_any(icdcode, "'[AB][0-9]"),
    x_icd_resp = icd_any(icdcode, "'J[0-9]"),
    x_icd_missing = as.integer(is.na(icdcode)),
    split_unit = paste0("nct", pmin(substr(nct, 4, 5), "05")),
    nct)
message(sprintf("[prep] trialbench: %d trials; missing by predictor:", nrow(d0)))
print(d0 |> summarise(across(starts_with("x_"), \(x) sum(!is.finite(x)))) |>
        pivot_longer(everything()) |> filter(value > 0))
d <- d0 |> filter(if_all(starts_with("x_"), is.finite)) |> mutate(row_id = row_number())
print(d |> count(split_unit, outcome) |> pivot_wider(names_from = outcome, values_from = n))
describe_derived(d, "trialbench")
write_rds(d, file.path(CFG$dir_derived, "trialbench.rds"))
