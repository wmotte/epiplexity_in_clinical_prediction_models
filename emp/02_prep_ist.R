#!/usr/bin/env Rscript
#
# 02_prep_ist.R
#
# Willem M. (Wim) Otte, w.m.otte@umcutrecht.nl
#
# International Stroke Trial: death or dependency at six months (OCCODE 1-2
# against 3-4; 0 and 9 are missing and excluded). Predictors are the 24 design
# columns recorded at randomisation; allocated trial treatment is left out.
# Patients from the pilot phase lack atrial fibrillation and are excluded
# (complete cases). Split unit: country.
# Outputs: emp/data/derived/ist.rds
# ==============================================================================

if (!exists("CFG")) source(file.path("emp", "00_config.R"))

raw <- readr::read_csv(file.path(CFG$dir_raw, "ist", "IST_corrected.csv"),
                       locale = readr::locale(encoding = "latin1"),
                       show_col_types = FALSE, guess_max = 20000)
yn <- function(x) dplyr::case_when(x == "Y" ~ 1L, x %in% c("N", "C") ~ 0L, TRUE ~ NA_integer_)
d0 <- raw |>
  filter(OCCODE %in% 1:4) |>
  transmute(outcome = as.integer(OCCODE %in% 1:2),
            x_age = AGE, x_male = as.integer(SEX == "M"), x_sbp = RSBP,
            x_delay = RDELAY,
            x_drowsy = as.integer(RCONSC == "D"), x_uncons = as.integer(RCONSC == "U"),
            x_sleep = yn(RSLEEP), x_af = yn(RATRIAL), x_ct = yn(RCT),
            x_visinf = yn(RVISINF), x_hep24 = yn(RHEP24), x_asp3 = yn(RASP3),
            # deficits: Y against N or 'cannot assess' (C)
            across(c(RDEF1:RDEF8), yn, .names = "x_{tolower(.col)}"),
            x_tacs = as.integer(STYPE == "TACS"), x_pacs = as.integer(STYPE == "PACS"),
            x_pocs = as.integer(STYPE == "POCS"), x_oth = as.integer(STYPE == "OTH"),
            split_unit = COUNTRY)
message(sprintf("[prep] ist: %d with known 6-month outcome; missing by predictor:",
                nrow(d0)))
print(d0 |> summarise(across(starts_with("x_"), \(x) sum(is.na(x)))) |>
        pivot_longer(everything()) |> filter(value > 0))
d <- d0 |> drop_na(starts_with("x_")) |> mutate(row_id = row_number())
describe_derived(d, "ist")
write_rds(d, file.path(CFG$dir_derived, "ist.rds"))
