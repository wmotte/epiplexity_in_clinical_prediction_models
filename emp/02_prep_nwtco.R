#!/usr/bin/env Rscript
#
# 02_prep_nwtco.R
#
# Willem M. (Wim) Otte, w.m.otte@umcutrecht.nl
#
# National Wilms Tumor Study (survival::nwtco): relapse-free time, censored at
# CFG$horizon_years years. Five design columns: unfavourable histology (central
# pathology), stage II-IV and age in years. Split unit: study (NWTS-3 against
# NWTS-4), a temporal split.
# Outputs: emp/data/derived/nwtco.rds
# ==============================================================================

if (!exists("CFG")) source(file.path("emp", "00_config.R"))

h <- CFG$horizon_years
d <- tibble::as_tibble(survival::nwtco) |>
  transmute(time = pmin(edrel / 365.25, h),
            status = as.integer(rel == 1 & edrel / 365.25 <= h),
            x_unfav = as.integer(histol == 2), x_stage2 = as.integer(stage == 2),
            x_stage3 = as.integer(stage == 3), x_stage4 = as.integer(stage == 4),
            x_age = age / 12, split_unit = paste0("nwts", study)) |>
  mutate(row_id = row_number())
describe_derived(d, "nwtco")
write_rds(d, file.path(CFG$dir_derived, "nwtco.rds"))
