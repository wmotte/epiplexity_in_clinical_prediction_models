#!/usr/bin/env Rscript
#
# 02_prep_rotterdam_gbsg.R
#
# Willem M. (Wim) Otte, w.m.otte@umcutrecht.nl
#
# Rotterdam tumour bank (survival::rotterdam) and the German Breast Cancer
# Study Group trial (survival::gbsg): recurrence-free survival, defined as in
# the survival package vignette on validating a Cox model (recurrence or death,
# whichever comes first), censored at the horizon of CFG$horizon_years years.
# Nine design columns available in both cohorts. Chemotherapy is left out
# (not recorded in GBSG). Split unit: cohort.
# Outputs: emp/data/derived/rotterdam_gbsg.rds
# ==============================================================================

if (!exists("CFG")) source(file.path("emp", "00_config.R"))

h <- CFG$horizon_years
xs <- function(df, size_cat, grade) {
  df |> transmute(x_age = age, x_meno = meno,
                  x_size_20_50 = as.integer(size_cat == "20-50"),
                  x_size_gt50 = as.integer(size_cat == ">50"),
                  x_grade3 = as.integer(grade == 3), x_lnodes = log1p(nodes),
                  x_lpgr = log1p(pgr), x_ler = log1p(er), x_hormon = hormon)
}
rot <- survival::rotterdam
rfs_t <- ifelse(rot$recur == 1, rot$rtime, rot$dtime) / 365.25
rfs_d <- pmax(rot$recur, rot$death)
gb <- survival::gbsg
gb_size <- cut(gb$size, c(-Inf, 20, 50, Inf), labels = c("<=20", "20-50", ">50"))
d <- bind_rows(
  tibble(time = rfs_t, status = rfs_d, split_unit = "rotterdam") |>
    bind_cols(xs(rot, as.character(rot$size), rot$grade)),
  tibble(time = gb$rfstime / 365.25, status = gb$status, split_unit = "gbsg") |>
    bind_cols(xs(gb, as.character(gb_size), gb$grade))) |>
  mutate(status = as.integer(status == 1 & time <= h), time = pmin(time, h),
         row_id = row_number()) |>
  relocate(time, status)
describe_derived(d, "rotterdam_gbsg")
write_rds(d, file.path(CFG$dir_derived, "rotterdam_gbsg.rds"))
