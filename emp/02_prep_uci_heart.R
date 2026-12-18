#!/usr/bin/env Rscript
#
# 02_prep_uci_heart.R
#
# Willem M. (Wim) Otte, w.m.otte@umcutrecht.nl
#
# UCI Heart Disease, four centres: angiographic disease (num > 0). The 12
# design columns use the predictors recorded in all centres: age, sex, chest
# pain type, resting blood pressure, fasting glucose, resting ECG, maximum heart
# rate, exercise angina and ST depression. Cholesterol is left out (coded 0 for
# every Swiss patient and many VA patients), as are slope, ca and thal (mostly
# missing outside Cleveland). Complete cases. Split unit: centre.
# Outputs: emp/data/derived/uci_heart.rds
# ==============================================================================

if (!exists("CFG")) source(file.path("emp", "00_config.R"))

cols <- c("age", "sex", "cp", "trestbps", "chol", "fbs", "restecg", "thalach",
          "exang", "oldpeak", "slope", "ca", "thal", "num")
read_centre <- function(centre) {
  readr::read_csv(file.path(CFG$dir_raw, "uci_heart", paste0("processed.", centre, ".data")),
                  col_names = cols, na = c("?", ""), col_types = readr::cols(.default = "d")) |>
    mutate(split_unit = centre)
}
d0 <- purrr::map_dfr(c("cleveland", "hungarian", "switzerland", "va"), read_centre) |>
  mutate(trestbps = na_if(trestbps, 0))
d <- d0 |>
  transmute(outcome = as.integer(num > 0), x_age = age, x_male = sex,
            x_cp1 = as.integer(cp == 1), x_cp2 = as.integer(cp == 2),
            x_cp3 = as.integer(cp == 3), x_bp = trestbps, x_fbs = fbs,
            x_ecg1 = as.integer(restecg == 1), x_ecg2 = as.integer(restecg == 2),
            x_maxhr = thalach, x_exang = exang, x_oldpeak = oldpeak, split_unit)
message("[prep] uci_heart: missing by predictor before complete-case selection:")
print(d |> summarise(across(starts_with("x_"), \(x) sum(is.na(x)))) |>
        pivot_longer(everything()) |> filter(value > 0))
d <- d |> drop_na(starts_with("x_")) |> mutate(row_id = row_number())
describe_derived(d, "uci_heart")
write_rds(d, file.path(CFG$dir_derived, "uci_heart.rds"))
