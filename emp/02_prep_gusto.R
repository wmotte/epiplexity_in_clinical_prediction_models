#!/usr/bin/env Rscript
#
# 02_prep_gusto.R
#
# Willem M. (Wim) Otte, w.m.otte@umcutrecht.nl
#
# GUSTO-I (predtools::gusto): 30-day mortality with Steyerberg's eight binary
# predictors (2019, Ch 13, Table 13.3): shock, age > 65, high risk (anterior
# infarct or previous MI), diabetes, hypotension, tachycardia, time to relief
# > 1 h and female sex. Split unit: the 16 regions (regl).
# Outputs: emp/data/derived/gusto.rds
# ==============================================================================

if (!exists("CFG")) source(file.path("emp", "00_config.R"))

g <- get(utils::data("gusto", package = "predtools", envir = environment()))
d <- tibble::as_tibble(g) |>
  transmute(outcome = as.integer(day30),
            x_sho = as.integer(sho), x_a65 = as.integer(age > 65),
            x_hig = as.integer(hig), x_dia = as.integer(dia),
            x_hyp = as.integer(hyp), x_hrt = as.integer(hrt),
            x_ttr = as.integer(ttr), x_female = as.integer(sex == "female"),
            split_unit = sprintf("region_%02d", regl)) |>
  mutate(row_id = row_number())
# coding check against the source variables (data card, known issues)
# (the predtools help calls hrt hormone replacement; it is heart rate > 80)
message(sprintf(paste("[prep] gusto: agreement hyp = sysbp < 100: %.4f; hrt = pulse > 80: %.4f;",
                      "hig = anterior or previous MI: %.4f; sho = Killip III-IV: %.4f"),
                mean(g$hyp == (g$sysbp < 100)), mean(g$hrt == (g$pulse > 80)),
                mean(g$hig == (g$ant == 1 | g$pmi == "yes")),
                mean(g$sho == (g$Killip %in% c("III", "IV")))))
describe_derived(d, "gusto")
write_rds(d, file.path(CFG$dir_derived, "gusto.rds"))
