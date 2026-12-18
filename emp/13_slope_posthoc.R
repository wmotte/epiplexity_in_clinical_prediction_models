#!/usr/bin/env Rscript
#
# 13_slope_posthoc.R
#
# Willem M. (Wim) Otte, w.m.otte@umcutrecht.nl
#
# POST HOC (the empirical protocol, amendment E2). The frozen comparison of E1 ridge
# (M12) with each comparator on |slope - 1| uses the mean paired difference.
# Near-flat models give external slopes in the hundreds, so in the Cox data at
# EPV 5 that mean is dominated by a few samples and carries no information.
# This script repeats the comparison with the median paired difference per
# held-out unit (bootstrap MCSE over samples), averaged over units as in the
# primary analysis, with the same 2 x MCSE verdict rule.
# Outputs: emp/results/paired_slope_posthoc[_demo].tsv
# ==============================================================================

if (!exists("CFG")) source(file.path("emp", "00_config.R"))
source(file.path(CFG$root, "emp", "03_methods.R"))
suppressPackageStartupMessages(library(tidyverse))

suffix <- if (CFG$demo) "_demo" else ""
raw <- read_rds(file.path(CFG$dir_results, paste0("raw", suffix, ".rds")))
keys <- c("dataset", "family", "unit", "epv")

med_mcse <- function(x, B = 200L) {
  if (length(x) < 2) return(NA_real_)
  stats::sd(withr::with_seed(1L, replicate(B, stats::median(sample(x, replace = TRUE)))))
}

# ---- Paired median difference per unit ----------------------------------------
# only samples in which both methods have a defined slope enter a pair
unit_level <- raw |>
  filter(!control, !startsWith(status, "error")) |>
  transmute(across(all_of(keys)), validation, sub, method, abs_dev = abs(slope - 1)) |>
  pivot_wider(names_from = method, values_from = abs_dev) |>
  pivot_longer(-c(all_of(keys), validation, sub, M12),
               names_to = "comparator", values_to = "comp") |>
  mutate(diff = M12 - comp) |>
  filter(!is.na(diff)) |>
  group_by(across(all_of(keys)), validation, comparator) |>
  summarise(n_pairs = n(), diff_median = stats::median(diff),
            mcse = med_mcse(diff), .groups = "drop")

# ---- Average over units -------------------------------------------------------
paired_posthoc <- unit_level |>
  filter(is.finite(diff_median), is.finite(mcse)) |>
  group_by(dataset, epv, validation, comparator) |>
  summarise(n_units = n(), n_pairs = sum(n_pairs), diff_median = mean(diff_median),
            mcse = sqrt(sum(mcse^2)) / n(), .groups = "drop") |>
  mutate(verdict = .verdict(diff_median, mcse, "E1"),
         analysis = "post hoc") |>
  left_join(emp_method_table |> select(comparator = method, label), by = "comparator")
write_tsv(paired_posthoc,
          file.path(CFG$dir_results, paste0("paired_slope_posthoc", suffix, ".tsv")))
message("[13] done (post hoc)")
