#!/usr/bin/env Rscript
#
# 12_summarise.R
#
# Willem M. (Wim) Otte, w.m.otte@umcutrecht.nl
#
# Summarises the split-design runs as fixed in the empirical protocol: failures per
# method; per data set, held-out unit, EPV level, validation set and method the
# median calibration slope (bootstrap MCSE), the share of slopes in [0.9, 1.1]
# and the mean overall loss (log-loss or IPCW Brier) with MCSEs; and the paired
# comparison of E1 ridge (M12) with every comparator, per unit and averaged over
# units within a data set.
# Outputs: emp/results/{failures,summary,paired_unit,paired}[_demo].tsv
# ==============================================================================

if (!exists("CFG")) source(file.path("emp", "00_config.R"))
source(file.path(CFG$root, "emp", "03_methods.R"))

suffix <- if (CFG$demo) "_demo" else ""
raw <- read_rds(file.path(CFG$dir_results, paste0("raw", suffix, ".rds")))
out <- \(name) file.path(CFG$dir_results, paste0(name, suffix, ".tsv"))
keys <- c("dataset", "family", "unit", "epv", "control")

# ---- Failures -----------------------------------------------------------------
# a selected penalty above 1e30 is glmnet's lambda sentinel, not a tuned value
# (the empirical protocol, amendment E1); it must never reach the results
n_sentinel <- sum(raw$tau > 1e30, na.rm = TRUE)
if (n_sentinel > 0) stop("[12] ", n_sentinel, " rows with a sentinel penalty (> 1e30)")

failures <- raw |>
  filter(validation == "internal") |>
  count(dataset, control, method, status) |>
  group_by(dataset, control, method) |>
  mutate(rate = n / sum(n)) |>
  ungroup() |>
  filter(status != "ok")
write_tsv(failures, out("failures"))

# ---- Per block and method -----------------------------------------------------
ok <- raw |>
  filter(!startsWith(status, "error")) |>
  mutate(loss = if_else(family == "surv", brier, logloss),
         abs_dev = abs(slope - 1))
med_mcse <- function(x, B = 200L) {
  x <- x[!is.na(x)]
  if (length(x) < 2) return(NA_real_)
  stats::sd(withr::with_seed(1L, replicate(B, stats::median(sample(x, replace = TRUE)))))
}
summ <- ok |>
  group_by(across(all_of(keys)), validation, method) |>
  summarise(n_samples = n(),
            slope_median = stats::median(slope, na.rm = TRUE),
            slope_median_mcse = med_mcse(slope),
            slope_undefined = mean(is.na(slope)),
            slope_in_band = mean(slope >= 0.9 & slope <= 1.1, na.rm = TRUE),
            slope_in_band_mcse = sqrt(slope_in_band * (1 - slope_in_band) / n_samples),
            loss_mean = mean(loss), loss_mcse = stats::sd(loss) / sqrt(n_samples),
            c_mean = mean(if_else(family == "surv", c_uno, c), na.rm = TRUE),
            citl_or_oe = mean(if_else(family == "surv", oe, citl), na.rm = TRUE),
            sd_lp_median = stats::median(sd_lp), .groups = "drop") |>
  left_join(emp_method_table |> select(method, label), by = "method")
write_tsv(summ, out("summary"))

# ---- Paired: E1 ridge (M12) against each comparator ----------------------------
paired_unit <- ok |>
  filter(!control) |>
  select(all_of(keys), validation, sub, method, loss, abs_dev) |>
  pivot_longer(c(loss, abs_dev), names_to = "measure") |>
  pivot_wider(names_from = method, values_from = value) |>
  pivot_longer(-c(all_of(keys), validation, sub, measure, M12),
               names_to = "comparator", values_to = "comp") |>
  mutate(diff = M12 - comp) |>
  group_by(across(all_of(keys)), validation, measure, comparator) |>
  summarise(diff_mean = mean(diff, na.rm = TRUE),
            mcse = stats::sd(diff, na.rm = TRUE) / sqrt(sum(!is.na(diff))),
            n_pairs = sum(!is.na(diff)), .groups = "drop")
write_tsv(paired_unit, out("paired_unit"))

# units without a defined paired difference (e.g. |slope - 1| against the
# intercept-only model, whose slope never exists) are left out of the average
paired <- paired_unit |>
  filter(is.finite(diff_mean), is.finite(mcse)) |>
  group_by(dataset, epv, validation, measure, comparator) |>
  summarise(n_units = n(), diff_mean = mean(diff_mean),
            mcse = sqrt(sum(mcse^2)) / n(), .groups = "drop") |>
  mutate(verdict = .verdict(diff_mean, mcse, "E1")) |>
  left_join(emp_method_table |> select(comparator = method, label), by = "comparator")
write_tsv(paired, out("paired"))
message("[12] done")
