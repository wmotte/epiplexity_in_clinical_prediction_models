#!/usr/bin/env Rscript
#
# 05_summarise.R
#
# Willem M. (Wim) Otte, w.m.otte@umcutrecht.nl
#
# Summarises Part A with Monte Carlo standard errors (Morris et al. 2019,
# Table 6): per scenario, validation set and method the performance measures
# of the simulation protocol; the paired comparison of E1 ridge (M12) against every
# other method, with the aim-A1 comparators (M02, M03, M04-M08) flagged as
# primary; failure counts; and, in the pilot, the gate G1 table.
# Outputs: sim/results/summary_A[_demo].tsv, paired_A[_demo].tsv,
#          failures_A[_demo].tsv, g1_pilot.tsv (demo only)
# ==============================================================================

if (!exists("CFG")) source(file.path("sim", "00_config.R"))
if (!exists("method_table")) source(file.path(CFG$root, "sim", "02_methods.R"))

suffix <- if (CFG$demo) "_demo" else ""
raw <- read_rds(file.path(CFG$dir_results, paste0("raw_A", suffix, ".rds")))
inst <- read_rds(file.path(CFG$dir_results, paste0("instability_A", suffix, ".rds")))
scen <- read_rds(file.path(CFG$dir_results, "scenarios_A.rds")) |> select(-truth)
out <- \(name) file.path(CFG$dir_results, paste0(name, suffix, ".tsv"))

# ---- Failures -----------------------------------------------------------------
failures <- raw |>
  filter(validation == "main") |>
  # condition messages can span lines, which would break the TSV
  mutate(status = stringr::str_squish(status)) |>
  count(scenario_id, method, status) |>
  group_by(scenario_id, method) |>
  mutate(rate = n / sum(n)) |>
  ungroup() |>
  filter(status != "ok")
write_tsv(failures, out("failures_A"))

# ---- Performance measures with MCSE ---------------------------------------------
ok <- raw |> filter(!startsWith(status, "error"))
mean_mcse <- function(x) c(mean(x, na.rm = TRUE),
                           stats::sd(x, na.rm = TRUE) / sqrt(sum(!is.na(x))))

summ <- ok |>
  group_by(scenario_id, validation, method) |>
  group_modify(function(d, key) {
    n <- nrow(d)
    in_band <- mean(d$slope >= 0.9 & d$slope <= 1.1, na.rm = TRUE)
    rows <- list(
      slope_mean = mean_mcse(d$slope),
      slope_sd = c(stats::sd(d$slope, na.rm = TRUE),
                   stats::sd(d$slope, na.rm = TRUE) / sqrt(2 * (n - 1))),
      slope_median = c(stats::median(d$slope, na.rm = TRUE), NA),
      slope_in_0.9_1.1 = c(in_band, sqrt(in_band * (1 - in_band) / n)),
      abs_slope_minus_1 = mean_mcse(abs(d$slope - 1)),
      # slope undefined when all slopes are shrunk to zero; counted, not hidden
      slope_undefined = c(mean(is.na(d$slope)), NA),
      sd_lp = mean_mcse(d$sd_lp),
      sec_median = c(stats::median(d$sec), NA))
    meas <- intersect(c("citl", "excess", "c", "rmse", "mae", "oe", "brier", "ibs"),
                      names(d))
    for (m in meas) rows[[paste0(m, "_mean")]] <- mean_mcse(d[[m]])
    if (all(!is.na(d$shrinkage)) && key$method != "M18") {
      err <- d$shrinkage - d$s_oracle
      rows$shrink_bias <- mean_mcse(err)
      rmse <- sqrt(mean(err^2))
      rows$shrink_rmse <- c(rmse, stats::sd(err^2) / sqrt(n) / (2 * rmse))
    }
    tibble(measure = names(rows), estimate = map_dbl(rows, 1),
           mcse = map_dbl(rows, 2), n_rep = n)
  }) |>
  ungroup() |>
  bind_rows(inst |>
              transmute(scenario_id, validation = "main", method,
                        measure = measure, estimate = value, mcse, n_rep)) |>
  left_join(method_table |> select(method, label), by = "method") |>
  left_join(scen, by = "scenario_id") |>
  relocate(group, p, epv, pattern, .after = scenario_id)
write_tsv(summ, out("summary_A"))

# ---- Paired primary comparison: M12 against M04-M08 ------------------------------
# M12 against every other method. `primary` marks the comparators of aim A1
# (Firth and FLIC included) and the frozen M04-M08 list. Measures: excess
# log-loss (logistic only; no excess log-loss exists for the Cox scenarios),
# the integrated Brier score (Cox only, as in Part B) and |slope - 1|.
# Comparisons without any defined pair (e.g. Firth in the Cox scenarios, or
# excess log-loss for Cox) are dropped rather than given a verdict; before
# 2026-11-14 they were kept with diff_mean NA and fell through to "E1 worse".
primary_A <- c("M02", "M03", "M04", "M05", "M06", "M07", "M08")
paired <- ok |>
  filter(validation == "main") |>
  mutate(abs_dev = abs(slope - 1)) |>
  select(scenario_id, rep, method, excess, any_of("ibs"), abs_dev) |>  # no ibs in the pilot
  pivot_longer(any_of(c("excess", "ibs", "abs_dev")), names_to = "measure") |>
  pivot_wider(names_from = method, values_from = value) |>
  pivot_longer(-c(scenario_id, rep, measure, M12), names_to = "comparator",
               values_to = "comp") |>
  mutate(diff = M12 - comp) |>
  group_by(scenario_id, measure, comparator) |>
  summarise(n_rep = sum(!is.na(diff)),
            diff_mean = mean(diff, na.rm = TRUE),
            mcse = stats::sd(diff, na.rm = TRUE) / sqrt(n_rep), .groups = "drop") |>
  filter(n_rep >= 2) |>
  # in the null control (C1) the true risk is constant, so the calibration
  # slope is not defined (the protocol) and |slope - 1| is not compared there
  filter(!(measure == "abs_dev" &
             scenario_id %in% scen$scenario_id[scen$group == "C1"])) |>
  mutate(primary = comparator %in% primary_A,
         verdict = .verdict(diff_mean, mcse, "E1")) |>
  relocate(diff_mean, mcse, n_rep, .after = comparator)
write_tsv(paired, out("paired_A"))

# ---- Gate G1 (pilot) --------------------------------------------------------------
if (CFG$demo) {
  g1 <- ok |>
    filter(validation == "main", method %in% c("M15", "M17")) |>
    group_by(scenario_id, method) |>
    summarise(df_E_mcse = stats::sd(df) / sqrt(n()),
              d_oracle_mcse = stats::sd(d_oracle) / sqrt(n()),
              diff_mcse = stats::sd(df - d_oracle) / sqrt(n()),
              df_E = mean(df), d_oracle = mean(d_oracle), n_rep = n(),
              .groups = "drop") |>
    mutate(rel_error = df_E / d_oracle - 1,
           rel_error_mcse = diff_mcse / d_oracle,
           within_10pct = abs(rel_error) <= 0.10) |>
    left_join(scen |> select(scenario_id, pilot_id, p, epv, pattern),
              by = "scenario_id") |>
    left_join(method_table |> select(method, label), by = "method")
  write_tsv(g1, file.path(CFG$dir_results, "g1_pilot.tsv"))
  print(g1 |> select(pilot_id, p, epv, pattern, label, df_E, d_oracle, rel_error,
                     within_10pct))
}
message("[05] done")
