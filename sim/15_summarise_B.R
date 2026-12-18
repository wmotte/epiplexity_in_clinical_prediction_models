#!/usr/bin/env Rscript
#
# 15_summarise_B.R
#
# Willem M. (Wim) Otte, w.m.otte@umcutrecht.nl
#
# Summarises Part B as fixed in the Part B protocol: per scenario, imputation
# and method the calibration, accuracy and selection measures with MCSEs
# (Morris et al. 2019); failures per method; and the paired comparison of E5
# (B07) with every other method on excess log-loss and |slope - 1|.
# Outputs: sim/results/{summary_B,paired_B,failures_B}[_pilot].tsv
# ==============================================================================

if (!exists("CFG")) source(file.path("sim", "00_config.R"))
source(file.path(CFG$root, "sim", "12_methods_B.R"))

suffix <- if (CFG$demo) "_pilot" else ""
raw <- read_rds(file.path(CFG$dir_results, paste0("raw_B", suffix, ".rds")))
scen <- read_rds(file.path(CFG$dir_results, "scenarios_B.rds")) |>
  select(scenario_id, group, n, p, signal, family, mechanism, q)
out <- \(name) file.path(CFG$dir_results, paste0(name, suffix, ".tsv"))
keys <- c("scenario_id", "imputation", "method")

# ---- Failures -----------------------------------------------------------------
failures <- raw |>
  count(scenario_id, imputation, method, status) |>
  group_by(scenario_id, imputation, method) |>
  mutate(rate = n / sum(n)) |>
  ungroup() |>
  filter(status != "ok")
write_tsv(failures, out("failures_B"))

# ---- Per scenario, imputation and method --------------------------------------
ok <- raw |>
  filter(!startsWith(status, "error")) |>
  left_join(scen |> select(scenario_id, signal), by = "scenario_id") |>
  mutate(slope = if_else(signal == "null" | is.na(sd_lp) | sd_lp < 1e-10,
                         NA_real_, slope),
         tpr = if_else(signal == "null", NA_real_, tpr),
         fdr = if_else(signal == "null", as.numeric(n_blocks > 0), fdr)) |>
  select(-signal)
# binary rows carry citl and excess, survival rows oe, brier and ibs
for (col in c("citl", "oe", "excess", "brier", "ibs")) if (!col %in% names(ok)) ok[[col]] <- NA_real_
mcse_mean <- \(x) stats::sd(x, na.rm = TRUE) / sqrt(sum(!is.na(x)))
summary_B <- ok |>
  mutate(in_band = as.numeric(slope >= 0.9 & slope <= 1.1)) |>
  group_by(across(all_of(keys))) |>
  summarise(n_rep = n(),
            slope_mean = mean(slope, na.rm = TRUE), slope_mcse = mcse_mean(slope),
            slope_sd = stats::sd(slope, na.rm = TRUE),
            slope_sd_mcse = slope_sd / sqrt(2 * pmax(sum(!is.na(slope)) - 1, 0)),
            slope_undefined = mean(is.na(slope)),
            in_band = mean(in_band, na.rm = TRUE),
            in_band_mcse = sqrt(in_band * (1 - in_band) / sum(!is.na(slope))),
            citl_or_oe_mcse = mcse_mean(dplyr::coalesce(citl, oe)),
            citl_or_oe = mean(dplyr::coalesce(citl, oe), na.rm = TRUE),
            # MCSEs first: each mean below overwrites its column
            excess_mcse = mcse_mean(excess), excess = mean(excess, na.rm = TRUE),
            ibs_mcse = mcse_mean(ibs), ibs = mean(ibs, na.rm = TRUE),
            rmse_mcse = mcse_mean(rmse), rmse = mean(rmse),
            c_mcse = mcse_mean(c), c = mean(c),
            tpr_mcse = mcse_mean(tpr), tpr = mean(tpr, na.rm = TRUE),
            fdr_mcse = mcse_mean(fdr), fdr = mean(fdr),
            trap_mcse = mcse_mean(trap), trap = mean(trap),
            n_blocks_mcse = mcse_mean(n_blocks), n_blocks = mean(n_blocks),
            n_pred_mcse = mcse_mean(n_pred), n_pred = mean(n_pred),
            purity_mcse = mcse_mean(purity), purity = mean(purity),
            sd_lp_mcse = mcse_mean(sd_lp), sd_lp = mean(sd_lp),
            sec_mcse = mcse_mean(sec), sec = mean(sec), .groups = "drop") |>
  left_join(scen, by = "scenario_id") |>
  left_join(method_table_B, by = "method") |>
  relocate(group, n, p, signal, family, mechanism, q, .after = scenario_id)
write_tsv(summary_B, out("summary_B"))

# ---- Paired: E5 (B07) against each method --------------------------------------
measures <- c("excess", "ibs")   # primary: excess log-loss; IBS for Cox
paired_B <- ok |>
  mutate(abs_dev = abs(slope - 1)) |>
  select(scenario_id, imputation, rep, method, any_of(c(measures, "abs_dev"))) |>
  pivot_longer(any_of(c(measures, "abs_dev")), names_to = "measure") |>
  filter(!is.na(value)) |>
  pivot_wider(names_from = method, values_from = value) |>
  pivot_longer(-c(scenario_id, imputation, rep, measure, B07),
               names_to = "comparator", values_to = "comp") |>
  mutate(diff = B07 - comp) |>
  filter(!is.na(diff)) |>
  group_by(scenario_id, imputation, measure, comparator) |>
  summarise(n_pairs = n(), diff_mean = mean(diff), mcse = stats::sd(diff) / sqrt(n()),
            .groups = "drop") |>
  mutate(verdict = .verdict(diff_mean, mcse, "E5")) |>
  left_join(scen, by = "scenario_id") |>
  left_join(method_table_B |> rename(comparator = method), by = "comparator")
write_tsv(paired_B, out("paired_B"))
message("[15] done")
