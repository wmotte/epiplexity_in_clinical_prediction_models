#!/usr/bin/env Rscript
#
# 03_run_A.R
#
# Willem M. (Wim) Otte, w.m.otte@umcutrecht.nl
#
# Runs Part A: with --demo the four pilot cells at the demo replicate count,
# with --full every scenario at its protocol replicate count. Replicates of a
# cell run in parallel. Each scenario is saved as soon as it finishes, and
# finished scenarios are skipped on a rerun (delete the file to redo one), so
# a long run can be resumed. Instability is computed per scenario from the
# panel predictions, which are not kept.
# Outputs: sim/results/raw_A/scen_<id>.rds, sim/results/raw_A.rds,
#          sim/results/instability_A.rds
# ==============================================================================

if (!exists("CFG")) source(file.path("sim", "00_config.R"))
source(file.path(CFG$root, "sim", "02_methods.R"))

scen <- read_rds(file.path(CFG$dir_results, "scenarios_A.rds"))
if (CFG$demo) scen <- scen |> filter(!is.na(pilot_id))
dir_raw <- file.path(CFG$dir_results, if (CFG$demo) "raw_A_demo" else "raw_A")
dir.create(dir_raw, showWarnings = FALSE, recursive = TRUE)

# ---- Instability (Riley and Collins 2023) -------------------------------------
# For each panel patient, the SD of the predicted risk across replicates, then
# the mean over patients; and the mean absolute error from the true risk.
# MCSE by a bootstrap over replicates.
instability <- function(P, truth, B = 200L) {
  stat <- function(M) c(inst_sd = mean(apply(M, 2, stats::sd)),
                        inst_mae = mean(abs(sweep(M, 2, truth))))
  est <- stat(P)
  boot <- withr::with_seed(1L, replicate(B, stat(P[sample.int(nrow(P), replace = TRUE), , drop = FALSE])))
  tibble(measure = names(est), value = unname(est),
         mcse = unname(apply(boot, 1, stats::sd)))
}

panel_truth <- function(sc, val, n_panel = 500L) {
  i <- seq_len(n_panel)
  if (sc$family == "surv") exp(-val$rate * val$t_star^val$shape * exp(val$lp[i]))
  else val$risk[i]
}

# ---- Run ----------------------------------------------------------------------
future::plan(future::multicore, workers = CFG$n_workers)
for (k in seq_len(nrow(scen))) {
  sc <- scen[k, ]
  f_out <- file.path(dir_raw, sprintf("scen_%03d.rds", sc$scenario_id))
  if (file.exists(f_out)) {
    message(sprintf("[03] scenario %d exists, skipped", sc$scenario_id))
    next
  }
  n_sim <- if (CFG$demo) CFG$n_sim_core else sc$n_sim
  t0 <- Sys.time()
  vals <- make_validation(sc)
  res <- furrr::future_map(seq_len(n_sim), \(r) run_rep(sc, r, vals),
                           .options = furrr::furrr_options(seed = NULL))
  rows <- bind_rows(map(res, "rows"))
  truth <- panel_truth(sc, vals$main)
  ids <- unique(unlist(map(res, \(x) names(x$panel))))
  inst <- map_dfr(ids, function(id) {
    P <- do.call(rbind, compact(map(res, \(x) x$panel[[id]])))
    instability(P, truth) |> mutate(method = id, n_rep = nrow(P))
  }) |> mutate(scenario_id = sc$scenario_id, .before = 1)
  write_rds(list(rows = rows, instability = inst), f_out)
  message(sprintf("[03] scenario %d (%s, p=%d, EPV=%s, %s) %d reps in %.1f min",
                  sc$scenario_id, sc$group, sc$p, sc$epv, sc$pattern, n_sim,
                  as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
future::plan(future::sequential)

# ---- Combine ------------------------------------------------------------------
parts <- map(list.files(dir_raw, "^scen_\\d+\\.rds$", full.names = TRUE), read_rds)
suffix <- if (CFG$demo) "_demo" else ""
write_rds(bind_rows(map(parts, "rows")),
          file.path(CFG$dir_results, paste0("raw_A", suffix, ".rds")))
write_rds(bind_rows(map(parts, "instability")),
          file.path(CFG$dir_results, paste0("instability_A", suffix, ".rds")))
message("[03] done")
