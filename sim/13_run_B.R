#!/usr/bin/env Rscript
#
# 13_run_B.R
#
# Willem M. (Wim) Otte, w.m.otte@umcutrecht.nl
#
# Runs Part B: with --demo the two pilot cells of gate G4, with --full every
# scenario. Replicates run in parallel (forked workers share the validation
# set). Each scenario is saved when it finishes and skipped on a rerun.
# Outputs: sim/results/raw_B[_pilot]/scen_<id>.rds, sim/results/raw_B[_pilot].rds
# ==============================================================================

if (!exists("CFG")) source(file.path("sim", "00_config.R"))
source(file.path(CFG$root, "sim", "12_methods_B.R"))

scen <- read_rds(file.path(CFG$dir_results, "scenarios_B.rds"))
if (CFG$demo) scen <- scen |> filter(pilot)
suffix <- if (CFG$demo) "_pilot" else ""
dir_raw <- file.path(CFG$dir_results, paste0("raw_B", suffix))
dir.create(dir_raw, showWarnings = FALSE, recursive = TRUE)

future::plan(future::multicore, workers = CFG$n_workers)
for (k in seq_len(nrow(scen))) {
  sc <- scen[k, ]
  f_out <- file.path(dir_raw, sprintf("scen_%03d.rds", sc$scenario_id))
  if (file.exists(f_out)) {
    message(sprintf("[13] scenario %d exists, skipped", sc$scenario_id))
    next
  }
  t0 <- Sys.time()
  val <- make_validation_B(sc)
  rows <- furrr::future_map_dfr(seq_len(sc$n_sim), \(r) run_rep_B(sc, r, val),
                                .options = furrr::furrr_options(seed = NULL))
  write_rds(rows, f_out)
  message(sprintf("[13] scenario %d (%s, n=%d, p=%d, %s, %s q=%.1f) %d reps in %.1f min",
                  sc$scenario_id, sc$group, sc$n, sc$p, sc$signal, sc$mechanism,
                  sc$q, sc$n_sim, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  rm(val); gc(verbose = FALSE)
}
future::plan(future::sequential)

parts <- map(list.files(dir_raw, "^scen_[0-9]+[.]rds$", full.names = TRUE), read_rds)
write_rds(bind_rows(parts), file.path(CFG$dir_results, paste0("raw_B", suffix, ".rds")))
message("[13] done")
