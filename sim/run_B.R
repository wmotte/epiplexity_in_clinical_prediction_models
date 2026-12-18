#!/usr/bin/env Rscript
#
# run_B.R
#
# Willem M. (Wim) Otte, w.m.otte@umcutrecht.nl
#
# Part B pipeline: scenarios, run, summary. --demo (default) runs the two
# pilot cells of gate G4 at 50 replicates; --full runs the frozen design.
# Use VECLIB_MAXIMUM_THREADS=1 with forked workers.
# Outputs: see the individual scripts, plus session_provenance_B[_pilot].txt
# ==============================================================================

source(file.path("sim", "00_config.R"))
for (f in c("11_scenarios_B.R", "13_run_B.R", "15_summarise_B.R")) {
  source(file.path(CFG$root, "sim", f))
}

suffix <- if (CFG$demo) "_pilot" else ""
si <- sessionInfo()
pk <- c("epiplexr", "glmnet", "grpreg", "survival", "mgcv", "furrr")
writeLines(c(
  sprintf("date: %s", format(Sys.time(), "%Y-%m-%d %H:%M")),
  sprintf("R: %s", R.version.string),
  sprintf("BLAS: %s", si$BLAS),
  sprintf("VECLIB_MAXIMUM_THREADS: %s", Sys.getenv("VECLIB_MAXIMUM_THREADS")),
  sprintf("seed: %d | workers: %d | n_sim_B: %d | n_val_B: %d", CFG$seed,
          CFG$n_workers, CFG$n_sim_B, CFG$n_val_B),
  sprintf("%s %s", pk, map_chr(pk, \(p) as.character(utils::packageVersion(p))))),
  file.path(CFG$dir_results, paste0("session_provenance_B", suffix, ".txt")))
message("[run_B] done")
