#!/usr/bin/env Rscript
#
# run_all.R
#
# Willem M. (Wim) Otte, w.m.otte@umcutrecht.nl
#
# Runs the simulation study end to end. --demo (default) runs the Part A
# pilot (four cells, gate G1); --full runs every Part A scenario at its
# protocol replicate count, resuming from finished scenarios.
# Outputs: see the scripts; plus sim/results/session_provenance.txt
# ==============================================================================

source(file.path("sim", "00_config.R"))

# Always rebuild the scenario table: its replicate counts follow --demo/--full,
# so a table left by the pilot must not drive a full run (it did once, see the
# 2026-11-09 amendment in the protocol).
source(file.path(CFG$root, "sim", "01_scenarios.R"))
source(file.path(CFG$root, "sim", "03_run_A.R"))
source(file.path(CFG$root, "sim", "05_summarise.R"))
source(file.path(CFG$root, "sim", "06_figures.R"))

# ---- Provenance ---------------------------------------------------------------
si <- sessionInfo()
pkgs <- c("epiplexr", "glmnet", "mgcv", "brglm2", "survival", "furrr", "future")
writeLines(c(
  sprintf("run: %s (%s)", format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
          if (CFG$demo) "demo/pilot" else "full"),
  sprintf("R: %s", R.version.string),
  sprintf("platform: %s", si$platform),
  sprintf("RNG: %s", paste(RNGkind(), collapse = ", ")),
  sprintf("BLAS: %s (VECLIB_MAXIMUM_THREADS=%s)", extSoftVersion()[["BLAS"]],
          Sys.getenv("VECLIB_MAXIMUM_THREADS", "unset")),
  sprintf("seed: %d", CFG$seed),
  sprintf("workers: %d", CFG$n_workers),
  sprintf("git: %s", tryCatch(system("git rev-parse --short HEAD", intern = TRUE),
                              error = function(e) "unknown")),
  sprintf("%s %s", pkgs, map_chr(pkgs, \(p) as.character(packageVersion(p))))),
  file.path(CFG$dir_results, "session_provenance.txt"))
message("[run_all] done")
