#!/usr/bin/env Rscript
#
# run_all.R
#
# Willem M. (Wim) Otte, w.m.otte@umcutrecht.nl
#
# Runs the empirical split-design study end to end: downloads (skipped when
# present), preparation, job table, fits and validation, summaries. --demo runs
# 10 development samples per block instead of 100. Finished blocks are skipped.
# Outputs: see the scripts; plus emp/results/session_provenance[_demo].txt
# ==============================================================================

source(file.path("emp", "00_config.R"))
for (f in c("01_get_ist.R", "01_get_uci_heart.R", "01_get_trialbench.R",
            paste0("02_prep_", CFG$datasets, ".R"),
            "10_split_design.R", "11_fit_validate.R", "12_summarise.R",
            "13_slope_posthoc.R")) {
  source(file.path(CFG$root, "emp", f))
}

si <- sessionInfo()
pkgs <- c("epiplexr", "glmnet", "mgcv", "brglm2", "survival", "predtools", "furrr", "future")
writeLines(c(
  sprintf("run: %s (%s)", format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
          if (CFG$demo) "demo" else "full"),
  sprintf("R: %s", R.version.string),
  sprintf("platform: %s", si$platform),
  sprintf("BLAS: %s (VECLIB_MAXIMUM_THREADS=%s)", extSoftVersion()[["BLAS"]],
          Sys.getenv("VECLIB_MAXIMUM_THREADS", "unset")),
  sprintf("seed: %d", CFG$seed),
  sprintf("workers: %d", CFG$n_workers),
  sprintf("git: %s", tryCatch(system("git rev-parse --short HEAD", intern = TRUE),
                              error = function(e) "unknown")),
  sprintf("%s %s", pkgs, map_chr(pkgs, \(p) as.character(packageVersion(p))))),
  file.path(CFG$dir_results, paste0("session_provenance", if (CFG$demo) "_demo", ".txt")))
message("[run_all] done")
