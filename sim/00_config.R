#!/usr/bin/env Rscript
#
# 00_config.R
#
# Willem M. (Wim) Otte, w.m.otte@umcutrecht.nl
#
# Central configuration for the simulation study: paths, seed, workers and
# replication counts. Every sim/ script sources this file first.
# ==============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
})

# ---- Root ---------------------------------------------------------------------
# Walk up from the working directory until the repo root (DESCRIPTION of
# epiplexr) is found; EPIPLEXR_ROOT overrides.
.find_root <- function() {
  env <- Sys.getenv("EPIPLEXR_ROOT")
  if (nzchar(env)) return(normalizePath(env))
  d <- normalizePath(getwd())
  repeat {
    if (file.exists(file.path(d, "DESCRIPTION")) &&
        any(grepl("^Package: epiplexr", readLines(file.path(d, "DESCRIPTION"), 1L))))
      return(d)
    up <- dirname(d)
    if (identical(up, d)) stop("epiplexr root not found; set EPIPLEXR_ROOT")
    d <- up
  }
}

CFG <- list()
CFG$root <- .find_root()

# ---- Paths --------------------------------------------------------------------
CFG$dir_results <- file.path(CFG$root, "sim", "results")
CFG$dir_fig     <- file.path(CFG$root, "ms", "figures")

# ---- Reproducibility and compute ----------------------------------------------
CFG$seed      <- 20261109L
CFG$n_workers <- max(1L, min(8L, parallel::detectCores() - 2L))

# ---- Scale (MCSE-driven; set in the protocol) --------------------------------
CFG$demo       <- "--demo" %in% commandArgs(trailingOnly = TRUE) ||
                  !"--full" %in% commandArgs(trailingOnly = TRUE)
# 500/250 since amendment A2 (2026-11-09); the frozen protocol had 1000/500
CFG$n_sim_core <- if (CFG$demo) 100L else 500L
CFG$n_sim_sat  <- if (CFG$demo) 100L else 250L
CFG$n_sim_B    <- if (CFG$demo) 50L  else 200L   # Part B: pilot 50, full 200
CFG$n_val_B    <- 1e4L
CFG$n_val      <- 1e5L

for (d in c(CFG$dir_results, CFG$dir_fig)) {
  if (!dir.exists(d)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

suppressPackageStartupMessages(pkgload::load_all(CFG$root, quiet = TRUE))
set.seed(CFG$seed)
message(sprintf("[00_config] root=%s | demo=%s | workers=%d | seed=%d",
                CFG$root, CFG$demo, CFG$n_workers, CFG$seed))

# ---- Verdict for a paired difference --------------------------------------------
# "no difference" when |diff| <= 2 MCSE (so identical methods, diff = MCSE = 0,
# count as no difference), "<who> better/worse" otherwise, and NA when either
# is missing. Shared by the summary scripts (bug fix of 2026-11-14: NA and 0/0
# differences used to fall through to "worse").
.verdict <- function(diff, mcse, who) {
  dplyr::case_when(is.na(diff) | is.na(mcse) ~ NA_character_,
                   abs(diff) <= 2 * mcse ~ "no difference",
                   diff < 0 ~ paste(who, "better"),
                   TRUE ~ paste(who, "worse"))
}
