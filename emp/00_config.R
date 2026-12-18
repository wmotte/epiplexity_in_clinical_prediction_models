#!/usr/bin/env Rscript
#
# 00_config.R
#
# Willem M. (Wim) Otte, w.m.otte@umcutrecht.nl
#
# Central configuration for the empirical split-design study: paths, seed,
# workers, EPV levels and subsample counts. Every emp/ script sources this file.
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
CFG$dir_raw     <- file.path(CFG$root, "emp", "data", "raw")
CFG$dir_derived <- file.path(CFG$root, "emp", "data", "derived")
CFG$dir_results <- file.path(CFG$root, "emp", "results")
CFG$dir_fig     <- file.path(CFG$root, "ms", "figures")

# ---- Reproducibility and compute ----------------------------------------------
CFG$seed      <- 20261109L
CFG$n_workers <- max(1L, min(8L, parallel::detectCores() - 2L))

# ---- Split design (the empirical protocol; Steyerberg Table 13.3) --------------------
CFG$demo         <- "--demo" %in% commandArgs(trailingOnly = TRUE)
CFG$epv_levels   <- c(5L, 10L, 20L)
CFG$n_subsamples <- if (CFG$demo) 10L else 100L
# a split unit is held out only if it has at least this many events and
# non-events (Collins et al. 2016: >= 100 events for a validation study)
CFG$min_unit_events <- 100L
# a development subsample may take at most this share of its pool, so the
# same-population validation set (the rest of the pool) keeps half or more
CFG$max_pool_share <- 0.5
CFG$horizon_years  <- 5
CFG$datasets <- c("gusto", "ist", "uci_heart", "rotterdam_gbsg", "nwtco",
                  "trialbench")

# ---- Raw-data helpers ---------------------------------------------------------
# Download `url` once into emp/data/raw/<name>/<file> and log URL, date and md5
# in SOURCE.txt. Downloaded files are data only.
get_raw <- function(name, url, file) {
  dir <- file.path(CFG$dir_raw, name)
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  dest <- file.path(dir, file)
  if (!file.exists(dest)) {
    utils::download.file(url, dest, mode = "wb", quiet = TRUE)
    cat(sprintf("%s\t%s\t%s\t%s\n", file, url, format(Sys.Date()),
                unname(tools::md5sum(dest))),
        file = file.path(dir, "SOURCE.txt"), append = TRUE)
    message(sprintf("[get] %s downloaded", file))
  } else {
    message(sprintf("[get] %s exists, skipped", file))
  }
  dest
}

# Summary printed by every prep script: n, events, rate, candidate df, EPV of
# the whole set (events = the smaller outcome class) and missingness.
describe_derived <- function(d, name) {
  surv <- "time" %in% names(d)
  ev <- if (surv) sum(d$status) else min(sum(d$outcome), sum(1 - d$outcome))
  xs <- grep("^x_", names(d), value = TRUE)
  message(sprintf("[prep] %s: n=%d, events=%d (rate %.3f), df=%d, EPV=%.1f",
                  name, nrow(d), if (surv) sum(d$status) else sum(d$outcome),
                  (if (surv) sum(d$status) else sum(d$outcome)) / nrow(d),
                  length(xs), ev / length(xs)))
  print(d |> count(split_unit, name = "n") |>
          left_join(d |> group_by(split_unit) |>
                      summarise(events = sum(if (surv) status else outcome)),
                    by = "split_unit"), n = Inf)
}

for (d in c(CFG$dir_raw, CFG$dir_derived, CFG$dir_results, CFG$dir_fig)) {
  if (!dir.exists(d)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

suppressPackageStartupMessages(pkgload::load_all(CFG$root, quiet = TRUE))
set.seed(CFG$seed)
message(sprintf("[00_config] root=%s | workers=%d | seed=%d",
                CFG$root, CFG$n_workers, CFG$seed))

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
