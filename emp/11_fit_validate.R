#!/usr/bin/env Rscript
#
# 11_fit_validate.R
#
# Willem M. (Wim) Otte, w.m.otte@umcutrecht.nl
#
# Runs the jobs of 10_split_design.R: draws each development sample, standardises
# it, fits every method and validates each fit on the rest of the pool
# (internal) and on the held-out unit (external). Samples of a block run in
# parallel; each block is saved as soon as it finishes and skipped on a rerun.
# Outputs: emp/results/raw[_demo]/block_<id>.rds, emp/results/raw[_demo].rds
# ==============================================================================

if (!exists("CFG")) source(file.path("emp", "00_config.R"))
source(file.path(CFG$root, "emp", "03_methods.R"))

jobs <- read_rds(file.path(CFG$dir_results, "jobs.rds"))
dir_raw <- file.path(CFG$dir_results, if (CFG$demo) "raw_demo" else "raw")
dir.create(dir_raw, showWarnings = FALSE, recursive = TRUE)
t_star <- 0.999 * CFG$horizon_years

# ---- Data per data set, with the permuted copy for the negative control -------
data_for <- function(name, control) {
  d <- read_rds(file.path(CFG$dir_derived, paste0(name, ".rds")))
  if (control) {
    perm <- withr::with_seed(CFG$seed, sample.int(nrow(d)))
    out <- if ("time" %in% names(d)) c("time", "status") else "outcome"
    d[out] <- d[perm, out]
  }
  d
}
outcome_of <- function(d) {
  if ("time" %in% names(d)) survival::Surv(d$time, d$status) else d$outcome
}

# ---- Validation ---------------------------------------------------------------
validate <- function(cf, Xv, yv, family) {
  lp <- .lp(Xv, cf)
  if (family == "surv") {
    st <- predict_surv(Xv, cf, t_star)[, 1]
    val_surv(yv, lp, t_star, st) |> mutate(sd_lp = stats::sd(lp))
  } else {
    val_binary(yv, .eta(Xv, cf), ici = FALSE) |> mutate(sd_lp = stats::sd(lp))
  }
}

# ---- One development sample ---------------------------------------------------
run_job <- function(job, d) {
  set.seed(job$seed)
  pool <- which(d$split_unit != job$unit)
  dev <- sort(sample(pool, job$n_dev))
  xs <- grep("^x_", names(d), value = TRUE)
  X <- as.matrix(d[dev, xs])
  ctr <- colMeans(X)
  sdv <- apply(X, 2, stats::sd)
  alias <- integer(0)
  keep <- sdv > 0                 # constant columns are dropped (coef 0)
  # exactly aliased columns (an exact linear combination of the others and the
  # intercept in this sample, e.g. two rare binary items present in the same
  # patients) are dropped too: their ML and Firth information is singular.
  # Pivoted QR keeps the earlier column of an aliased set.
  if (any(keep)) {
    Xc <- sweep(X[, keep, drop = FALSE], 2, ctr[keep]) / rep(sdv[keep], each = nrow(X))
    qx <- qr(Xc, tol = 1e-7)
    alias <- which(keep)[qx$pivot[-seq_len(qx$rank)]]
    keep[alias] <- FALSE
  }
  stdz <- function(M) sweep(sweep(M[, keep, drop = FALSE], 2, ctr[keep]), 2, sdv[keep], "/")
  Xd <- stdz(X)
  y <- outcome_of(d[dev, ])
  sets <- list(internal = setdiff(pool, dev), external = which(d$split_unit == job$unit))
  vals <- purrr::map(sets, \(i) list(X = stdz(as.matrix(d[i, xs])), y = outcome_of(d[i, ])))
  fits <- fit_methods(Xd, y, job$family)
  n_ev <- if (job$family == "surv") sum(y[, "status"]) else sum(y)
  purrr::imap_dfr(fits, function(f, id) {
    cf <- f$coef
    # non-finite coefficients or a failed
    # validation give a failure row, not a halted job
    if (!inherits(cf, "error") && !all(is.finite(cf))) {
      cf <- simpleError("non-finite coefficients")
    }
    res <- if (inherits(cf, "error")) cf else tryCatch(
      purrr::imap_dfr(vals, \(v, nm) validate(cf, v$X, v$y, job$family) |>
                        mutate(validation = nm, .before = 1)),
      error = function(e) e)
    if (inherits(res, "error")) {
      return(tibble(method = id, validation = names(sets),
                    status = paste("error:", stringr::str_squish(conditionMessage(res)))))
    }
    res |>
      mutate(method = id, .before = 1) |>
      mutate(status = if (isTRUE(attr(cf, "fallback"))) "fallback" else "ok",
             shrinkage = attr(cf, "shrinkage") %||% NA_real_,
             df_e = attr(cf, "df") %||% NA_real_,
             tau = attr(cf, "tau") %||% NA_real_, sec = f$sec)
  }) |>
    mutate(job = !!job$job, sub = !!job$sub, n_events_dev = n_ev,
           n_dropped = sum(!keep), n_aliased = length(alias), .before = 1)
}

# ---- Run per block ------------------------------------------------------------
future::plan(future::multicore, workers = CFG$n_workers)
blocks <- jobs |> distinct(block, dataset, family, unit, epv, n_dev, control)
for (b in seq_len(nrow(blocks))) {
  bl <- blocks[b, ]
  f_out <- file.path(dir_raw, sprintf("block_%03d.rds", bl$block))
  if (file.exists(f_out)) next
  t0 <- Sys.time()
  d <- data_for(bl$dataset, bl$control)
  jb <- jobs |> filter(block == bl$block)
  res <- furrr::future_map(seq_len(nrow(jb)), \(k) run_job(jb[k, ], d),
                           .options = furrr::furrr_options(seed = NULL))
  write_rds(bind_rows(res) |> mutate(block = bl$block, .before = 1), f_out)
  message(sprintf("[11] block %d/%d (%s, %s, EPV %d%s) %d samples in %.1f min",
                  b, nrow(blocks), bl$dataset, bl$unit, bl$epv,
                  if (bl$control) ", control" else "", nrow(jb),
                  as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
future::plan(future::sequential)

raw <- map(list.files(dir_raw, "^block_\\d+\\.rds$", full.names = TRUE), read_rds) |>
  bind_rows() |>
  left_join(blocks, by = "block")
write_rds(raw, file.path(CFG$dir_results, paste0(if (CFG$demo) "raw_demo" else "raw", ".rds")))
message("[11] done")
