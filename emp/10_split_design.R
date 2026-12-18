#!/usr/bin/env Rscript
#
# 10_split_design.R
#
# Willem M. (Wim) Otte, w.m.otte@umcutrecht.nl
#
# Builds the job table of the split design in the empirical protocol: per data set the
# eligible held-out units (>= 100 events and >= 100 non-events), the feasible
# EPV levels (development sample at most half the pool), the sample size, and
# one row per development sample with its seed. Adds the negative-control
# (permuted-outcome) block per data set. Infeasible combinations are listed.
# Outputs: emp/results/jobs.rds, emp/results/design.tsv
# ==============================================================================

if (!exists("CFG")) source(file.path("emp", "00_config.R"))

load_derived <- function(name) read_rds(file.path(CFG$dir_derived, paste0(name, ".rds")))

# events and the rate of the smaller outcome class (binary) or of events (Cox)
class_counts <- function(d) {
  if ("time" %in% names(d)) {
    tibble(n = nrow(d), events = sum(d$status), nonevents = nrow(d) - sum(d$status),
           rate = sum(d$status) / nrow(d))
  } else {
    e <- sum(d$outcome)
    tibble(n = nrow(d), events = e, nonevents = nrow(d) - e,
           rate = min(e, nrow(d) - e) / nrow(d))
  }
}

design <- map_dfr(CFG$datasets, function(name) {
  d <- load_derived(name)
  df <- length(grep("^x_", names(d)))
  units <- d |> group_by(split_unit) |> group_modify(\(g, k) class_counts(g)) |> ungroup()
  eligible <- units |> filter(events >= CFG$min_unit_events, nonevents >= CFG$min_unit_events)
  map_dfr(eligible$split_unit, function(u) {
    pool <- class_counts(filter(d, split_unit != u))
    tibble(dataset = name, family = if ("time" %in% names(d)) "surv" else "binary",
           df = df, unit = u, epv = CFG$epv_levels, pool_n = pool$n,
           pool_rate = pool$rate) |>
      mutate(n_dev = ceiling(epv * df / pool_rate),
             feasible = n_dev <= CFG$max_pool_share * pool_n)
  }) |>
    mutate(control = FALSE) |>
    # negative control: first eligible unit, EPV 10 or the highest feasible level
    (\(x) bind_rows(x, x |> filter(feasible, unit == first(unit)) |>
                      filter(epv == max(epv[epv <= 10])) |>
                      mutate(control = TRUE)))()
})
write_tsv(design, file.path(CFG$dir_results, "design.tsv"))

jobs <- design |>
  filter(feasible) |>
  mutate(block = row_number()) |>
  tidyr::uncount(CFG$n_subsamples, .id = "sub") |>
  mutate(job = row_number(), seed = CFG$seed + job)
write_rds(jobs, file.path(CFG$dir_results, "jobs.rds"))

message(sprintf("[10] %d data sets, %d blocks (%d infeasible), %d jobs",
                n_distinct(design$dataset), sum(design$feasible),
                sum(!design$feasible), nrow(jobs)))
print(design |> filter(!feasible) |> select(dataset, unit, epv, n_dev, pool_n))
print(design |> filter(feasible) |> count(dataset, control, name = "blocks"))
