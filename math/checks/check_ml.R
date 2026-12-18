#!/usr/bin/env Rscript
#
# check_ml.R
#
# Willem M. (Wim) Otte, w.m.otte@umcutrecht.nl
#
# Propositions P1 and P4 for the maximum-likelihood learner: epiplexity grows as
# (p/2) log n, the paired learning-curve estimator recovers df = p, the naive
# S-slope overstates it by (r - 1) / log(r), and the resulting shrinkage factor
# is compared with the oracle calibration slope and with Steyerberg's heuristic.
# Outputs: math/checks/results/check_ml.tsv
# ==============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(furrr)
})
pkgload::load_all(quiet = TRUE)
future::plan(future::multicore, workers = max(1L, parallel::detectCores() - 2L))
dir.create("math/checks/results", showWarnings = FALSE, recursive = TRUE)

n_rep <- as.integer(Sys.getenv("N_REP", "200"))
p <- 10L
beta <- rep(0.35, p)
val <- withr::with_seed(99L, sim_logistic(1e5, beta, prev = 0.2))

one_rep <- function(rep, n) {
  set.seed(20261109L + rep)
  d <- sim_logistic(n, beta, prev = 0.2)
  d$X <- d$X  # predictors are already on unit scale
  pm <- preq_code(d$X, d$y, learner_logistic(0), K = 20L, seed = rep)
  p0 <- preq_code(d$X, d$y, learner_null(), K = 20L, seed = rep)
  df <- epi_df(pm, p0)
  chi2 <- lr_chisq(d$X, d$y, pm$coef)
  orc <- oracle_calibration(val$X, val$risk, pm$coef)
  tibble(n = n, rep = rep, events = sum(d$y), S = pm$S - p0$S,
         df_lc = df["df_lc"], df_naive = df["df_naive"],
         df_naive_corr = df["df_naive_corrected"], chi2 = chi2,
         s_oracle = orc["slope"], d_oracle = chi2 * (1 - orc["slope"]),
         s_heur = shrink_factor(chi2, p), s_lc = shrink_factor(chi2, df["df_lc"]),
         s_nc = shrink_factor(chi2, df["df_naive_corrected"]))
}

res <- expand_grid(n = c(400L, 800L, 1600L, 3200L), rep = seq_len(n_rep)) |>
  future_pmap(one_rep, .options = furrr_options(seed = TRUE)) |>
  bind_rows()
write_tsv(res, "math/checks/results/check_ml.tsv")

res |>
  group_by(n) |>
  summarise(epv = mean(events) / p,
            across(c(S, df_lc, df_naive, df_naive_corr, d_oracle),
                   list(m = mean, se = \(x) sd(x) / sqrt(n())), .names = "{.col}_{.fn}"),
            across(c(s_oracle, s_heur, s_lc, s_nc), mean),
            rmse_heur = sqrt(mean((s_heur - s_oracle)^2)),
            rmse_lc = sqrt(mean((s_lc - s_oracle)^2)),
            rmse_nc = sqrt(mean((s_nc - s_oracle)^2))) |>
  mutate(across(where(is.numeric), \(x) round(x, 3))) |>
  pivot_longer(-n) |> pivot_wider(names_from = n) |>
  print(n = 40)
