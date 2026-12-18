#!/usr/bin/env Rscript
#
# check_props.R
#
# Willem M. (Wim) Otte, w.m.otte@umcutrecht.nl
#
# Numerical checks of propositions P3 (residual shrinkage after ridge), P5
# (prequential tuning on the precision versus the mean scale) and P6 (search
# degrees of freedom of a selecting learner), in a large-sample regime where
# the local quadratic approximation should hold.
# Outputs: math/checks/results/check_P3.tsv, check_P5.tsv, check_P6.tsv
# ==============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(furrr)
})
pkgload::load_all(quiet = TRUE)
future::plan(future::multicore, workers = max(1L, parallel::detectCores() - 2L))
dir.create("math/checks/results", showWarnings = FALSE, recursive = TRUE)
n_rep <- as.integer(Sys.getenv("N_REP", "100"))
opts <- furrr_options(seed = TRUE)

# ---- Local geometry at the truth --------------------------------------------
# Per-observation Fisher information of the slopes, profiled over the intercept
# (Schur complement), from a large validation sample.
profile_info <- function(X, alpha, beta) {
  w <- plogis(alpha + drop(X %*% beta)); w <- w * (1 - w)
  Z <- cbind(1, X); J <- crossprod(Z, Z * w) / nrow(X)
  J[-1, -1] - J[-1, 1, drop = FALSE] %*% J[1, -1, drop = FALSE] / J[1, 1]
}

# ---- P3: mean-scale ridge -----------------------------------------------------
p <- 10L; beta3 <- c(0.8, 0.6, 0.4, 0.3, 0.2, 0.1, 0, 0, 0, 0)
val3 <- withr::with_seed(99L, sim_logistic(1e5, beta3, prev = 0.3))
Js <- profile_info(val3$X, val3$alpha, beta3)
eg <- eigen(Js, symmetric = TRUE)
theory_P3 <- function(lambda, n) {
  s <- eg$values / (eg$values + lambda)
  a <- n * eg$values * drop(crossprod(eg$vectors, beta3))^2
  c(df_theory = sum(s^2), s_star_theory = sum(a * s) / sum(s^2 * (a + 1)))
}
p3_rep <- function(rep, lambda, n) {
  set.seed(1e5 + rep)
  d <- sim_logistic(n, beta3, prev = 0.3)
  lr <- learner_ridge_mean(lambda)
  pm <- preq_code(d$X, d$y, lr, K = 20L, seed = rep)
  p0 <- preq_code(d$X, d$y, learner_null(), K = 20L, seed = rep)
  df <- epi_df(pm, p0)
  chi2 <- lr_chisq(d$X, d$y, pm$coef)
  orc <- oracle_calibration(val3$X, val3$risk, pm$coef)
  tibble(lambda = lambda, n = n, rep = rep, df_lc = df["df_lc"],
         df_nc = df["df_naive_corrected"], s_oracle = orc["slope"],
         s_E = shrink_factor(chi2, df["df_lc"]))
}
p3 <- expand_grid(rep = seq_len(n_rep), lambda = c(0, 0.01, 0.05), n = 4000L) |>
  future_pmap(p3_rep, .options = opts) |> bind_rows()
write_tsv(p3, "math/checks/results/check_P3.tsv")
message("== P3: mean-scale ridge, n = 4000 ==")
p3 |> group_by(lambda, n) |>
  summarise(across(c(df_lc, df_nc, s_oracle, s_E), mean),
            se_df = sd(df_lc) / sqrt(n()), .groups = "drop") |>
  mutate(th = map2(lambda, n, theory_P3)) |> unnest_wider(th) |>
  mutate(across(where(is.numeric), \(x) round(x, 3))) |> print()

# ---- P5: prequential tuning, precision versus mean scale ---------------------
grid_tau <- c(0.5, 1, 2, 4, 8, 16, 32, 64)
grid_lam <- grid_tau / 500       # same penalty at m = 500 on both scales
p5_rep <- function(rep, n = 500L) {
  set.seed(2e5 + rep)
  d <- sim_logistic(n, beta3, prev = 0.3)
  Lp <- function(lr) preq_code(d$X, d$y, lr, K = 10L, seed = rep)$L_preq
  L_tau <- map_dbl(grid_tau, \(t) Lp(learner_logistic(t)))
  L_lam <- map_dbl(grid_lam, \(l) Lp(learner_ridge_mean(l)))
  tau_hat <- grid_tau[which.min(L_tau)]; lam_hat <- grid_lam[which.min(L_lam)]
  # oracle: penalty (on the fitted n) with the lowest true excess risk
  exc <- map_dbl(grid_tau, \(t) oracle_calibration(val3$X, val3$risk,
                   learner_logistic(t)(d$X, d$y))["excess"])
  slope_of <- function(cf) oracle_calibration(val3$X, val3$risk, cf)["slope"]
  tibble(rep = rep, tau_precision = tau_hat, tau_mean = lam_hat * n,
         tau_oracle = grid_tau[which.min(exc)],
         slope_precision = slope_of(learner_logistic(tau_hat)(d$X, d$y)),
         slope_mean = slope_of(learner_ridge_mean(lam_hat)(d$X, d$y)),
         slope_oracle = slope_of(learner_logistic(grid_tau[which.min(exc)])(d$X, d$y)))
}
p5 <- future_map(seq_len(n_rep), p5_rep, .options = opts) |> bind_rows()
write_tsv(p5, "math/checks/results/check_P5.tsv")
message("== P5: prequential tuning, n = 500 (penalty in prior-precision units) ==")
p5 |> summarise(across(-rep, list(median = median, mean = mean))) |>
  pivot_longer(everything()) |> mutate(value = round(value, 3)) |> print(n = 20)

# ---- P6: screening k = 4 of 20 candidates -------------------------------------
beta6 <- c(0.5, 0.4, 0.3, 0.2, rep(0.1, 4), rep(0, 12))
val6 <- withr::with_seed(98L, sim_logistic(1e5, beta6, prev = 0.3))
p6_rep <- function(rep, n) {
  set.seed(3e5 + rep)
  d <- sim_logistic(n, beta6, prev = 0.3)
  ls <- learner_screen(4L)
  pm <- preq_code(d$X, d$y, ls, K = 20L, seed = rep)
  p0 <- preq_code(d$X, d$y, learner_null(), K = 20L, seed = rep)
  df <- epi_df(pm, p0)
  chi2 <- lr_chisq(d$X, d$y, pm$coef)
  orc <- oracle_calibration(val6$X, val6$risk, pm$coef)
  tibble(n = n, rep = rep, chi2 = chi2, df_lc = df["df_lc"],
         df_nc = df["df_naive_corrected"],
         d_oracle = chi2 * (1 - orc["slope"]), s_oracle = orc["slope"],
         s_heur_k = shrink_factor(chi2, 4), s_heur_cand = shrink_factor(chi2, 20),
         s_E_lc = shrink_factor(chi2, df["df_lc"]),
         s_E_nc = shrink_factor(chi2, df["df_naive_corrected"]),
         s_boot = boot_shrinkage(d$X, d$y, ls, B = 100L, seed = rep))
}
p6 <- expand_grid(rep = seq_len(n_rep), n = c(500L, 2000L)) |>
  future_pmap(p6_rep, .options = opts) |> bind_rows()
write_tsv(p6, "math/checks/results/check_P6.tsv")
message("== P6: screening learner (k = 4 of 20) ==")
p6 |> group_by(n) |>
  summarise(across(c(df_lc, df_nc, d_oracle, s_oracle, s_heur_k, s_heur_cand,
                     s_E_lc, s_E_nc, s_boot), mean),
            across(c(s_heur_k, s_heur_cand, s_E_lc, s_E_nc, s_boot),
                   \(x) sqrt(mean((x - s_oracle)^2)), .names = "rmse_{.col}")) |>
  mutate(across(where(is.numeric), \(x) round(x, 3))) |>
  pivot_longer(-n) |> pivot_wider(names_from = n) |> print(n = 30)
