#!/usr/bin/env Rscript
#
# 01_scenarios.R
#
# Willem M. (Wim) Otte, w.m.otte@umcutrecht.nl
#
# Builds the Part A scenario table of the simulation protocol: the 48 core cells, the
# satellites S1-S5 and S7, the controls C1-C3, and the four pilot cells. S6 is
# not a scenario of its own: it is a second validation set for the core cells
# with p = 10 and equal effects. The truth of every scenario (slopes,
# intercept) is computed here once, from a fixed reference sample.
# Outputs: sim/results/scenarios_A.rds, sim/results/scenarios_A.tsv
# ==============================================================================

if (!exists("CFG")) source(file.path("sim", "00_config.R"))

# ---- Grid ---------------------------------------------------------------------
core <- expand_grid(p = c(5L, 10L, 20L, 50L), epv = c(3, 5, 10, 20),
                    pattern = c("equal", "decaying", "sparse")) |>
  mutate(group = "core")

sat_base <- expand_grid(p = 10L, epv = c(5, 10), pattern = "equal")
satellites <- bind_rows(
  sat_base |> mutate(group = "S1", prev = 0.05),
  sat_base |> mutate(group = "S2", prev = 0.5),
  sat_base |> mutate(group = "S3", c_target = 0.7),
  sat_base |> mutate(group = "S4", misspec = TRUE),
  expand_grid(p = 20L, epv = c(5, 10), pattern = "sparse") |>
    mutate(group = "S5", selection = TRUE),
  expand_grid(p = 10L, epv = c(5, 10), pattern = "equal",
              cens = c(0.3, 0.6)) |>
    mutate(group = "S7", family = "surv"))

controls <- tribble(
  ~group, ~p,  ~epv, ~pattern,  ~n_fixed,
  "C1",   10L, NA,   "null",    250L,
  "C2",   20L, 5,    "noise",   NA,
  "C3",   10L, 50,   "equal",   NA)

pilot <- tribble(
  ~p,  ~epv, ~pattern,   ~pilot_id,
  10L, 5,    "equal",    1L,
  10L, 20,   "equal",    2L,
  20L, 5,    "sparse",   3L,
  50L, 10,   "decaying", 4L)

scen <- bind_rows(core, satellites, controls) |>
  mutate(family = coalesce(family, "binary"),
         prev = coalesce(prev, 0.2),
         c_target = coalesce(c_target, 0.8),
         misspec = coalesce(misspec, FALSE),
         selection = coalesce(selection, FALSE),
         cens = coalesce(cens, 0),
         rho = 0.3,
         # expected events = EPV * p; events per patient = prevalence or the
         # uncensored fraction
         n_dev = case_when(!is.na(n_fixed) ~ n_fixed,
                           family == "surv" ~ as.integer(ceiling(epv * p / (1 - cens))),
                           TRUE ~ as.integer(ceiling(epv * p / prev))),
         shift_val = group == "core" & p == 10L & pattern == "equal",
         n_sim = if_else(group == "core", CFG$n_sim_core, CFG$n_sim_sat)) |>
  left_join(pilot, by = c("p", "epv", "pattern")) |>
  mutate(pilot_id = if_else(group == "core", pilot_id, NA_integer_),
         scenario_id = row_number()) |>
  select(scenario_id, group, family, p, epv, pattern, prev, c_target, rho,
         misspec, selection, cens, n_dev, shift_val, n_sim, pilot_id)

# ---- Truth --------------------------------------------------------------------
# S4: quadratic and interaction terms that no fitted model contains
f_misspec <- function(X) 0.5 * (X[, 1]^2 - 1) + 0.5 * X[, 1] * X[, 2]

truth_of <- function(family, p, pattern, prev, c_target, rho, misspec) {
  if (family == "surv") {
    # equal slopes scaled so that SD(true lp) = 1 under AR(1) correlation
    R <- rho^abs(outer(seq_len(p), seq_len(p), "-"))
    k <- 1 / sqrt(sum(R))
    return(list(beta = rep(k, p), alpha = NA_real_, f_extra = NULL))
  }
  fx <- if (misspec) f_misspec else NULL
  tr <- dgm_logistic(p, pattern, prev = prev, c_target = c_target, rho = rho,
                     f_extra = fx)
  c(tr, list(f_extra = fx))
}

message("[01] computing the truth of ", nrow(scen), " scenarios")
scen <- scen |>
  mutate(truth = pmap(list(family, p, pattern, prev, c_target, rho, misspec),
                      truth_of))

write_rds(scen, file.path(CFG$dir_results, "scenarios_A.rds"))
scen |>
  mutate(beta = map_chr(truth, \(t) paste(signif(t$beta, 4), collapse = " ")),
         alpha = map_dbl(truth, "alpha")) |>
  select(-truth) |>
  write_tsv(file.path(CFG$dir_results, "scenarios_A.tsv"))
message(sprintf("[01] %d scenarios (%d core, %d pilot)", nrow(scen),
                sum(scen$group == "core"), sum(!is.na(scen$pilot_id))))
