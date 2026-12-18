#!/usr/bin/env Rscript
#
# 11_scenarios_B.R
#
# Willem M. (Wim) Otte, w.m.otte@umcutrecht.nl
#
# Scenario table of Part B: 12 core cells, the missing-
# data satellites BM1 (MCAR) and BM2 (MAR), the Cox satellite BS1 and the
# null control BC1. The truth (effects, intercept, censoring rate) is computed
# once per scenario on fixed reference samples. The two pilot cells are
# flagged for gate G4.
# Outputs: sim/results/scenarios_B.rds, sim/results/scenarios_B.tsv
# ==============================================================================

if (!exists("CFG")) source(file.path("sim", "00_config.R"))

core <- expand_grid(n = c(100L, 250L, 500L), p = c(1000L, 5000L),
                    signal = c("sparse", "distributed")) |>
  mutate(group = "core", family = "binary", mechanism = "none", q = 0)
miss <- expand_grid(mechanism = c("MCAR", "MAR"), q = c(0.1, 0.3, 0.5),
                    signal = c("sparse", "distributed")) |>
  mutate(group = if_else(mechanism == "MCAR", "BM1", "BM2"), n = 250L, p = 1000L,
         family = "binary")
cox <- tibble(signal = c("sparse", "distributed"), group = "BS1", n = 250L,
              p = 1000L, family = "surv", mechanism = "none", q = 0)
null <- tibble(signal = "null", group = "BC1", n = 250L, p = 1000L,
               family = "binary", mechanism = "none", q = 0)

scen <- bind_rows(core, miss, cox, null) |>
  mutate(scenario_id = row_number(),
         pilot = group == "core" & n == 250L & p == 1000L,
         imputations = map(q, \(q) if (q > 0) c("median", "lowrank") else "none"),
         n_sim = CFG$n_sim_B,
         .before = 1)

# truth per (p, signal); censoring rate for the Cox cells
truth_of <- function(p, signal, family) {
  des <- block_design(p, signal)
  tr <- dgm_blocks(des)
  tr$cens_rate <- if (family == "surv") cens_rate_blocks(des, tr$beta, cens = 0.3) else 0
  tr
}
scen <- scen |> mutate(truth = pmap(list(p, signal, family), truth_of))

write_rds(scen, file.path(CFG$dir_results, "scenarios_B.rds"))
scen |>
  mutate(imputations = map_chr(imputations, paste, collapse = "+"),
         alpha = map_dbl(truth, "alpha"),
         beta_max = map_dbl(truth, \(t) max(t$beta)),
         n_true = map_int(truth, \(t) sum(t$beta != 0))) |>
  select(-truth) |>
  write_tsv(file.path(CFG$dir_results, "scenarios_B.tsv"))
message(sprintf("[11] %d Part B scenarios (%d pilot)", nrow(scen), sum(scen$pilot)))
