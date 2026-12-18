#!/usr/bin/env Rscript
#
# results_figures.R
#
# Willem M. (Wim) Otte, w.m.otte@umcutrecht.nl
#
# Figures and table numbers for the Results section of the manuscript, built only
# from the stored results of the two simulation studies and the empirical
# study (no model is refitted). Figure 2: calibration slopes in the core of the
# first simulation study. Figure 3: paired differences in excess log-loss of
# E_ridge (protocol E1 ridge) against the primary comparators. Figure 4: excess log-loss by
# sample size in the second simulation study. Figure 5: external calibration
# slopes per held-out unit in the empirical study. The numbers quoted in the
# text and tables are written next to the figures as TSV files. Two summaries
# were added after the results were seen and are labelled post hoc in the text:
# the median paired difference in |b - 1| in the first simulation study, with
# a bootstrap standard error, and the median calibration slope per method in
# the second simulation study.
# Run from the repository root: Rscript --no-init-file ms/scripts/results_figures.R
# Outputs: ms/figures/fig2_slopes_simA.{png,pdf}, fig3_paired_simA.{png,pdf},
#          fig4_simB_by_n.{png,pdf}, fig5_emp_external.{png,pdf},
#          ms/figures/tab_*.tsv
# ==============================================================================

suppressPackageStartupMessages(library(tidyverse))
source(file.path("R", "plot_theme.R"))

dir_sim <- file.path("sim", "results")
dir_emp <- file.path("emp", "results")
dir_fig <- file.path("ms", "figures")

# The two-MCSE rule of the protocols (sim/00_config.R, emp/00_config.R)
verdict <- function(diff, mcse) {
  case_when(is.na(diff) | is.na(mcse) ~ NA_character_,
            abs(diff) <= 2 * mcse ~ "no difference",
            diff < 0 ~ "E1 better",
            TRUE ~ "E1 worse")
}

# Display labels use the manuscript names: E[x] is drawn as E with subscript x
# (protocol E1 ridge = E[ridge], E1 lasso = E[LASSO], E3 = evidence ridge,
# E5 = E[block]). pm() turns a label into a plotmath string for parse().
pm <- function(x) {
  x <- paste0('"', str_replace_all(x, "E\\[(\\w+)\\]", '"*E[\\1]*"'), '"')
  str_remove_all(x, '^""\\*|\\*""$')
}
pm_labels <- \(x) parse(text = pm(x))

# Display labels and families for the methods of the first simulation study
# and the empirical study (codes as in sim/02_methods.R and emp/03_methods.R)
lab_A <- tribble(
  ~method, ~label,                        ~family,
  "M01",   "Maximum likelihood",          "ML",
  "M02",   "Firth",                       "ML",
  "M04",   "Heuristic shrinkage",         "Heuristic",
  "M05",   "Bootstrap shrinkage",         "Bootstrap",
  "M06",   "Ridge, CV",                   "Ridge",
  "M07",   "Ridge, AIC",                  "Ridge",
  "M08",   "Evidence ridge",              "Ridge",
  "M09",   "LASSO, CV",                   "Lasso",
  "M11",   "Elastic net, CV",             "Elastic net",
  "M13",   "E[LASSO]",                    "Epiplexity",
  "M14",   "E[ridge], per-patient scale", "Epiplexity (variant)",
  "M12",   "E[ridge]",                    "Epiplexity")

# ---- First simulation study: core scenarios -----------------------------------
sA <- read_tsv(file.path(dir_sim, "summary_A.tsv"), show_col_types = FALSE)
pA <- read_tsv(file.path(dir_sim, "paired_A.tsv"), show_col_types = FALSE)
scA <- read_tsv(file.path(dir_sim, "scenarios_A.tsv"), show_col_types = FALSE) |>
  select(scenario_id, group, p, epv, pattern)
core <- sA |> filter(group == "core", validation == "main") |>
  select(scenario_id, p, epv, pattern, method, measure, estimate, mcse)

# Table: per method and EPV, the range of median slopes over the 12 scenarios,
# the mean share of slopes in 0.9-1.1 and the mean excess log-loss (1e-3 nats)
tab_core <- core |>
  filter(measure %in% c("slope_median", "slope_in_0.9_1.1", "excess_mean")) |>
  group_by(method, epv, measure) |>
  summarise(lo = min(estimate), hi = max(estimate), mean = mean(estimate),
            .groups = "drop") |>
  inner_join(lab_A, by = "method")
write_tsv(tab_core, file.path(dir_fig, "tab_simA_core.tsv"))

# Table: paired verdicts of E_ridge per comparator, measure and EPV
tab_paired <- pA |>
  inner_join(scA, by = "scenario_id") |>
  filter(group == "core") |>
  count(measure, comparator, epv, verdict) |>
  pivot_wider(names_from = verdict, values_from = n, values_fill = 0)
write_tsv(tab_paired, file.path(dir_fig, "tab_simA_paired.tsv"))

# Post hoc: median paired difference in |b - 1| (E_ridge minus comparator)
# per core scenario, judged by twice a bootstrap standard error of the median
# (200 resamples). The mean is driven by a few near-flat fits with huge slopes.
set.seed(20261115L)
rawA <- read_rds(file.path(dir_sim, "raw_A.rds")) |>
  filter(validation == "main") |>
  inner_join(scA, by = "scenario_id") |>
  filter(group == "core") |>
  mutate(absdev = abs(slope - 1)) |>
  select(scenario_id, epv, rep, method, absdev) |>
  pivot_wider(names_from = method, values_from = absdev)
boot_se_median <- function(x, B = 200) {
  x <- x[!is.na(x)]
  sd(map_dbl(seq_len(B), \(b) median(sample(x, replace = TRUE))))
}
tab_median <- map_dfr(c("M01", "M02", "M03", "M04", "M05", "M06", "M07", "M08",
                        "M09", "M11", "M13", "M14"), function(cmp) {
  rawA |>
    group_by(scenario_id, epv) |>
    summarise(d = list(M12 - .data[[cmp]]), .groups = "drop") |>
    mutate(diff_median = map_dbl(d, \(x) median(x, na.rm = TRUE)),
           se = map_dbl(d, boot_se_median),
           verdict = verdict(diff_median, se),
           comparator = cmp) |>
    select(-d)
})
write_tsv(tab_median |> count(comparator, verdict) |>
            pivot_wider(names_from = verdict, values_from = n, values_fill = 0),
          file.path(dir_fig, "tab_simA_paired_median.tsv"))

# ---- Figure 2: calibration slopes, core design ---------------------------------
f2 <- core |>
  filter(measure == "slope_median") |>
  inner_join(lab_A, by = "method") |>
  group_by(label, family, epv) |>
  summarise(med = median(estimate), lo = min(estimate), hi = max(estimate),
            .groups = "drop") |>
  mutate(label = factor(label, levels = rev(lab_A$label)),
         epv = factor(paste("EPV", epv), levels = paste("EPV", c(3, 5, 10, 20))))
p2 <- ggplot(f2, aes(x = med, y = label, colour = family)) +
  geom_vline(xintercept = 1, colour = "gray50", linetype = 2) +
  geom_linerange(aes(xmin = lo, xmax = hi), linewidth = 0.8) +
  geom_point(size = 2) +
  geom_point(shape = 21, colour = "gray40", stroke = 0.3, size = 2) +
  scale_colour_manual(values = method_colours) +
  scale_x_continuous(breaks = number_ticks(4)) +
  scale_y_discrete(labels = pm_labels) +
  facet_wrap(~epv, nrow = 1) +
  labs(x = "Median calibration slope per scenario (median and range over 12 scenarios)",
       y = NULL, colour = NULL) +
  theme_epi() +
  theme(legend.position = "none")
save_fig(p2, "fig2_slopes_simA", width = 8, height = 4.2, dir = dir_fig)

# ---- Figure 3: paired differences in excess log-loss ---------------------------
comp3 <- c("M02", "M04", "M05", "M06", "M07", "M08")
f3 <- pA |>
  inner_join(scA, by = "scenario_id") |>
  filter(group == "core", measure == "excess", comparator %in% comp3) |>
  left_join(lab_A |> select(comparator = method, label), by = "comparator") |>
  mutate(label = factor(pm(paste("E[ridge] minus", label)),
                        levels = pm(paste("E[ridge] minus", lab_A$label[match(comp3, lab_A$method)]))),
         epv = factor(epv), p = factor(p),
         across(c(diff_mean, mcse), \(x) 1000 * x))
p3 <- ggplot(f3, aes(x = epv, y = diff_mean, colour = p,
                    group = interaction(p, pattern))) +
  geom_hline(yintercept = 0, colour = "gray50", linetype = 2) +
  geom_linerange(aes(ymin = diff_mean - 2 * mcse, ymax = diff_mean + 2 * mcse),
                 position = position_dodge(width = 0.7)) +
  geom_point(aes(shape = pattern), size = 1.6,
             position = position_dodge(width = 0.7)) +
  scale_colour_manual(values = unname(bc_palette[c("orange", "skyblue", "green", "vermillion")]),
                      name = "Candidate predictors") +
  scale_shape_manual(values = c(decaying = 17, equal = 16, sparse = 15),
                     labels = c(decaying = "decreasing", equal = "equal",
                                sparse = "sparse"),
                     name = "Effects") +
  scale_y_continuous(breaks = number_ticks(4)) +
  facet_wrap(~label, scales = "free_y", nrow = 2, labeller = label_parsed) +
  labs(x = "Events per candidate predictor",
       y = "Difference in excess log-loss (nats per 1000 patients, \u00B12 MCSE)") +
  theme_epi()
save_fig(p3, "fig3_paired_simA", width = 8, height = 5.2, dir = dir_fig)

# ---- Second simulation study ------------------------------------------------------
sB <- read_tsv(file.path(dir_sim, "summary_B.tsv"), show_col_types = FALSE)
lab_B <- tribble(
  ~method, ~label,                            ~colour,                   ~lty,
  "B00",   "Oracle blocks, E[ridge]",         bc_palette[["grey"]],      "dotted",
  "B04",   "Group LASSO, CV",                 bc_palette[["skyblue"]],   "dotted",
  "B01",   "LASSO, CV",                       bc_palette[["green"]],     "solid",
  "B03",   "Elastic net, CV",                 bc_palette[["green"]],     "dashed",
  "B02",   "Ridge, CV",                       bc_palette[["blue"]],      "solid",
  "B05",   "Principal components",            bc_palette[["purple"]],    "solid",
  "B06",   "E[ridge], all candidates",        bc_palette[["vermillion"]], "dashed",
  "B07",   "E[block], block selection",       bc_palette[["orange"]],    "solid")
f4 <- sB |>
  filter(group == "core") |>
  inner_join(lab_B, by = "method", suffix = c("_raw", "")) |>
  mutate(label = factor(label, levels = lab_B$label),
         excess = 1000 * excess, excess_mcse = 1000 * excess_mcse,
         signal = factor(if_else(signal == "sparse", "Sparse signal", "Spread signal")),
         p = factor(paste(p, "candidates"), levels = paste(c(1000, 5000), "candidates")))
p4 <- ggplot(f4, aes(x = n, y = excess, colour = label, linetype = label)) +
  geom_line(linewidth = 0.7) +
  geom_point(size = 1.6) +
  scale_colour_manual(values = setNames(lab_B$colour, lab_B$label), labels = pm_labels) +
  scale_linetype_manual(values = setNames(lab_B$lty, lab_B$label), labels = pm_labels) +
  scale_x_continuous(breaks = c(100, 250, 500)) +
  scale_y_continuous(breaks = number_ticks(5)) +
  facet_grid(signal ~ p) +
  labs(x = "Patients in the development sample",
       y = "Excess log-loss (nats per 1000 patients)",
       colour = NULL, linetype = NULL) +
  theme_epi() +
  guides(colour = guide_legend(nrow = 2), linetype = guide_legend(nrow = 2))
save_fig(p4, "fig4_simB_by_n", width = 8, height = 5.4, dir = dir_fig)

# Post hoc: calibration slopes per method in the core scenarios. A model with
# a constant linear predictor (E_block or a lasso that selected nothing) has no slope.
rawB <- read_rds(file.path(dir_sim, "raw_B.rds"))
scB <- read_tsv(file.path(dir_sim, "scenarios_B.tsv"), show_col_types = FALSE) |>
  select(scenario_id, group, n, p, signal)
write_tsv(rawB |>
            inner_join(scB, by = "scenario_id") |>
            filter(group == "core", method %in% lab_B$method) |>
            mutate(slope = if_else(sd_lp > 0, slope, NA_real_)) |>
            group_by(n, p, signal, method) |>
            summarise(slope_median = median(slope, na.rm = TRUE),
                      in_band = 100 * mean(abs(slope - 1) <= 0.1, na.rm = TRUE),
                      no_slope = 100 * mean(is.na(slope)),
                      excess = 1000 * mean(excess), c = mean(c),
                      .groups = "drop"),
          file.path(dir_fig, "tab_simB_slopes.tsv"))

pB <- read_tsv(file.path(dir_sim, "paired_B.tsv"), show_col_types = FALSE)
write_tsv(pB |> count(group, imputation, measure, comparator, verdict) |>
            pivot_wider(names_from = verdict, values_from = n, values_fill = 0),
          file.path(dir_fig, "tab_simB_paired.tsv"))

# ---- Empirical study ----------------------------------------------------------------
sE <- read_tsv(file.path(dir_emp, "summary.tsv"), show_col_types = FALSE) |>
  filter(!control)
data_lab <- c(gusto = "GUSTO-I", ist = "IST", uci_heart = "UCI Heart",
              rotterdam_gbsg = "Rotterdam and GBSG", nwtco = "NWTS",
              trialbench = "TrialBench")
comp5 <- c("M01", "M05", "M06", "M08", "M09", "M12")
# EPV 10, or EPV 5 for UCI Heart, where only EPV 5 was feasible
f5 <- sE |>
  filter(method %in% comp5, epv == if_else(dataset == "uci_heart", 5, 10)) |>
  inner_join(lab_A, by = "method", suffix = c("_raw", "")) |>
  mutate(label = factor(label, levels = rev(lab_A$label)),
         dataset = factor(data_lab[dataset], levels = data_lab))
f5_int <- f5 |>
  filter(validation == "internal") |>
  group_by(dataset, label, family) |>
  summarise(slope = median(slope_median), .groups = "drop")
p5 <- ggplot(filter(f5, validation == "external"),
             aes(x = slope_median, y = label, colour = family)) +
  geom_vline(xintercept = 1, colour = "gray50", linetype = 2) +
  geom_point(size = 1.8, alpha = 0.8) +
  geom_point(data = f5_int, aes(x = slope), shape = 4, size = 2.4,
             colour = "black", stroke = 0.7) +
  scale_colour_manual(values = method_colours) +
  scale_x_continuous(breaks = number_ticks(4)) +
  scale_y_discrete(labels = pm_labels) +
  facet_wrap(~dataset, nrow = 2) +
  labs(x = "Median calibration slope over 100 development samples",
       y = NULL, colour = NULL) +
  theme_epi() +
  theme(legend.position = "none")
save_fig(p5, "fig5_emp_external", width = 8, height = 4.8, dir = dir_fig)

pE <- read_tsv(file.path(dir_emp, "paired.tsv"), show_col_types = FALSE)
write_tsv(pE |> count(validation, measure, comparator, verdict) |>
            pivot_wider(names_from = verdict, values_from = n, values_fill = 0),
          file.path(dir_fig, "tab_emp_paired.tsv"))
# Size of the paired loss differences (per 1000), per data set and validation
write_tsv(pE |>
            filter(measure == "loss") |>
            mutate(diff = 1000 * diff_mean) |>
            group_by(dataset, validation, comparator) |>
            summarise(lo = min(diff), hi = max(diff), .groups = "drop"),
          file.path(dir_fig, "tab_emp_loss_diff.tsv"))
message("[results_figures] done")
