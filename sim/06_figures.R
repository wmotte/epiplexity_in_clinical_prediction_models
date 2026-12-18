#!/usr/bin/env Rscript
#
# 06_figures.R
#
# Willem M. (Wim) Otte, w.m.otte@umcutrecht.nl
#
# Figures for Part A. In the pilot: the distribution of the calibration slope
# per method in the four pilot cells, and the E2 degrees of freedom against the
# oracle df (gate G1). Full-design figures are added after the freeze.
# Outputs: sim/results/figures/figS_pilot_slope.{png,pdf},
#          sim/results/figures/figS_pilot_df.{png,pdf}
# ==============================================================================

if (!exists("CFG")) source(file.path("sim", "00_config.R"))
if (!exists("method_table")) source(file.path(CFG$root, "sim", "02_methods.R"))

suffix <- if (CFG$demo) "_demo" else ""
dir_fig <- file.path(CFG$dir_results, "figures")
raw <- read_rds(file.path(CFG$dir_results, paste0("raw_A", suffix, ".rds")))
scen <- read_rds(file.path(CFG$dir_results, "scenarios_A.rds")) |> select(-truth)

cell_label <- \(p, epv, pattern) sprintf("p = %d, EPV %g, %s", p, epv, pattern)
d <- raw |>
  filter(validation == "main", !startsWith(status, "error")) |>
  left_join(scen |> select(-family), by = "scenario_id") |>  # outcome family
  filter(!is.na(pilot_id)) |>
  left_join(method_table, by = "method") |>
  mutate(cell = fct_reorder(cell_label(p, epv, pattern), pilot_id),
         label = factor(label, levels = rev(method_table$label)))

# ---- Calibration slope per method ----------------------------------------------
s <- d |>
  group_by(cell, label, family) |>
  summarise(med = median(slope), lo = quantile(slope, 0.25),
            hi = quantile(slope, 0.75), .groups = "drop")
p1 <- ggplot(s, aes(x = med, y = label, colour = family)) +
  geom_vline(xintercept = 1, colour = "gray50", linetype = 2) +
  geom_linerange(aes(xmin = lo, xmax = hi), linewidth = 0.8) +
  geom_point(size = 2) +
  geom_point(shape = 21, colour = "gray40", stroke = 0.3, size = 2) +
  scale_colour_manual(values = method_colours) +
  scale_x_continuous(breaks = number_ticks(5)) +
  coord_cartesian(xlim = c(0.4, 1.6)) +
  facet_wrap(~cell, nrow = 1) +
  labs(x = "Calibration slope in the population (median and IQR)", y = NULL,
       colour = NULL) +
  theme_epi()
save_fig(p1, "figS_pilot_slope", width = 8, height = 4.5, dir = dir_fig)

# ---- E2 degrees of freedom against the oracle df ----------------------------------
g <- d |>
  filter(method %in% c("M15", "M17")) |>
  group_by(cell, label, family) |>
  summarise(df_E = mean(df), d_oracle = mean(d_oracle),
            se = sd(df) / sqrt(n()), .groups = "drop")
p2 <- ggplot(g, aes(x = d_oracle, y = df_E, colour = family)) +
  geom_abline(slope = 1, intercept = 0, colour = "gray50", linetype = 2) +
  geom_abline(slope = c(0.9, 1.1), intercept = 0, colour = "gray50",
              linetype = 3) +
  geom_errorbar(aes(ymin = df_E - 2 * se, ymax = df_E + 2 * se), width = 0) +
  geom_point(size = 2) +
  geom_point(shape = 21, colour = "gray40", stroke = 0.3, size = 2) +
  scale_colour_manual(values = method_colours) +
  scale_x_continuous(breaks = number_ticks(5)) +
  scale_y_continuous(breaks = number_ticks(5)) +
  facet_grid(label ~ cell, scales = "free") +
  labs(x = "Oracle df (mean)", y = "Epiplexity df (mean, ±2 MCSE)",
       colour = NULL) +
  theme_epi() +
  theme(legend.position = "none")
save_fig(p2, "figS_pilot_df", width = 8, height = 4, dir = dir_fig)
message("[06] done")
