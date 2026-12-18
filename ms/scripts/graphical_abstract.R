#!/usr/bin/env Rscript
#
# graphical_abstract.R
#
# Willem M. (Wim) Otte, w.m.otte@umcutrecht.nl
#
# Graphical abstract for the manuscript, read left to right: (A) the problem, the
# calibration slope of single small development samples, where maximum
# likelihood is nearly always too extreme and ridge tuned by CV scatters widely;
# (B) the prequential learning curve splits the code length L into epiplexity S
# and final training loss H; L, not S, then picks (C) the ridge penalty
# (E_ridge) and (D) the blocks of predictors (E_block); (E) calibration and loss
# of the main methods in the first simulation study at 3 events per candidate
# predictor. Panels B-D are computed here with epiplexr on simulated samples;
# panels A and E are read from the stored results (sim/results/raw_A.rds and
# summary_A.tsv), E summarised as in Figure 2 and Table 3. No titles: the legend carries the message. Text in the figure is
# kept to the labels that the panels cannot do without.
# Run from the repository root: Rscript --no-init-file ms/scripts/graphical_abstract.R
# Outputs: ms/figures/graphical_abstract.{png,pdf},
#          ms/figures/tab_ga_{problem,curve,tune,blocks,results}.tsv
# ==============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(patchwork)
  library(ggtext)
})
pkgload::load_all(quiet = TRUE)

dir_fig <- file.path("ms", "figures")
dir_sim <- file.path("sim", "results")
seed <- 20261128L
base <- 16

col_S <- unname(bc_palette["orange"])   # epiplexity, as in every figure
col_H <- unname(bc_palette["skyblue"])  # final training loss
col_price <- unname(bc_palette["grey"])
ink <- "gray15"
col_title <- "gray45"                   # axis titles, kept quieter than data
lab <- base / 2.85                      # label size in mm, close to base pt

# theme_epi() at poster size, with a bold panel tag for the legend
theme_ga <- function() {
  theme_epi(base_size = base) +
    theme(plot.tag = element_text(size = base + 8, face = "bold"),
          axis.text = element_text(colour = "gray25"),
          axis.title = element_text(colour = col_title),
          legend.text = element_text(size = base),
          plot.margin = margin(8, 12, 8, 12))
}

# y axis title set horizontally in the top left corner of the panel, against
# the axis, so it reads without turning the head
# (x = 0 on a log10 axis, since log10(0) is -Inf while log10(-Inf) is NaN)
y_title <- function(label, x = -Inf) {
  annotate("label", x = x, y = Inf, hjust = 0, vjust = 1, label = label,
           size = lab, colour = col_title, lineheight = 1, fill = "white",
           border.colour = NA, label.padding = unit(5, "pt"))
}

# ---- Panel A: the problem, calibration of single small samples ---------------
# Every development sample of the first simulation study's core design at EPV 3
# (12 scenarios, 500 samples each), validated in new patients: the calibration
# slope of maximum likelihood (M01) and of ridge tuned by 10-fold CV (M06), the
# usual answer to overfitting. Shares within 0.9-1.1 are averaged over the
# scenarios, as in Table 3. Slopes above 2.2 (ridge, CV) lie off the panel.
sc_core <- read_tsv(file.path(dir_sim, "scenarios_A.tsv"),
                    show_col_types = FALSE) |>
  filter(group == "core", epv == 3) |>
  select(scenario_id)
why <- readRDS(file.path(dir_sim, "raw_A.rds")) |>
  filter(validation == "main", status == "ok", method %in% c("M01", "M06"),
         !is.na(slope)) |>
  semi_join(sc_core, by = "scenario_id") |>
  select(scenario_id, rep, method, slope)
why_sum <- why |>
  group_by(method, scenario_id) |>
  summarise(within = mean(between(slope, 0.9, 1.1)),
            low = mean(slope < 0.9), high = mean(slope > 1.1),
            .groups = "drop_last") |>
  summarise(n = n(), within = mean(within), low = mean(low),
            high = mean(high), .groups = "drop")
write_tsv(why_sum, file.path(dir_fig, "tab_ga_problem.tsv"))
pct <- \(m) sprintf("%.0f%%", 100 * why_sum$within[why_sum$method == m])
# densities on the visible range only: a few ridge slopes reach several
# hundred, and geom_density() would spread its grid over all of that
why_dens <- why |>
  group_by(method) |>
  reframe(as_tibble(density(slope, adjust = 1.2, from = 0.12, to = 2.2,
                            n = 512)[c("x", "y")]))
col_why <- method_colours[c("ML", "Ridge")] |> set_names(c("M01", "M06"))

p0 <- ggplot(why_dens, aes(x, y, fill = method, colour = method)) +
  annotate("rect", xmin = 0.9, xmax = 1.1, ymin = -Inf, ymax = Inf,
           fill = "gray90") +
  geom_vline(xintercept = 1, colour = "gray50", linetype = 2) +
  geom_area(position = "identity", alpha = 0.45, linewidth = 0.9) +
  # each label sits against the right flank of its own curve; the white box
  # breaks the 0.9-1.1 band, so the label does not read as the band's
  annotate("richtext", x = 0.72, y = 2.75, hjust = 0, vjust = 0.5,
           label = paste0("**Maximum likelihood**<br>", pct("M01"),
                          " within 0.9\u20131.1"),
           size = lab, colour = ink, fill = "white", label.colour = NA,
           lineheight = 1.25, label.padding = unit(3, "pt")) +
  annotate("richtext", x = 1.3, y = 1.4, hjust = 0, vjust = 0.5,
           label = paste0("**Ridge, CV**<br>", pct("M06"),
                          " within 0.9\u20131.1"),
           size = lab, colour = ink, fill = "white", label.colour = NA,
           lineheight = 1.25, label.padding = unit(3, "pt")) +
  annotate("text", x = 0.12, y = -0.32, hjust = 0, vjust = 0.5,
           label = "\u2190 too extreme", size = lab, colour = col_title) +
  annotate("text", x = 2.18, y = -0.32, hjust = 1, vjust = 0.5,
           label = "rigid \u2192", size = lab, colour = col_title) +
  scale_fill_manual(values = col_why, guide = "none") +
  scale_colour_manual(values = col_why, guide = "none") +
  scale_x_continuous(breaks = seq(0.2, 2.2, 0.4)) +
  scale_y_continuous(expand = expansion(0)) +
  # y title set horizontally inside the panel, top left, for easy reading
  # the y axis is a density over development samples, so it has no ticks;
  # the EPV of 3 is in the legend, as for panel E
  y_title("Share of small\ndevelopment samples") +
  coord_cartesian(xlim = c(0.12, 2.2), ylim = c(-0.55, 4.9), clip = "off") +
  labs(tag = "A", x = "Calibration slope in new patients", y = NULL) +
  theme_ga() +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())

# ---- Panel B: learning curve (setting of Figure 1 in math/) -------------------
# 3200 patients, 10 equal predictors, mean risk 0.2, ML fits, first batch of 50,
# averaged over 50 orderings: S = 81 nats and H = 1377 nats.
set.seed(20261109L)
d1 <- sim_logistic(3200L, rep(0.35, 10L), prev = 0.2)
pq <- preq_code(d1$X, d1$y, learner_logistic(0), n0 = 50L, r = 2, K = 50L,
                seed = 1L)
curve <- pq$blocks |>
  group_by(m_train, m_end) |>
  summarise(loss = sum(loss_sum) / sum(n_block), .groups = "drop") |>
  add_row(m_train = 0L, m_end = pq$n0, loss = log(2), .before = 1)
h_final <- pq$H_train / pq$n
write_tsv(curve |> mutate(h_final = h_final, S = pq$S, H = pq$H_train,
                          L = pq$L_preq),
          file.path(dir_fig, "tab_ga_curve.tsv"))
step_pts <- bind_rows(curve |> transmute(m = m_train, loss),
                      tibble(m = pq$n, loss = last(curve$loss)))

pA <- ggplot() +
  annotate("rect", xmin = 0, xmax = pq$n, ymin = 0, ymax = h_final,
           fill = col_H, alpha = 0.35) +
  geom_rect(data = curve, aes(xmin = m_train, xmax = m_end, ymin = h_final,
                              ymax = loss), fill = col_S, alpha = 0.55) +
  geom_step(data = step_pts, aes(m, loss), direction = "hv", linewidth = 1.1,
            colour = col_S) +
  geom_hline(yintercept = h_final, colour = "gray50", linetype = 2) +
  annotate("text", x = 1600, y = h_final / 2, colour = ink, size = lab * 1.15,
           fontface = "bold", lineheight = 1.1,
           label = sprintf("Final training loss\n%.0f nats", pq$H_train)) +
  annotate("text", x = 520, y = 0.84, hjust = 0, colour = ink,
           size = lab * 1.15, fontface = "bold", lineheight = 1.1,
           label = sprintf("Epiplexity\n%.0f nats", pq$S)) +
  annotate("curve", x = 500, xend = 120, y = 0.84, yend = 0.92,
           curvature = 0.25, colour = ink, linewidth = 0.5,
           arrow = arrow(length = unit(0.12, "inches"), type = "closed")) +
  scale_x_continuous(breaks = c(0, 800, 1600, 2400, 3200),
                     expand = expansion(mult = c(0.01, 0.02))) +
  scale_y_continuous(breaks = number_ticks(5), expand = expansion(0)) +
  # y title set horizontally inside the panel, top left, for easy reading
  y_title("Log-loss per patient\n(nats, lower is better)") +
  coord_cartesian(ylim = c(0, 1.22), clip = "off") +
  labs(x = "Patients coded so far", y = NULL) +
  theme_ga()

# One doubling step, fit on 1600 and predict the next 1600, in its own strip
# above the curve: only its x position is data, so it gets no y axis. Same x
# scale as the curve, and patchwork lines the two panels up.
pA_strip <- ggplot() +
  annotate("segment", x = 0, xend = 1600, y = 0, yend = 0, linewidth = 4,
           colour = "gray70") +
  annotate("segment", x = 1600, xend = 3200, y = 0, yend = 0, linewidth = 4,
           colour = col_S) +
  annotate("text", x = 800, y = 1, label = "fit model on\npatients 1\u20131600",
           size = lab, colour = ink, lineheight = 1, vjust = 0) +
  annotate("text", x = 2400, y = 1,
           label = "predict outcomes of\npatients 1601\u20133200",
           size = lab, lineheight = 1, vjust = 0,
           colour = ink) +
  scale_x_continuous(breaks = c(0, 800, 1600, 2400, 3200),
                     expand = expansion(mult = c(0.01, 0.02))) +
  coord_cartesian(xlim = c(0, pq$n), ylim = c(-0.6, 3.2), clip = "off") +
  labs(tag = "B") +
  theme_ga() +
  theme(axis.line = element_blank(), axis.text = element_blank(),
        axis.ticks = element_blank(), axis.title = element_blank())

# ---- Panel C: E_ridge, the penalty with the shortest L ------------------------
# One development sample of the first simulation study's design: 10 equal
# predictors, correlation 0.3 between neighbours, EPV 5 (n = 250), c = 0.8.
dg2 <- dgm_logistic(10L, "equal", rho = 0.3)
set.seed(seed)
d2 <- sim_logistic(250L, dg2$beta, prev = 0.2, rho = 0.3, alpha = dg2$alpha)
tu <- epi_tune(d2$X, d2$y, "ridge", K = 5L, seed = 1L)$table
write_tsv(tu, file.path(dir_fig, "tab_ga_tune.tsv"))
best <- tu |> slice_min(L_preq, n = 1)
tu_long <- tu |>
  select(tau, S, H = H_train) |>
  pivot_longer(c(S, H), names_to = "part", values_to = "nats") |>
  mutate(part = factor(part, levels = c("S", "H")))
y2 <- max(tu$L_preq) * 1.22
x_band <- 0.014
at_S <- tu |> slice_min(abs(log10(tau) - log10(0.4)), n = 1)  # label's right end
y_epi <- (max(tu$H_train[tu$tau <= 1]) + at_S$L_preq) / 2
at_H <- tu |> slice_min(abs(log10(tau) - log10(1)), n = 1)
at_right <- tu |> slice_max(tau, n = 1)

pB <- ggplot(tu_long, aes(tau, nats)) +
  geom_area(aes(fill = part), position = "stack", alpha = 0.6) +
  geom_line(data = tu, aes(tau, L_preq), linewidth = 1.1, colour = ink) +
  geom_segment(data = best, aes(x = tau, xend = tau, y = 0, yend = L_preq),
               colour = "gray50", linetype = 2) +
  geom_point(data = best, aes(tau, L_preq), size = 4.5, colour = ink) +
  geom_point(data = best, aes(tau, L_preq), size = 2.5, colour = col_S) +
  annotate("text", x = best$tau, y = best$L_preq + 0.09 * y2,
           label = "minimum", size = lab, fontface = "bold", colour = ink) +
  # both band labels share one left edge, left of the dashed line; Epiplexity
  # sits midway between the top of the blue band and the curve above it
  annotate("text", x = x_band, y = at_H$H_train / 2, hjust = 0,
           label = "Final training loss", size = lab * 1.1, fontface = "bold",
           colour = ink) +
  annotate("text", x = x_band, y = y_epi, hjust = 0,
           label = "Epiplexity", size = lab * 1.1, fontface = "bold",
           colour = ink) +
  annotate("segment", x = at_right$tau / 4, xend = at_right$tau / 4,
           y = at_right$L_preq + 0.15 * y2, yend = at_right$L_preq + 0.02 * y2,
           colour = ink, linewidth = 0.5) +
  annotate("text", x = at_right$tau, y = at_right$L_preq + 0.2 * y2,
           hjust = 1, label = "Code length", size = lab * 1.1,
           fontface = "bold", colour = ink) +
  scale_fill_manual(values = c(S = col_S, H = col_H), guide = "none") +
  scale_x_log10(breaks = 10^seq(-2, 4, 2),
                labels = c("0.01", "1", "100", "10 000")) +
  scale_y_continuous(breaks = number_ticks(4), expand = expansion(0)) +
  coord_cartesian(ylim = c(0, y2), clip = "off") +
  # y title set horizontally inside the panel, top left, for easy reading
  y_title("Nats (lower total is better)", x = 0) +
  labs(tag = "C", x = "Ridge penalty τ (log scale)", y = NULL) +
  theme_ga()

# ---- Panel D: E_block, add a block only while L keeps getting shorter ---------
# One development sample of the second simulation study: 1000 candidates in 20
# blocks of 50, blocks 1-3 carry a sparse signal, n = 500.
des <- block_design(1000L, "sparse")
dg3 <- dgm_blocks(des, seed = 1L)
set.seed(seed)
d3 <- sim_blocks(500L, des, dg3$beta, alpha = dg3$alpha)
X3 <- scale(d3$X)
G <- max(des$block)
sel <- epi_block_select(X3, d3$y, des$block, K = 5L, seed = 1L)
# The rule would stop here: the best of the remaining blocks, added to the
# selection, does not pay for itself. Computed with the same orderings.
n0_3 <- .default_n0(nrow(X3), ncol(X3))
code <- \(blk) .code_length(X3, d3$y, which(des$block %in% blk), n0_3, 5L, 1L,
                            25L)
cur <- code(sel$selected)
nxt <- setdiff(seq_len(G), sel$selected) |>
  map(\(g) {
    tr <- code(c(sel$selected, g))
    tibble(block = g, gain = cur$L - tr$L - log(G - length(sel$selected)),
           dH = cur$H - tr$H, dS = tr$S - cur$S)
  }) |>
  bind_rows() |>
  slice_max(gain, n = 1)
steps <- bind_rows(sel$steps, nxt) |>
  mutate(k = row_number(),
         price = log(G - (k - 1)) + if_else(k == 1, log(25), 0),
         kind = if_else(block %in% des$signal, "signal", "noise"),
         # block numbers are simulation labels, so rows name step and kind
         row = sprintf("Step %d: %s block", k,
                       if_else(k > nrow(sel$steps), paste("best", kind), kind)),
         verdict = sprintf("%+.0f", gain))
write_tsv(steps, file.path(dir_fig, "tab_ga_blocks.tsv"))
stopifnot(isTRUE(all.equal(steps$gain, steps$dH - steps$dS - steps$price,
                           tolerance = 1e-6)))

h <- 0.34
bars <- bind_rows(
  steps |> transmute(y = -k + h / 1.6, part = "Training loss saved",
                     xmin = 0, xmax = dH),
  steps |> transmute(y = -k - h / 1.6, part = "Epiplexity added", xmin = 0,
                     xmax = dS),
  steps |> transmute(y = -k - h / 1.6, part = "Selection cost", xmin = dS,
                     xmax = dS + price)) |>
  mutate(part = factor(part, levels = c("Training loss saved",
                                        "Epiplexity added", "Selection cost")))
x3 <- max(steps$dH, steps$dS + steps$price)

pC <- ggplot(bars) +
  geom_rect(aes(xmin = xmin, xmax = xmax, ymin = y - h / 2, ymax = y + h / 2,
                fill = part), alpha = 0.8) +
  geom_text(data = steps, aes(x = x3 * 1.12, y = -k, label = verdict,
                              colour = gain > 0),
            hjust = 0.5, size = lab * 1.1, fontface = "bold") +
  # the numbers are the net drop in code length, after the selection cost
  annotate("text", x = x3 * 1.12, y = -0.42, vjust = 0, hjust = 0.5,
           label = "Code length\nsaved", size = lab * 0.8, colour = col_title,
           lineheight = 1) +
  scale_fill_manual(values = c("Training loss saved" = col_H,
                               "Epiplexity added" = col_S,
                               "Selection cost" = col_price), name = NULL) +
  guides(fill = guide_legend(ncol = 1)) +
  scale_colour_manual(values = c(`TRUE` = ink, `FALSE` = "gray55"),
                      guide = "none") +
  scale_y_continuous(breaks = -steps$k, labels = steps$row) +
  scale_x_continuous(breaks = number_ticks(4),
                     expand = expansion(mult = c(0, 0.02))) +
  # room above the first row for the header of the net column
  coord_cartesian(xlim = c(0, x3 * 1.2), ylim = c(-4.45, 0.3),
                  expand = FALSE, clip = "off") +
  labs(tag = "D", x = "Nats", y = NULL) +
  theme_ga() +
  theme(axis.ticks.y = element_blank(), axis.line.y = element_blank(),
        axis.text.y = element_text(size = base, colour = ink,
                                   margin = margin(r = 12)),
        # legend keys flush with x = 0, the left edge of the bars
        legend.location = "panel", legend.justification = "left",
        legend.margin = margin(16, 0, 0, -1.1),  # last pt of key padding
        legend.box.margin = margin(0, 0, 0, 0))

# ---- Panel E: first simulation study at EPV 3 ----------------------------------
# Same summary as Figure 2 (median and range of the 12 scenario medians) and
# Table 3 (mean excess log-loss over the scenarios), core design, EPV 3. Label
# positions (lx, ly) are set by hand so that the ridge cluster near a slope of
# 1 stays legible; a thin leader joins label and point.
keep <- tribble(
  ~method, ~label,                        ~family,      ~lx,   ~ly,  ~hj,
  "M01",   "Maximum likelihood",          "ML",          0.67, 52.1, 0,
  "M02",   "Firth",                       "ML",          0.76, 41.2, 0,
  "M04",   "Heuristic",                   "Heuristic",   0.885, 38.3, 0,
  "M05",   "Bootstrap",                   "Bootstrap",   0.89, 33.0, 1,
  "M07",   "Ridge, AIC",                  "Ridge",       1.06, 32.8, 0,
  "M08",   "Evidence ridge",              "Ridge",       0.94, 29.6, 1,
  "M12",   "**Epiplexity ridge**",        "Epiplexity",  1.06, 23.6, 0.5,
  "M06",   "Ridge, CV",                   "Ridge",       1.17, 29.8, 0.5)
res <- read_tsv(file.path(dir_sim, "summary_A.tsv"), show_col_types = FALSE) |>
  filter(group == "core", validation == "main", epv == 3,
         measure %in% c("slope_median", "excess_mean"), method %in% keep$method) |>
  group_by(method, measure) |>
  summarise(med = median(estimate), lo = min(estimate), hi = max(estimate),
            mean = mean(estimate), .groups = "drop") |>
  pivot_wider(names_from = measure, values_from = c(med, lo, hi, mean)) |>
  transmute(method, slope = med_slope_median, slope_lo = lo_slope_median,
            slope_hi = hi_slope_median, excess = 1000 * mean_excess_mean) |>
  inner_join(keep, by = "method")
write_tsv(res, file.path(dir_fig, "tab_ga_results.tsv"))

pD <- ggplot(res, aes(slope, excess, colour = family)) +
  geom_vline(xintercept = 1, colour = "gray50", linetype = 2) +
  # the white label box hides the far end of each leader
  geom_segment(aes(x = slope, y = excess, xend = lx, yend = ly),
               colour = "gray60", linewidth = 0.3) +
  geom_linerange(aes(xmin = slope_lo, xmax = slope_hi), linewidth = 1.2,
                 alpha = 0.5) +
  geom_point(size = 4.5) +
  geom_point(shape = 21, colour = "gray40", stroke = 0.4, size = 4.5) +
  geom_richtext(aes(x = lx, y = ly, label = label, hjust = hj),
                size = lab, colour = ink, fill = "white",
                label.colour = NA, label.padding = unit(1.5, "pt")) +
  scale_colour_manual(values = method_colours, guide = "none") +
  scale_x_continuous(breaks = seq(0.6, 1.2, 0.2)) +
  scale_y_continuous(breaks = seq(20, 55, 5)) +
  # y title set horizontally inside the panel, top left, for easy reading
  y_title("Excess log-loss\n(nats per 1000, lower is better)") +
  coord_cartesian(xlim = c(0.58, 1.3), ylim = c(21, 58.5)) +
  labs(tag = "E", x = "Calibration slope (1 is ideal)", y = NULL) +
  theme_ga()

# ---- Assemble ------------------------------------------------------------------
# the head stays inside the column and clipping is off, so it is never cut
arrow_col <- ggplot() +
  annotate("segment", x = 0.1, xend = 0.8, y = 0.5, yend = 0.5,
           linewidth = 2.2, colour = "gray60", linejoin = "mitre",
           arrow = arrow(length = unit(0.22, "inches"), type = "closed")) +
  coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE,
                  clip = "off") +
  theme_void()

# wrap_elements() stops D's row labels from squeezing the panel of C
# (free() fails inside a nested patchwork in patchwork 1.3.2)
col2 <- wrap_elements(full = pB) / wrap_elements(full = pC) +
  plot_layout(heights = c(0.85, 1.15))
# Each column is one block, so the tags A, B, C and E all sit at the top
col1 <- wrap_elements(full = pA_strip / pA + plot_layout(heights = c(0.15, 1)))
ga <- wrap_plots(wrap_elements(full = p0), arrow_col, col1, arrow_col, col2,
                 arrow_col, wrap_elements(full = pD), nrow = 1,
                 widths = c(0.95, 0.09, 1.1, 0.09, 1.1, 0.09, 0.95)) &
  theme(plot.background = element_rect(fill = "white", colour = NA))

# save_fig() falls back to the base pdf() device when cairo fails (macOS
# without XQuartz), and that device cannot draw tau. On macOS the Quartz PDF
# device draws it and embeds the fonts, so it replaces the PDF.
ga_w <- 22.5
ga_h <- 9
suppressWarnings(save_fig(ga, "graphical_abstract", width = ga_w,
                          height = ga_h, dir = dir_fig))
if (!.cairo_ok() && isTRUE(capabilities("aqua"))) {
  ggsave(file.path(dir_fig, "graphical_abstract.pdf"), ga, width = ga_w,
         height = ga_h, bg = "white",
         device = \(filename, ...) grDevices::quartz(type = "pdf",
                                                     file = filename, ...))
}
message(sprintf(paste0("[ga] S = %.1f, H = %.1f, L = %.1f nats; chosen tau = ",
                       "%.2f; blocks %s; next gain %.1f"),
                pq$S, pq$H_train, pq$L_preq, best$tau,
                paste(sel$selected, collapse = ", "), nxt$gain))
