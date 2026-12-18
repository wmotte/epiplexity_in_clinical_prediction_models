#!/usr/bin/env Rscript
#
# fig_learning_curve.R
#
# Willem M. (Wim) Otte, w.m.otte@umcutrecht.nl
#
# Figure 1 of the theory notes: the prequential learning curve of a logistic
# model (10 predictors, n = 3200), with the area above the final training loss,
# which is the prequential epiplexity estimate of Finzi et al. (2026, eq. 8).
# The x axis is linear so that the shaded area equals S in nats.
# Outputs: math/figures/fig1_learning_curve.{png,pdf}
# ==============================================================================

suppressPackageStartupMessages(library(tidyverse))
pkgload::load_all(quiet = TRUE)

set.seed(20261109L)
d <- sim_logistic(3200L, rep(0.35, 10L), prev = 0.2)
pq <- preq_code(d$X, d$y, learner_logistic(0), n0 = 50L, r = 2, K = 50L, seed = 1L)

curve <- pq$blocks |>
  group_by(m_train, m_end) |>
  summarise(loss = sum(loss_sum) / sum(n_block), .groups = "drop")
h_final <- pq$H_train / pq$n
# the first n0 patients are coded with the uniform code (log 2 per outcome)
curve <- bind_rows(tibble(m_train = 0L, m_end = pq$n0, loss = log(2)), curve)
step_pts <- bind_rows(curve |> transmute(m = m_train, loss),
                      tibble(m = max(curve$m_end), loss = last(curve$loss)))

p <- ggplot() +
  geom_rect(data = curve, aes(xmin = m_train, xmax = m_end, ymin = h_final,
                              ymax = loss),
            fill = bc_palette["orange"], alpha = 0.25) +
  geom_step(data = step_pts, aes(m, loss), direction = "hv", linewidth = 1,
            colour = bc_palette["orange"]) +
  geom_hline(yintercept = h_final, colour = "gray40", linetype = 2) +
  annotate("text", x = 1700, y = h_final - 0.025, hjust = 0, size = 3.2,
           label = "final training loss per patient") +
  annotate("text", x = 450, y = 0.62, hjust = 0, size = 3.2,
           label = "shaded area = epiplexity S (patients \u00d7 nats)") +
  scale_x_continuous(breaks = number_ticks(8)) +
  scale_y_continuous(breaks = number_ticks(5)) +
  labs(x = "Patients coded so far",
       y = "Mean log-loss in the batch (nats)") +
  theme_epi()
save_fig(p, "fig1_learning_curve", width = 6.5, height = 3.6, dir = "math/figures")
message(sprintf("[fig1] S = %.1f nats (%.1f bits), H = %.1f nats", pq$S,
                pq$S / log(2), pq$H_train))
