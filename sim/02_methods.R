#!/usr/bin/env Rscript
#
# 02_methods.R
#
# Willem M. (Wim) Otte, w.m.otte@umcutrecht.nl
#
# Method registry M01-M18 of the simulation protocol and the function that runs one
# replicate: draw the development sample, fit every method on it (common random
# numbers), and score each fit on the validation set with noise-free oracle
# measures. Sourced by 03_run_A.R; it writes nothing itself.
# Outputs: none (defines method_table, methods_for(), run_rep())
# ==============================================================================

if (!exists("CFG")) source(file.path("sim", "00_config.R"))

# ---- Registry -----------------------------------------------------------------
# family = colour group in figures (R/plot_theme.R method_colours)
method_table <- tribble(
  ~method, ~label,                 ~family,                ~uniform,
  "M01",   "ML",                   "ML",                   FALSE,
  "M02",   "Firth",                "ML",                   FALSE,
  "M03",   "FLIC",                 "ML",                   FALSE,
  "M04",   "Heuristic",            "Heuristic",            TRUE,
  "M05",   "Bootstrap",            "Bootstrap",            TRUE,
  "M06",   "Ridge CV",             "Ridge",                FALSE,
  "M07",   "Ridge AIC",            "Ridge",                FALSE,
  "M08",   "Ridge evidence (E3)",  "Ridge",                FALSE,
  "M09",   "Lasso CV min",         "Lasso",                FALSE,
  "M10",   "Lasso CV 1se",         "Lasso",                FALSE,
  "M11",   "Elastic net CV",       "Elastic net",          FALSE,
  "M12",   "E1 ridge",             "Epiplexity",           FALSE,
  "M13",   "E1 lasso",             "Epiplexity",           FALSE,
  "M14",   "E1 ridge, mean scale", "Epiplexity (variant)", FALSE,
  "M15",   "E2 corrected",         "Epiplexity",           TRUE,
  "M16",   "E2 raw",               "Epiplexity (variant)", TRUE,
  "M17",   "E2 last block",        "Epiplexity (variant)", TRUE,
  "M18",   "Oracle shrinkage",     "ML",                   TRUE)

# Learners fitted directly. M15-M18 are derived from M01 inside run_rep(), so
# that the prequential codes are computed once per replicate.
methods_for <- function(sc) {
  surv <- sc$family == "surv"
  m <- list(
    M01 = learner_ml(),
    M02 = if (!surv) learner_firth(),
    M03 = if (!surv) learner_firth(flic = TRUE),
    M04 = learner_heuristic(),
    M05 = learner_bootshrink(B = 200L),
    M06 = learner_ridge_cv(),
    M07 = learner_ridge_aic(),
    M08 = learner_evidence_ridge(),
    M09 = learner_lasso_cv(),
    M10 = learner_lasso_cv("lambda.1se"),
    M11 = learner_enet_cv(),
    M12 = learner_epi_tune("ridge", K = 5L),
    M13 = learner_epi_tune("lasso", K = 5L),
    M14 = learner_epi_tune("ridge", "mean", K = 5L))
  if (isTRUE(sc$selection)) {
    # S5: the search is part of the learner, so shrinkage repeats it
    bw <- learner_backward(0.157)
    m$M01 <- bw
    m$M04 <- learner_heuristic(base = bw, df = sc$p)
    m$M05 <- learner_bootshrink(base = bw, B = 200L)
  }
  purrr::compact(m)
}

# ---- Data ---------------------------------------------------------------------
draw_data <- function(sc, n, x_scale = 1) {
  tr <- sc$truth[[1]]
  if (sc$family == "surv") {
    sim_cox(n, tr$beta, rho = sc$rho, cens = sc$cens)
  } else {
    sim_logistic(n, tr$beta, rho = sc$rho, alpha = tr$alpha,
                 f_extra = tr$f_extra, x_scale = x_scale)
  }
}

# Validation sets of a scenario: the main one, the S6 case-mix shift where
# flagged, and for survival an uncensored version with the horizon t*.
make_validation <- function(sc) {
  set.seed(CFG$seed + 1e5 * sc$scenario_id)
  out <- list(main = draw_data(sc, CFG$n_val))
  if (sc$family == "surv") {
    tr <- sc$truth[[1]]
    out$main <- sim_cox(CFG$n_val, tr$beta, rho = sc$rho, cens = 0)
    out$main$t_star <- unname(stats::median(out$main$y[, "time"]))
  }
  if (isTRUE(sc$shift_val)) out$shift <- draw_data(sc, CFG$n_val, x_scale = 0.7)
  out
}

# ---- Scoring ------------------------------------------------------------------
score <- function(sc, val, cf) {
  if (sc$family == "surv") {
    o <- oracle_surv(val$X, val$y, val$lp, cf, val$t_star, val$shape, val$rate)
  } else {
    o <- oracle_calibration(val$X, val$risk, cf)
  }
  c(o, sd_lp = stats::sd(.lp(val$X, cf)))
}

panel_pred <- function(sc, val, cf, n_panel = 500L) {
  Xp <- val$X[seq_len(n_panel), , drop = FALSE]
  if (sc$family == "surv") predict_surv(Xp, cf, val$t_star)[, 1]
  else stats::plogis(.eta(Xp, cf))
}

# ---- One replicate ------------------------------------------------------------
run_rep <- function(sc, rep, vals) {
  set.seed(CFG$seed + 1e5 * sc$scenario_id + rep)
  d <- draw_data(sc, sc$n_dev)
  X <- d$X
  y <- d$y
  n_events <- if (sc$family == "surv") sum(y[, "status"]) else sum(y)
  learners <- methods_for(sc)

  fits <- purrr::imap(learners, function(l, id) {
    t0 <- proc.time()[["elapsed"]]
    cf <- tryCatch(l(X, y), error = function(e) e)
    list(coef = cf, sec = proc.time()[["elapsed"]] - t0)
  })

  # M15-M17: E2 from one pair of prequential codes; M18: oracle shrinkage
  ml <- fits$M01$coef
  if (!inherits(ml, "error")) {
    t0 <- proc.time()[["elapsed"]]
    e2 <- tryCatch({
      pq <- preq_code(X, y, learners$M01, K = 5L, seed = 1L)
      pq0 <- preq_code(X, y, learner_null(), K = 5L, seed = 1L)
      epi_df(pq, pq0)
    }, error = function(e) e)
    sec_e2 <- (proc.time()[["elapsed"]] - t0) / 3
    chi2 <- lr_chisq(X, y, ml)
    s_oracle <- unname(score(sc, vals$main, ml)[["slope"]])
    # A failed shrink-and-refit (e.g. df_E far below zero, so s >> 1) becomes a
    # failure row for that method, as the protocol requires, not a halted run.
    shrunk <- function(s, ...) {
      tryCatch(structure(apply_shrinkage(X, y, ml, s, strict = TRUE),
                         shrinkage = s, ...),
               error = function(e) e)
    }
    ests <- c(M15 = "df_naive_corrected", M16 = "df_naive", M17 = "df_last")
    for (id in names(ests)) {
      est <- ests[[id]]
      fits[[id]] <- if (inherits(e2, "error")) {
        list(coef = e2, sec = sec_e2)
      } else {
        list(coef = shrunk(shrink_factor(chi2, e2[[est]]), df = e2[[est]]),
             sec = sec_e2)
      }
    }
    fits$M18 <- list(coef = shrunk(s_oracle), sec = 0)
  } else {
    chi2 <- NA_real_
    s_oracle <- NA_real_
  }

  rows <- list()
  panel <- list()
  for (id in names(fits)) {
    cf <- fits[[id]]$coef
    if (inherits(cf, "error")) {
      rows[[length(rows) + 1]] <- tibble(method = id, validation = "main",
                                         status = paste("error:", conditionMessage(cf)))
      next
    }
    status <- if (isTRUE(attr(cf, "fallback"))) "fallback" else "ok"
    for (v in names(vals)) {
      sco <- score(sc, vals[[v]], cf)
      rows[[length(rows) + 1]] <- tibble(
        method = id, validation = v, status = status,
        metric = names(sco), value = unname(sco)) |>
        pivot_wider(names_from = metric, values_from = value) |>
        mutate(shrinkage = attr(cf, "shrinkage") %||% NA_real_,
               df = attr(cf, "df") %||% NA_real_,
               tau = attr(cf, "tau") %||% NA_real_,
               sec = fits[[id]]$sec)
    }
    panel[[id]] <- panel_pred(sc, vals$main, cf)
  }
  list(rows = bind_rows(rows) |>
         mutate(scenario_id = sc$scenario_id, rep = rep, n_events = n_events,
                chi2_ml = chi2, s_oracle = s_oracle,
                d_oracle = chi2 * (1 - s_oracle), .before = 1),
       panel = panel)
}
