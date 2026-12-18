#!/usr/bin/env Rscript
#
# 12_methods_B.R
#
# Willem M. (Wim) Otte, w.m.otte@umcutrecht.nl
#
# Part B method registry (B00-B10), the validation set of a
# scenario, and one replicate: draw a development sample, make values
# missing, and per imputation strategy fit every method on the same
# preprocessed data (common random numbers). E5 runs first, because B08-B10
# use the number of blocks it selected.
# Outputs: none (sourced by 13_run_B.R)
# ==============================================================================

if (!exists("CFG")) source(file.path("sim", "00_config.R"))

method_table_B <- tribble(
  ~method, ~label,
  "B00", "Oracle blocks + E1 ridge",
  "B01", "Lasso CV",
  "B02", "Ridge CV",
  "B03", "Elastic net CV",
  "B04", "Group lasso CV",
  "B05", "PCA + ML (CV k)",
  "B06", "E1 ridge, all",
  "B07", "E5 blocks + E1 ridge",
  "B08", "Univariate blocks + E1 ridge",
  "B09", "Random blocks + E1 ridge",
  "B10", "Variance blocks + E1 ridge")

seed_B <- function(sc, rep) CFG$seed + 1e5 * (1000 + sc$scenario_id) + rep

# ---- Validation set -----------------------------------------------------------
# Complete predictors give the true risks; the same missingness mechanism is
# applied to a copy, which is what the deployed models see.
make_validation_B <- function(sc) {
  set.seed(seed_B(sc, 0))
  des <- block_design(sc$p, sc$signal)
  tr <- sc$truth[[1]]
  v <- sim_blocks(CFG$n_val_B, des, tr$beta, tr$alpha, family = sc$family)
  if (sc$family == "surv") v$t_star <- unname(stats::median(v$y[, "time"]))
  v$X_obs <- if (sc$q > 0) add_missing(v$X, des, sc$mechanism, sc$q) else v$X
  v$X <- NULL
  v
}

# ---- Scoring ------------------------------------------------------------------
score_B <- function(sc, val, Xv, cf) {
  o <- if (sc$family == "surv") {
    oracle_surv(Xv, val$y, val$lp, cf, val$t_star, 1.5, 0.1)
  } else {
    oracle_calibration(Xv, val$risk, cf)
  }
  c(o, sd_lp = stats::sd(.lp(Xv, cf)))
}

# Selection on the true blocks: a true block counts as selected when any of
# its predictors has a non-zero coefficient (indicator columns excluded).
selection_B <- function(cf, des) {
  b <- .beta(cf)[seq_len(des$p)]
  sel <- unique(des$block[b != 0])
  c(n_pred = sum(b != 0), n_blocks = length(sel),
    tpr = mean(des$signal %in% sel),
    fdr = if (length(sel)) mean(!sel %in% des$signal) else 0,
    trap = as.numeric(any(des$trap %in% sel)))
}

# ---- One replicate ------------------------------------------------------------
run_rep_B <- function(sc, rep, val) {
  set.seed(seed_B(sc, rep))
  des <- block_design(sc$p, sc$signal)
  tr <- sc$truth[[1]]
  d <- sim_blocks(sc$n, des, tr$beta, tr$alpha, family = sc$family,
                  cens_rate = tr$cens_rate)
  X <- if (sc$q > 0) add_missing(d$X, des, sc$mechanism, sc$q) else d$X
  y <- d$y
  n_events <- if (sc$family == "surv") sum(y[, "status"]) else sum(y)

  timed <- function(f) {
    t0 <- proc.time()[["elapsed"]]
    cf <- tryCatch(f(), error = function(e) e)
    list(coef = cf, sec = proc.time()[["elapsed"]] - t0)
  }

  map_dfr(sc$imputations[[1]], function(imp) {
    pb <- prepare_blocks(X, list(val = val$X_obs), imp, size = des$size, seed = 1L)
    Xd <- pb$dev
    Xv <- pb$val$val
    tab <- table(pb$blocks[seq_len(des$p)], des$block)
    purity <- sum(apply(tab, 1, max)) / des$p

    fits <- list(
      B01 = timed(\() learner_lasso_cv()(Xd, y)),
      B02 = timed(\() learner_ridge_cv()(Xd, y)),
      B03 = timed(\() learner_enet_cv()(Xd, y)),
      B04 = timed(\() learner_grlasso_cv()(Xd, y)),
      B05 = timed(\() learner_pca_cv()(Xd, y)),
      B06 = timed(\() learner_epi_tune("ridge")(Xd, y)),
      B07 = timed(\() learner_epi_blocks()(Xd, y)))
    k5 <- if (inherits(fits$B07$coef, "error")) NA else length(attr(fits$B07$coef, "selected"))
    ranks <- c(B08 = "univariate", B09 = "random", B10 = "variance")
    for (id in names(ranks)) {
      fits[[id]] <- if (is.na(k5)) fits$B07 else
        timed(\() learner_block_subset(ranks[[id]], k5, seed = rep)(Xd, y))
    }
    # oracle: E1 ridge on the columns of the true signal blocks
    oc <- which(des$block %in% des$signal)
    fits$B00 <- timed(function() {
      .expand_coef(learner_epi_tune("ridge")(Xd[, oc, drop = FALSE], y), oc, ncol(Xd))
    })

    imap_dfr(fits[method_table_B$method], function(f, id) {
      cf <- f$coef
      if (inherits(cf, "error")) {
        return(tibble(method = id, status = paste("error:",
                      stringr::str_squish(conditionMessage(cf)))))
      }
      sco <- tryCatch(score_B(sc, val, Xv, cf), error = function(e) e)
      if (inherits(sco, "error")) {
        return(tibble(method = id, status = paste("error: scoring",
                      stringr::str_squish(conditionMessage(sco)))))
      }
      sel <- selection_B(cf, des)
      as_tibble(as.list(c(sco, sel))) |>
        mutate(method = id, status = if (isTRUE(attr(cf, "fallback"))) "fallback" else "ok",
               k_blocks_est = if (is.null(attr(cf, "selected"))) NA_integer_ else length(attr(cf, "selected")),
               pcs = attr(cf, "k") %||% NA_real_, sec = f$sec, .before = 1)
    }) |>
      mutate(imputation = imp, purity = purity, n_indicators = pb$n_indicators,
             .before = 1)
  }) |>
    mutate(scenario_id = sc$scenario_id, rep = rep, n_events = n_events, .before = 1)
}
