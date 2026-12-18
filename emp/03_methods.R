#!/usr/bin/env Rscript
#
# 03_methods.R
#
# Willem M. (Wim) Otte, w.m.otte@umcutrecht.nl
#
# Method registry of the empirical protocol (the simulation registry without the oracle
# and the variants set aside there) and the function that fits every method on
# one development sample. E2 (M15) is derived from ML through one pair of
# prequential codes, as in sim/02_methods.R. Sourced by 11_fit_validate.R.
# Outputs: none (defines emp_method_table, fit_methods())
# ==============================================================================

if (!exists("CFG")) source(file.path("emp", "00_config.R"))

emp_method_table <- tribble(
  ~method, ~label,                ~family,
  "M00",   "Intercept only",      "Reference",
  "M01",   "ML",                  "ML",
  "M02",   "Firth",               "ML",
  "M04",   "Heuristic",           "Heuristic",
  "M05",   "Bootstrap",           "Bootstrap",
  "M06",   "Ridge CV",            "Ridge",
  "M07",   "Ridge AIC",           "Ridge",
  "M08",   "Ridge evidence (E3)", "Ridge",
  "M09",   "Lasso CV min",        "Lasso",
  "M10",   "Lasso CV 1se",        "Lasso",
  "M11",   "Elastic net CV",      "Elastic net",
  "M12",   "E1 ridge",            "Epiplexity",
  "M13",   "E1 lasso",            "Epiplexity",
  "M15",   "E2 corrected",        "Epiplexity")

emp_learners <- function(family) {
  purrr::compact(list(
    M00 = learner_null(),
    M01 = learner_ml(),
    M02 = if (family == "binary") learner_firth(),
    M04 = learner_heuristic(),
    M05 = learner_bootshrink(B = 200L),
    M06 = learner_ridge_cv(),
    M07 = learner_ridge_aic(),
    M08 = learner_evidence_ridge(),
    M09 = learner_lasso_cv(),
    M10 = learner_lasso_cv("lambda.1se"),
    M11 = learner_enet_cv(),
    M12 = learner_epi_tune("ridge", K = 5L),
    M13 = learner_epi_tune("lasso", K = 5L)))
}

# Fit every method on (X, y); returns a named list of list(coef, sec), where
# coef is a coefficient vector or a condition object for a failed fit.
fit_methods <- function(X, y, family) {
  learners <- emp_learners(family)
  fits <- purrr::map(learners, function(l) {
    t0 <- proc.time()[["elapsed"]]
    cf <- tryCatch(l(X, y), error = function(e) e)
    list(coef = cf, sec = proc.time()[["elapsed"]] - t0)
  })
  ml <- fits$M01$coef
  t0 <- proc.time()[["elapsed"]]
  fits$M15$coef <- if (inherits(ml, "error")) ml else tryCatch({
    e2 <- epi_df(preq_code(X, y, learners$M01, K = 5L, seed = 1L),
                 preq_code(X, y, learner_null(), K = 5L, seed = 1L))
    s <- shrink_factor(lr_chisq(X, y, ml), e2[["df_naive_corrected"]])
    structure(apply_shrinkage(X, y, ml, s, strict = TRUE), shrinkage = s,
              df = e2[["df_naive_corrected"]])
  }, error = function(e) e)
  fits$M15$sec <- proc.time()[["elapsed"]] - t0
  fits
}
