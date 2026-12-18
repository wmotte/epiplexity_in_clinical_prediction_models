# shrink.R
# ------------------------------------------------------------------------------
# Uniform shrinkage after estimation (Steyerberg 2019, 13.2): the heuristic
# factor of van Houwelingen and le Cessie, s = (chi2 - df) / chi2, and its
# epiplexity counterpart with df replaced by an epiplexity estimate. Shrunk
# coefficients are s * beta with the intercept re-estimated, the route
# Steyerberg prefers (p.348). All functions work for binary and survival
# outcomes through the helpers in family.R.
# ------------------------------------------------------------------------------

#' Likelihood-ratio chi-square of a fitted model
#'
#' @param X Predictor matrix (no intercept column).
#' @param y 0/1 outcome or a [survival::Surv()] object.
#' @param coef Coefficients from a learner.
#' @return Model chi-square: twice the log-likelihood gain over the
#'   baseline-only model (for survival, the piecewise-exponential full
#'   likelihood with the same cut points).
#' @export
lr_chisq <- function(X, y, coef) {
  null <- .refit_baseline(X, y, coef, rep(0, ncol(as.matrix(X))))
  2 * (sum(.loss(X, y, null)) - sum(.loss(X, y, coef)))
}

#' Uniform shrinkage factor
#'
#' `(chi2 - df) / chi2`, truncated at 0. With `df` the number of candidate
#' degrees of freedom this is the heuristic factor (Steyerberg 2019, p.249);
#' with `df` from [epi_df()] it is the epiplexity factor s_E.
#'
#' @param chi2 Model likelihood-ratio chi-square.
#' @param df Degrees of freedom charged for the fitting procedure.
#' @return Scalar in `[0, 1]` (above 1 only if `df < 0`).
#' @export
shrink_factor <- function(chi2, df) max(0, (chi2 - df) / chi2)

#' Apply uniform shrinkage and re-estimate the baseline
#'
#' @param X,y Development data.
#' @param coef Coefficients from a learner.
#' @param s Shrinkage factor.
#' @param strict If `TRUE`, a baseline refit that does not converge is an
#'   error rather than a returned (possibly broken) model.
#' @return Coefficients with slopes multiplied by `s` and the intercept (or
#'   the baseline hazards) refitted with the shrunk linear predictor as offset.
#' @export
apply_shrinkage <- function(X, y, coef, s, strict = FALSE) {
  .refit_baseline(X, y, coef, s * .beta(coef), strict = strict)
}

#' Bootstrap shrinkage factor
#'
#' Steyerberg (2019, p.249-250): refit the whole learner (selection included)
#' in each bootstrap sample, compute its linear predictor in the original data,
#' and take the calibration slope of that linear predictor against the original
#' outcomes (logistic recalibration, or a Cox model for survival). The factor
#' is the mean slope over `B` replications.
#'
#' @param X,y Development data.
#' @param learner A learner, see [learner_ml()].
#' @param B Number of bootstrap samples.
#' @param seed Seed (the caller's RNG state is restored).
#' @return Scalar shrinkage factor.
#' @export
boot_shrinkage <- function(X, y, learner, B = 200L, seed = 1L) {
  n <- nrow(X)
  slopes <- withr::with_seed(seed, purrr::map_dbl(seq_len(B), function(b) {
    i <- sample.int(n, n, replace = TRUE)
    cf <- learner(X[i, , drop = FALSE], y[i])
    .cal_slope(y, .lp(X, cf))
  }))
  mean(slopes, na.rm = TRUE)
}
