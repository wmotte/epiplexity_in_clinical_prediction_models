# family.R
# ------------------------------------------------------------------------------
# Outcome families. Two are supported: a 0/1 vector (logistic model) and a
# right-censored survival::Surv object (piecewise-exponential model, the
# full-likelihood code that stands in for Cox regression, see surv.R).
#
# A coefficient vector is c(baseline, beta). The baseline is one intercept for
# the logistic model and one log hazard per interval for the piecewise-
# exponential model, which then carries its cut points in attr(, "cuts").
# Code lengths, shrinkage and validation all go through the helpers below, so
# every learner works for both families without knowing which one it serves.
# ------------------------------------------------------------------------------

.is_surv <- function(y) inherits(y, "Surv")

# Number of baseline parameters in a coefficient vector.
.n_base <- function(coef) {
  cu <- attr(coef, "cuts")
  if (is.null(cu)) 1L else length(cu)
}

# Slopes and linear predictor (without baseline).
.beta <- function(coef) as.numeric(coef)[-seq_len(.n_base(coef))]
.lp <- function(X, coef) drop(as.matrix(X) %*% .beta(coef))

# Coefficients of a fit on the columns `cols`, mapped back to all `p` columns
# (zero elsewhere), keeping the cut points of a survival baseline.
.expand_coef <- function(coef, cols, p) {
  beta <- rep(0, p)
  beta[cols] <- .beta(coef)
  structure(c(as.numeric(coef)[seq_len(.n_base(coef))], beta), cuts = attr(coef, "cuts"))
}

# Per-observation code length in nats.
.loss <- function(X, y, coef) {
  if (.is_surv(y)) .pe_loss(X, y, coef) else .logloss(y, .eta(X, coef))
}

# Coefficient template that carries the cut points for a survival outcome.
.template <- function(y, cuts = NULL, n_int = 5L) {
  if (.is_surv(y)) structure(numeric(0), cuts = cuts %||% pe_cuts(y, n_int))
  else numeric(0)
}

# Re-estimate the baseline with the slopes held at `beta` (Steyerberg 2019,
# p.348: shrink the slopes, then refit the intercept). For survival the cut
# points are taken from `coef`. A refit can fail to converge for two reasons.
# On a small prefix with no events (or no non-events) the intercept drifts to
# minus or plus infinity; the large finite value it reaches still codes that
# prefix well, so by default it is returned. After a shrinkage factor far above
# 1 the offset blows up and the model is broken; `strict = TRUE` makes that an
# error, so the caller records a failure instead of scoring the model.
.refit_baseline <- function(X, y, coef, beta, strict = FALSE) {
  lp <- drop(as.matrix(X) %*% beta)
  n <- length(lp)
  if (.is_surv(y)) {
    cuts <- attr(coef, "cuts")
    fit <- .irls_pe(matrix(0, n, 0), y, cuts, offset = lp)
    out <- structure(c(as.numeric(fit$coef)[seq_along(cuts)], beta), cuts = cuts)
  } else {
    fit <- .irls_logistic(matrix(0, n, 0), y, offset = lp)
    out <- c(fit$coef[1], beta)
  }
  if (strict && !fit$converged) stop("baseline refit did not converge", call. = FALSE)
  out
}

# Calibration slope of a linear predictor against observed outcomes: logistic
# recalibration for binary outcomes, a Cox model for survival (Steyerberg 2019,
# 15.3).
.cal_slope <- function(y, lp) {
  if (stats::sd(lp) < 1e-10) return(NA_real_)
  if (.is_surv(y)) {
    fit <- suppressWarnings(survival::coxph(y ~ lp))
    unname(stats::coef(fit))
  } else {
    unname(.irls_logistic(matrix(lp, ncol = 1), y)$coef[2])
  }
}

# Penalised fit at precision `tau` for either family, with an optional warm
# start. Returns the fit list (coef, converged, hess, pen).
.fit_pen <- function(X, y, tau, start = NULL, cuts = NULL, info = TRUE) {
  if (.is_surv(y)) .irls_pe(X, y, cuts, tau = tau, start = start)
  else .irls_logistic(X, y, tau = tau, start = start, info = info)
}

# Effective degrees of freedom of a penalised fit, trace[I(beta) cov(beta)]
# with cov the inverse penalised information (Steyerberg 2019, p.252; Gray
# 1992). The baseline parameters are not counted.
.eff_df <- function(fit) {
  I_pen <- fit$hess
  I <- I_pen - diag(fit$pen, nrow(I_pen))
  sum(diag(solve(I_pen, I))) - .n_base(fit$coef)
}
