# dgm.R
# ------------------------------------------------------------------------------
# Data-generating mechanisms and oracle quantities shared by the proposition
# checks (math/checks), the unit tests and the simulation study (sim/). The
# oracle quantities use the true risks on a large validation sample, so they
# carry no outcome noise.
# ------------------------------------------------------------------------------

#' Simulate a logistic data set with known risks
#'
#' Predictors are multivariate normal with AR(1) correlation `rho` and unit
#' variance, optionally rescaled and shifted (`x_scale`, `x_shift`) to change
#' the case mix. The true linear predictor is `alpha + X beta + f_extra(X)`;
#' `f_extra` adds terms the fitted models do not contain (misspecification).
#'
#' @param n Sample size.
#' @param beta True coefficients (length p).
#' @param prev Target mean risk, used only when `alpha` is `NULL`.
#' @param rho AR(1) correlation between neighbouring predictors.
#' @param alpha Fixed intercept. In a simulation study set it once per
#'   scenario (see [dgm_logistic()]) so that development and validation data
#'   share one population. When `NULL` it is tuned on this sample.
#' @param f_extra Optional function of the predictor matrix that returns extra
#'   terms of the true linear predictor.
#' @param x_scale,x_shift Case-mix change: predictors become
#'   `x_scale * X + x_shift`.
#' @return A list with `X`, `y`, `risk` (true probabilities), `alpha`, `beta`.
#' @export
sim_logistic <- function(n, beta, prev = 0.2, rho = 0, alpha = NULL,
                         f_extra = NULL, x_scale = 1, x_shift = 0) {
  Z <- .draw_x(n, length(beta), rho) * x_scale + x_shift
  lp <- drop(Z %*% beta)
  if (!is.null(f_extra)) lp <- lp + f_extra(Z)
  alpha <- alpha %||% .calibrate_intercept(lp, prev)
  risk <- stats::plogis(alpha + lp)
  list(X = Z, y = stats::rbinom(n, 1, risk), risk = risk,
       alpha = alpha, beta = beta)
}

# Standard normal predictors with AR(1) correlation.
.draw_x <- function(n, p, rho = 0) {
  Z <- matrix(stats::rnorm(n * p), n, p)
  if (rho != 0 && p > 1) {
    Z <- Z %*% chol(rho^abs(outer(seq_len(p), seq_len(p), "-")))
  }
  Z
}

#' Expected concordance of a score against true risks
#'
#' The c-statistic that a score would have in an infinite sample with these
#' true risks: each patient counts as a case with weight `risk` and as a
#' non-case with weight `1 - risk`. It carries no outcome noise.
#'
#' @param score Predicted score (any monotone transform of predicted risk).
#' @param risk True risks.
#' @return Scalar in `[0, 1]`.
#' @export
expected_c <- function(score, risk) {
  o <- order(score)
  r <- risk[o]
  w0 <- 1 - r
  below <- cumsum(w0) - w0
  sum(r * below) / (sum(r) * sum(w0) - sum(r * w0))
}

#' Coefficients and intercept for a logistic scenario
#'
#' Builds the coefficient pattern, scales it so that the true model has
#' concordance `c_target`, and fixes the intercept at the target prevalence.
#' Both are computed on one large reference sample drawn under a fixed seed,
#' so a scenario always gets the same truth.
#'
#' @param p Number of candidate predictors.
#' @param pattern `"equal"`, `"decaying"` (`0.8^(j - 1)`), `"sparse"`
#'   (the first 30% equal, the rest zero), `"null"` (all zero) or `"noise"`
#'   (five equal effects, the rest zero).
#' @param prev Target prevalence.
#' @param c_target Target concordance of the true model.
#' @param rho AR(1) predictor correlation.
#' @param f_extra Optional extra terms of the true linear predictor.
#' @param n_ref Size of the reference sample.
#' @param seed Seed of the reference sample.
#' @return A list with `beta` and `alpha`.
#' @export
dgm_logistic <- function(p, pattern = c("equal", "decaying", "sparse", "null",
                                        "noise"),
                         prev = 0.2, c_target = 0.8, rho = 0, f_extra = NULL,
                         n_ref = 2e5, seed = 1L) {
  pattern <- match.arg(pattern)
  shape <- switch(pattern,
    equal = rep(1, p),
    decaying = 0.8^(seq_len(p) - 1),
    sparse = as.numeric(seq_len(p) <= ceiling(0.3 * p)),
    null = rep(0, p),
    noise = as.numeric(seq_len(p) <= min(5L, p)))
  Z <- withr::with_seed(seed, .draw_x(n_ref, p, rho))
  extra <- if (is.null(f_extra)) 0 else f_extra(Z)
  truth <- function(k) {
    lp <- drop(Z %*% (k * shape)) + extra
    a <- .calibrate_intercept(lp, prev)
    list(lp = lp, alpha = a, risk = stats::plogis(a + lp))
  }
  if (pattern == "null") {
    k <- 0
  } else {
    k <- stats::uniroot(function(k) {
      t <- truth(k)
      expected_c(t$lp, t$risk) - c_target
    }, c(1e-3, 5), tol = 1e-6)$root
  }
  list(beta = k * shape, alpha = truth(k)$alpha)
}

#' Intercept that makes the mean risk equal to a target
#'
#' @param lp Linear predictor without intercept, ideally from a large sample.
#' @param prev Target mean risk.
#' @return Scalar intercept.
#' @keywords internal
.calibrate_intercept <- function(lp, prev) {
  stats::uniroot(function(a) mean(stats::plogis(a + lp)) - prev,
                 c(-20, 20) + c(-1, 1) * max(abs(lp)), tol = 1e-10)$root
}

#' Oracle calibration of a fitted linear predictor
#'
#' Fits `logit(risk) ~ a + b * lp` on validation data with the *true* risks
#' as fractional outcomes, so `b` is the calibration slope without outcome
#' noise (Steyerberg 2019, 15.3). Also returns the excess log-loss of the
#' fitted model over the true model.
#'
#' @param X_val Validation predictors.
#' @param risk_val True validation risks.
#' @param coef `c(intercept, beta)` of the fitted model.
#' @return Named vector: `slope`, `citl` (intercept with lp as offset),
#'   `excess` (mean excess log-loss in nats), `c` ([expected_c()]), `rmse`
#'   and `mae` (root mean squared and mean absolute difference between
#'   predicted and true risk; `mae` is the noise-free counterpart of the ICI).
#' @export
oracle_calibration <- function(X_val, risk_val, coef) {
  lp <- .eta(X_val, coef)
  slope <- .irls_logistic(matrix(lp, ncol = 1), risk_val)$coef[2]
  citl <- .irls_logistic(matrix(0, length(lp), 0), risk_val, offset = lp)$coef[1]
  p_hat <- pmin(pmax(stats::plogis(lp), 1e-12), 1 - 1e-12)
  ent <- -(risk_val * log(p_hat) + (1 - risk_val) * log(1 - p_hat))
  ent0 <- -(risk_val * log(risk_val) + (1 - risk_val) * log(1 - risk_val))
  c(slope = unname(slope), citl = unname(citl), excess = mean(ent - ent0),
    c = expected_c(lp, risk_val), rmse = sqrt(mean((p_hat - risk_val)^2)),
    mae = mean(abs(p_hat - risk_val)))
}

#' Simulate a survival data set with a Weibull baseline
#'
#' Event times follow a proportional-hazards Weibull model,
#' `h(t | x) = rate * shape * t^(shape - 1) * exp(x'beta)`, with predictors as
#' in [sim_logistic()]. Censoring is exponential and independent, with its rate
#' set so that about `cens` of the patients are censored, plus administrative
#' censoring at `t_admin`.
#'
#' @inheritParams sim_logistic
#' @param shape,rate Weibull baseline parameters.
#' @param cens Target proportion censored by the random censoring process.
#' @param t_admin Administrative end of follow-up.
#' @return A list with `X`, `y` (a [survival::Surv()] object), `lp` (true
#'   linear predictor), `beta`, `shape`, `rate`, `cens_rate`.
#' @export
sim_cox <- function(n, beta, rho = 0, shape = 1.5, rate = 0.1, cens = 0.3,
                    t_admin = Inf) {
  p <- length(beta)
  draw_x <- function(m) .draw_x(m, p, rho)
  draw_t <- function(lp) (-log(stats::runif(length(lp))) / (rate * exp(lp)))^(1 / shape)
  # censoring rate from a separate calibration draw: P(C < T) = E[1 - exp(-c T)]
  t_cal <- draw_t(drop(draw_x(2e4) %*% beta))
  cens_rate <- if (cens > 0) {
    stats::uniroot(\(cr) mean(1 - exp(-cr * t_cal)) - cens,
                   c(1e-8, 1e4), tol = 1e-10)$root
  } else {
    0
  }
  X <- draw_x(n)
  lp <- drop(X %*% beta)
  t_ev <- draw_t(lp)
  t_c <- if (cens_rate > 0) stats::rexp(n, cens_rate) else rep(Inf, n)
  t_obs <- pmin(t_ev, t_c, t_admin)
  list(X = X, y = survival::Surv(t_obs, as.integer(t_ev <= pmin(t_c, t_admin))),
       lp = lp, beta = beta, shape = shape, rate = rate, cens_rate = cens_rate)
}

#' Noise-free validation of a survival model
#'
#' For simulated data with known Weibull truth. Validation outcomes are
#' uncensored, so the slope (a Cox model of the event times on the fitted
#' linear predictor) and the concordance carry no censoring error, and the
#' time-specific measures compare predicted with true survival directly.
#'
#' @param X_val Validation predictors.
#' @param y_val Uncensored validation outcomes ([survival::Surv()]).
#' @param lp_true True linear predictor of the validation patients.
#' @param coef Fitted coefficients with cut points.
#' @param t_star Horizon.
#' @param shape,rate Weibull baseline of the truth (see [sim_cox()]).
#' @param n_grid Number of time points for the integrated Brier score on
#'   `(0, t_star]`.
#' @return Named vector: `slope`, `c`, `oe` (true over predicted mean risk at
#'   `t_star`), `rmse` (predicted against true survival at `t_star`), `brier`
#'   (at `t_star`) and `ibs` (integrated Brier score up to `t_star`).
#' @export
oracle_surv <- function(X_val, y_val, lp_true, coef, t_star, shape, rate,
                        n_grid = 10L) {
  lp <- .lp(X_val, coef)
  times <- t_star * seq_len(n_grid) / n_grid
  S_hat <- predict_surv(X_val, coef, times)
  S_true <- exp(-outer(exp(lp_true), rate * times^shape))
  alive <- outer(y_val[, "time"], times, ">")
  brier_t <- colMeans((alive - S_hat)^2)
  c(slope = .cal_slope(y_val, lp),
    c = unname(survival::concordance(y_val ~ lp, reverse = TRUE)$concordance),
    oe = mean(1 - S_true[, n_grid]) / mean(1 - S_hat[, n_grid]),
    rmse = sqrt(mean((S_hat[, n_grid] - S_true[, n_grid])^2)),
    brier = brier_t[n_grid],
    ibs = mean(brier_t))
}
