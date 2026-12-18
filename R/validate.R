# validate.R
# ------------------------------------------------------------------------------
# Validation metrics in Steyerberg's order of importance for this project
# (2019, Ch 15): the calibration slope first, because it is the readout of
# overfitting, then calibration-in-the-large, discrimination and overall
# accuracy. Binary: slope, intercept with the linear predictor as offset
# (CITL), c-statistic, Brier score, log-loss and the integrated calibration
# index (ICI; Austin and Steyerberg 2019). Survival: slope from a Cox model on
# the linear predictor, Harrell's and Uno's C, and at a horizon t* the ratio of
# observed to expected risk and the IPCW Brier score (Graf et al. 1999).
# ------------------------------------------------------------------------------

#' Validate a binary risk model
#'
#' @param y 0/1 outcomes in the validation data.
#' @param eta Linear predictor including the intercept (logit of the
#'   predicted risk), for example `cbind(1, X_val) %*% coef`.
#' @param ici Also compute the ICI, which needs a loess fit (slow for very
#'   large samples).
#' @return One-row tibble: `slope`, `citl`, `c`, `brier`, `logloss` and `ici`.
#' @export
val_binary <- function(y, eta, ici = TRUE) {
  eta <- as.numeric(eta)
  p <- stats::plogis(eta)
  n1 <- sum(y == 1)
  n0 <- sum(y == 0)
  c_stat <- (sum(rank(p)[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
  citl <- .irls_logistic(matrix(0, length(y), 0), y, offset = eta)$coef[1]
  ici_val <- NA_real_
  if (ici) {
    # Austin and Steyerberg (2019): loess of the outcome on the predicted risk
    sm <- stats::predict(stats::loess(y ~ p))
    ici_val <- mean(abs(sm - p))
  }
  tibble::tibble(slope = .cal_slope(y, eta), citl = unname(citl), c = c_stat,
                 brier = mean((p - y)^2),
                 logloss = mean(.logloss(y, eta)), ici = ici_val)
}

#' Validate a survival model
#'
#' @param y Right-censored [survival::Surv()] outcomes in the validation data.
#' @param lp Linear predictor (without baseline).
#' @param t_star Optional horizon for the time-specific measures.
#' @param surv_t Predicted survival probabilities at `t_star` (for example from
#'   [predict_surv()]); needed for `oe` and `brier`.
#' @return One-row tibble: `slope`, `c_harrell`, `c_uno` (truncated at
#'   `t_star` when given), and with `surv_t` also `oe` (observed over expected
#'   risk at `t_star`, observed from Kaplan-Meier) and `brier` (IPCW).
#' @export
val_surv <- function(y, lp, t_star = NULL, surv_t = NULL) {
  lp <- as.numeric(lp)
  c_h <- survival::concordance(y ~ lp, reverse = TRUE)$concordance
  c_u <- survival::concordance(y ~ lp, reverse = TRUE, timewt = "n/G2",
                               ymax = t_star)$concordance
  out <- tibble::tibble(slope = .cal_slope(y, lp), c_harrell = unname(c_h),
                        c_uno = unname(c_u), oe = NA_real_, brier = NA_real_)
  if (!is.null(surv_t)) {
    stopifnot(!is.null(t_star))
    km <- summary(survival::survfit(y ~ 1), times = t_star, extend = TRUE)$surv
    out$oe <- (1 - km) / mean(1 - surv_t)
    out$brier <- .brier_ipcw(y, surv_t, t_star)
  }
  out
}

# IPCW Brier score at t (Graf et al. 1999): patients with an event before t
# are weighted by 1 / G(T-), patients still at risk at t by 1 / G(t), and
# patients censored before t get weight 0. G is the Kaplan-Meier estimate of
# the censoring distribution.
.brier_ipcw <- function(y, surv_t, t) {
  time <- y[, "time"]
  d <- y[, "status"]
  gfit <- survival::survfit(survival::Surv(time, 1 - d) ~ 1)
  G <- stats::stepfun(gfit$time, c(1, gfit$surv))
  eps <- 1e-8 * max(time)
  w_ev <- ifelse(time <= t & d == 1, 1 / G(time - eps), 0)
  w_at <- ifelse(time > t, 1 / G(t), 0)
  mean(w_ev * surv_t^2 + w_at * (1 - surv_t)^2)
}
