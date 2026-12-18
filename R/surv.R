# surv.R
# ------------------------------------------------------------------------------
# Piecewise-exponential (PE) survival models: the full-likelihood code for
# time-to-event outcomes. The hazard is h(t | x) = exp(alpha_j + x'beta) on
# interval j = (c_{j-1}, c_j], with c_0 = 0 and the last interval open. An
# event at t costs -log f(t | x) and a censored time costs -log S(t | x), so
# each patient's outcome is coded as a proper density and the prequential sum
# is a valid code length. The Cox partial likelihood cannot be coded patient by
# patient, which is why the PE model is used here; with enough intervals its
# slopes approach the Cox estimates.
#
# Baseline hazards carry a weak gamma prior worth half an event per interval,
# centred on the pooled event rate of the training data. It keeps the code
# finite when an interval in a small prefix has no events, and it is the same
# for every learner, so it cancels when learners are compared.
# ------------------------------------------------------------------------------

#' Cut points for a piecewise-exponential baseline
#'
#' Quantiles of the observed event times, so that each interval holds about
#' the same number of events. Learners call this on their own training data
#' when no cut points are given, which keeps the prequential code honest: the
#' cut points for a block depend on the earlier patients only.
#'
#' @param y A right-censored [survival::Surv()] object.
#' @param n_int Number of intervals (reduced when there are fewer than two
#'   events per interval).
#' @return Increasing numeric vector starting at 0. The last interval is open.
#' @export
pe_cuts <- function(y, n_int = 5L) {
  t_ev <- y[y[, "status"] == 1, "time"]
  n_int <- max(1L, min(as.integer(n_int), floor(length(t_ev) / 2)))
  inner <- if (n_int > 1L) {
    stats::quantile(t_ev, probs = seq_len(n_int - 1L) / n_int, names = FALSE)
  } else {
    numeric(0)
  }
  unique(c(0, inner))
}

# Time spent in each interval: n x J matrix.
.pe_exposure <- function(time, cuts) {
  upper <- c(cuts[-1], Inf)
  # pmax() keeps the attributes of its first argument, so the matrix goes first
  pmax(outer(time, upper, pmin) -
         matrix(cuts, length(time), length(cuts), byrow = TRUE), 0)
}

# Interval that holds each time (right-closed intervals).
.pe_interval <- function(time, cuts) {
  pmax(1L, findInterval(time, cuts, left.open = TRUE))
}

# Per-patient code length in nats: cumulative hazard minus the log hazard at
# the event time for events.
.pe_loss <- function(X, y, coef) {
  cuts <- attr(coef, "cuts")
  J <- length(cuts)
  alpha <- as.numeric(coef)[seq_len(J)]
  lp <- .lp(X, coef)
  time <- y[, "time"]
  d <- y[, "status"]
  H0 <- drop(.pe_exposure(time, cuts) %*% exp(alpha))
  exp(lp) * H0 - d * (alpha[.pe_interval(time, cuts)] + lp)
}

# Penalised PE fit by Newton-Raphson with step halving. tau is the prior
# precision of each slope (precision scale). Returns coef (with cuts), the
# convergence flag, the penalised information `hess` and the penalty diagonal
# `pen` (prior on the baseline included), from which .eff_df() works.
.irls_pe <- function(X, y, cuts, tau = 0, offset = NULL, start = NULL,
                     prior_events = 0.5, maxit = 100L, tol = 1e-8) {
  X <- unname(as.matrix(X))
  n <- nrow(X)
  p <- ncol(X)
  J <- length(cuts)
  time <- y[, "time"]
  d <- y[, "status"]
  E <- .pe_exposure(time, cuts)
  jj <- .pe_interval(time, cuts)
  D <- tabulate(jj[d == 1], nbins = J)
  off <- if (is.null(offset)) rep(0, n) else offset
  a <- prior_events
  b <- prior_events * sum(time) / max(sum(d), 0.5)

  ia <- seq_len(J)
  theta <- if (!is.null(start) && length(start) == J + p) {
    as.numeric(start)
  } else {
    c(log((D + a) / (colSums(E * exp(off)) + b)), rep(0, p))
  }

  objective <- function(th) {
    al <- th[ia]
    be <- th[-ia]
    eta <- off + if (p > 0) drop(X %*% be) else 0
    sum(d * (al[jj] + eta)) - sum(exp(eta) * drop(E %*% exp(al))) +
      sum(a * al - b * exp(al)) - tau / 2 * sum(be^2)
  }
  derivs <- function(th) {
    al <- th[ia]
    be <- th[-ia]
    eta <- off + if (p > 0) drop(X %*% be) else 0
    mu <- E * outer(exp(eta), exp(al))
    lam <- rowSums(mu)
    g <- D + a - colSums(mu) - b * exp(al)
    H <- diag(colSums(mu) + b * exp(al), J)
    if (p > 0) {
      g <- c(g, drop(crossprod(X, d - lam)) - tau * be)
      I_ab <- crossprod(mu, X)
      H <- rbind(cbind(H, I_ab),
                 cbind(t(I_ab), crossprod(X * sqrt(lam)) + diag(tau, p)))
    }
    list(g = g, H = H, pen = c(b * exp(al), rep(tau, p)))
  }

  converged <- FALSE
  q_old <- objective(theta)
  for (it in seq_len(maxit)) {
    dv <- derivs(theta)
    step <- tryCatch(solve(dv$H, dv$g), error = function(e) NULL)
    # a singular or non-finite Hessian ends the fit, reported as not converged
    if (is.null(step) || !all(is.finite(step))) break
    t_step <- 1
    repeat {
      th_new <- theta + t_step * step
      q_new <- objective(th_new)
      if (is.finite(q_new) && q_new >= q_old - 1e-10) break
      t_step <- t_step / 2
      if (t_step < 1e-8) break
    }
    if (!is.finite(q_new)) break
    theta <- th_new
    q_old <- q_new
    if (max(abs(t_step * step)) < tol) {
      converged <- TRUE
      break
    }
  }
  dv <- derivs(theta)
  converged <- converged && all(is.finite(theta)) && all(abs(theta[-ia]) < 50)
  list(coef = structure(theta, cuts = cuts), converged = converged,
       hess = dv$H, pen = dv$pen)
}

#' Piecewise-exponential learner with a ridge penalty on the precision scale
#'
#' The survival counterpart of [learner_logistic()]. `tau = 0` is maximum
#' likelihood. Cut points come from the training data through [pe_cuts()]
#' unless they are given.
#'
#' @param tau Prior precision of each standardised slope.
#' @param cuts Optional fixed cut points (starting at 0).
#' @param n_int Number of intervals when `cuts` is `NULL`.
#' @param tau_fallback Precision used when the fit with `tau` does not
#'   converge (monotone likelihood in small prefixes).
#' @return A learner: `function(X, y)` returning `c(alpha, beta)` with the cut
#'   points in `attr(, "cuts")`.
#' @export
learner_pe <- function(tau = 0, cuts = NULL, n_int = 5L, tau_fallback = 1e-2) {
  function(X, y) {
    cu <- cuts %||% pe_cuts(y, n_int)
    fit <- .irls_pe(X, y, cu, tau = tau)
    if (!fit$converged && tau < tau_fallback) {
      fit <- .irls_pe(X, y, cu, tau = tau_fallback)
      return(structure(fit$coef, fallback = TRUE))
    }
    structure(fit$coef, fallback = FALSE)
  }
}

#' Cox model slopes with a piecewise-exponential baseline
#'
#' Fits the slopes by partial likelihood ([survival::coxph()]) and then the
#' baseline hazards with the linear predictor as offset, so that a Cox model
#' can be coded and validated like every other learner.
#'
#' @inheritParams learner_pe
#' @inherit learner_pe return
#' @export
learner_coxph <- function(cuts = NULL, n_int = 5L) {
  function(X, y) {
    fit <- suppressWarnings(survival::coxph(y ~ X))
    beta <- unname(stats::coef(fit))
    beta[!is.finite(beta)] <- 0
    .refit_baseline(X, y, .template(y, cuts, n_int), beta)
  }
}

#' Predicted survival probabilities from a piecewise-exponential model
#'
#' @param X Predictor matrix.
#' @param coef Coefficients with cut points, as returned by a survival learner.
#' @param times Time points.
#' @return Matrix of survival probabilities, one row per patient and one column
#'   per time point.
#' @export
predict_surv <- function(X, coef, times) {
  cuts <- attr(coef, "cuts")
  alpha <- as.numeric(coef)[seq_along(cuts)]
  H0 <- drop(.pe_exposure(times, cuts) %*% exp(alpha))
  exp(-outer(exp(.lp(X, coef)), H0))
}
