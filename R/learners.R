# learners.R
# ------------------------------------------------------------------------------
# Learners for prequential coding. A learner is a function(X, y) that returns a
# coefficient vector c(intercept, beta_1..beta_p) for a logistic model, so that
# every learner (maximum likelihood, ridge, lasso, screening + ML) is a linear
# predictor and can be coded, shrunk and validated in the same way.
#
# Penalties follow two scales (proposition P5 in math/checks):
#   * precision ("sum") scale: penalty (tau / 2) * ||beta||^2 on the summed
#     log-likelihood, i.e. a N(0, 1/tau) prior that does not change with n;
#   * mean scale (glmnet): penalty (lambda / 2) * ||beta||^2 on the averaged
#     log-likelihood, i.e. tau = m * lambda at sample size m.
# The intercept is never penalised. Predictors are assumed standardised.
# ------------------------------------------------------------------------------

# Penalised logistic regression by Newton-Raphson (IRLS). Returns coefficients,
# a convergence flag, and the penalised information `hess` with the penalty
# diagonal `pen` (used by .eff_df()). `start` gives a warm start. With
# info = FALSE the returned `hess` is that of the last Newton step. tau = 0 gives maximum likelihood; under separation the
# coefficients diverge, which the caller can detect through `converged`.
.irls_logistic <- function(X, y, tau = 0, maxit = 100L, tol = 1e-8,
                           offset = NULL, start = NULL, info = TRUE) {
  Z <- unname(cbind(1, X))
  k <- ncol(Z)
  pen <- c(0, rep(tau, k - 1L))
  ybar <- min(max(mean(y), 1e-4), 1 - 1e-4)
  beta <- if (!is.null(start) && length(start) == k) {
    as.numeric(start)
  } else {
    c(stats::qlogis(ybar), rep(0, k - 1L))
  }
  off <- if (is.null(offset)) 0 else offset
  # penalised log-likelihood, with a stable log(1 + exp(eta))
  objective <- function(b) {
    eta <- drop(Z %*% b) + off
    sum(y * eta - ifelse(eta > 35, eta, log1p(exp(eta)))) - sum(pen * b^2) / 2
  }
  converged <- FALSE
  q_old <- objective(beta)
  for (it in seq_len(maxit)) {
    eta <- drop(Z %*% beta) + off
    mu <- stats::plogis(eta)
    w <- pmax(mu * (1 - mu), 1e-10)
    grad <- drop(crossprod(Z, y - mu)) - pen * beta
    hess <- crossprod(Z * sqrt(w))  # symmetric product: half the flops of Z'WZ
    diag(hess) <- diag(hess) + pen
    step <- tryCatch(solve(hess, grad), error = function(e) NULL)
    if (is.null(step) || !all(is.finite(step))) break
    # step halving: a full Newton step can overshoot and diverge when a rare
    # binary predictor has high leverage (seen in GUSTO-I subsamples)
    t_step <- 1
    repeat {
      q_new <- objective(beta + t_step * step)
      if (is.finite(q_new) && q_new >= q_old - 1e-10) break
      t_step <- t_step / 2
      if (t_step < 1e-8) break
    }
    if (!is.finite(q_new)) break
    beta <- beta + t_step * step
    q_old <- q_new
    if (max(abs(t_step * step)) < tol) {
      converged <- TRUE
      break
    }
  }
  converged <- converged && all(is.finite(beta)) && all(abs(beta[-1]) < 50)
  # penalised information at the final estimate, for effective df; skipped
  # (info = FALSE) inside the prequential paths, which never use it
  if (info) {
    mu <- stats::plogis(drop(Z %*% beta) + off)
    hess <- crossprod(Z * sqrt(pmax(mu * (1 - mu), 1e-10)))
    diag(hess) <- diag(hess) + pen
  }
  list(coef = beta, converged = converged, hess = hess, pen = pen)
}

#' Logistic learner with a ridge penalty on the precision scale
#'
#' `tau = 0` is maximum likelihood. Because the prior precision `tau` is fixed,
#' the amount of shrinkage falls as the training sample grows, as it does for a
#' Bayesian with a fixed prior.
#'
#' @param tau Prior precision of each standardised coefficient.
#' @param tau_fallback Precision used when the fit with `tau` does not converge
#'   (separation in small prefixes); recorded in the `fallback` attribute.
#' @return A learner: `function(X, y)` returning `c(intercept, beta)`.
#' @export
learner_logistic <- function(tau = 0, tau_fallback = 1e-2) {
  function(X, y) {
    fit <- .irls_logistic(X, y, tau = tau)
    if (!fit$converged && tau < tau_fallback) {
      fit <- .irls_logistic(X, y, tau = tau_fallback)
      return(structure(fit$coef, fallback = TRUE))
    }
    structure(fit$coef, fallback = FALSE)
  }
}

#' Logistic ridge learner with a penalty fixed on the mean (glmnet) scale
#'
#' Equivalent to `learner_logistic(tau = m * lambda)` at training size `m`.
#' Fixing `lambda` this way keeps the shrinkage factor of each direction
#' constant in `m` (proposition P5).
#'
#' @param lambda Penalty on the averaged log-likelihood.
#' @inherit learner_logistic return
#' @export
learner_ridge_mean <- function(lambda) {
  function(X, y) {
    fit <- .irls_logistic(X, y, tau = nrow(X) * lambda)
    structure(fit$coef, fallback = FALSE)
  }
}

#' Maximum likelihood or ridge learner for either outcome family
#'
#' Dispatches on the outcome: [learner_logistic()] for a 0/1 vector and
#' [learner_pe()] for a [survival::Surv()] object. This is the default base
#' learner of the shrinkage comparators.
#'
#' @param tau Prior precision of each standardised slope (0 for maximum
#'   likelihood).
#' @inheritParams learner_pe
#' @inherit learner_logistic return
#' @export
learner_ml <- function(tau = 0, cuts = NULL, n_int = 5L) {
  function(X, y) {
    if (.is_surv(y)) learner_pe(tau, cuts, n_int)(X, y)
    else learner_logistic(tau)(X, y)
  }
}

#' Intercept-only (baseline-only) learner
#'
#' The reference code: the epiplexity of a model is reported relative to it,
#' so that the cost of learning the event rate, or the baseline hazard,
#' cancels. For survival outcomes use the same `cuts` and `n_int` as the model
#' it is compared with.
#'
#' @inheritParams learner_pe
#' @inherit learner_logistic return
#' @export
learner_null <- function(cuts = NULL, n_int = 5L) {
  function(X, y) {
    .refit_baseline(X, y, .template(y, cuts, n_int), rep(0, ncol(as.matrix(X))))
  }
}

#' Univariate screening followed by maximum likelihood
#'
#' Keeps the `k` predictors with the largest absolute univariate score
#' statistic and fits them by maximum likelihood. The search over candidates
#' costs degrees of freedom beyond `k` (proposition P6); this learner makes
#' that cost visible.
#'
#' @param k Number of predictors kept.
#' @inherit learner_logistic return
#' @export
learner_screen <- function(k) {
  function(X, y) {
    yc <- y - mean(y)
    score <- abs(drop(crossprod(X, yc))) / sqrt(colSums(sweep(X, 2, colMeans(X))^2))
    keep <- order(score, decreasing = TRUE)[seq_len(min(k, ncol(X)))]
    fit <- learner_logistic(0)(X[, keep, drop = FALSE], y)
    beta <- rep(0, ncol(X))
    beta[keep] <- fit[-1]
    structure(c(fit[1], beta), fallback = attr(fit, "fallback"))
  }
}
