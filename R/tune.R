# tune.R
# ------------------------------------------------------------------------------
# E1: prequential (predictive MDL) tuning of a ridge, lasso or elastic-net
# penalty. For each candidate penalty the outcomes are coded block by block,
# each block predicted by the model fitted to the earlier patients, averaged
# over K random orderings. The penalty with the shortest total code length
# L_preq = S + H wins. S alone is never maximised.
#
# Steyerberg (2019, Table 13.1) places this next to penalised maximum
# likelihood: it chooses the same quantity as AIC_pen or cross-validation.
#
# Penalty scale (proposition P5). On the precision scale the penalty
# (tau / 2) ||beta||^2 (ridge) or tau ||beta||_1 (lasso) is added to the summed
# log-likelihood, so a fixed tau is a fixed prior and the shrinkage of every
# prefix fit falls as the prefix grows. On glmnet's mean scale lambda is fixed,
# so tau = m * lambda grows with the prefix size m, and prequential tuning then
# over-shrinks. Precision is the default; mean is there for comparison.
# ------------------------------------------------------------------------------

# Above this many predictors, ridge paths use glmnet instead of Newton fits.
.newton_max_p <- 100L

# First prequential block: twice the parameter count, at least 20, unless that
# exceeds a quarter of the sample (p >> n, Part B); then n / 8, at least 20.
# In Part A and the empirical study the first rule always applies.
.default_n0 <- function(n, p) {
  n0 <- max(20L, 2L * (p + 1L))
  if (n0 > n / 4) n0 <- max(20L, as.integer(ceiling(n / 8)))
  as.integer(n0)
}

# Fits along a grid of sum-scale penalties `taus` on one training set. Returns
# a list of coefficient vectors in grid order. Ridge uses the Newton fits of
# this package (warm-started), lasso and elastic net use glmnet with
# lambda = tau / m. If glmnet stops its path early, the smallest penalty it
# reached stands in for the rest.
.penalty_path <- function(X, y, taus, alpha, cuts = NULL, n_int = 5L) {
  surv <- .is_surv(y)
  # ridge with few predictors: the package's Newton fits; with many (Part B,
  # p >> n) the p x p Hessian is too costly and glmnet takes over, with the
  # same sum-scale penalty (lambda = tau / m)
  if (alpha == 0 && ncol(X) <= .newton_max_p) {
    return(purrr::map(.ridge_path(X, y, taus, cuts, n_int, info = FALSE), "coef"))
  }
  m <- nrow(X)
  o <- order(taus, decreasing = TRUE)
  # small prefixes trigger glmnet's 'dangerous ground' warnings by design
  args <- c(list(X, y, family = if (surv) "cox" else "binomial",
                 alpha = alpha, lambda = taus[o] / m, standardize = FALSE),
            .glmnet_ties(y))
  fit <- tryCatch(suppressWarnings(do.call(glmnet::glmnet, args)),
                  error = function(e) NULL)
  tmpl <- .template(y, cuts, n_int)
  if (is.null(fit)) {
    # degenerate prefix (one class only, or no events): baseline only
    null <- .refit_baseline(X, y, tmpl, rep(0, ncol(X)))
    return(rep(list(null), length(taus)))
  }
  B <- as.matrix(stats::coef(fit))
  cols <- vector("list", length(taus))
  for (i in seq_along(o)) {
    cf <- unname(B[, min(i, ncol(B))])
    cols[[o[i]]] <- if (surv) .refit_baseline(X, y, tmpl, cf) else cf
  }
  cols
}

# Default grid: precisions for ridge, and for lasso/enet a decade range below
# the smallest penalty that zeroes every slope in the full data. That penalty
# is computed from the gradient at beta = 0, as glmnet does internally: the
# lambda[1] that glmnet reports is its sentinel 9.9e35 when the path stops
# after the first value (glmnet 5.2 did so in GUSTO-I samples; amendment A6).
.default_grid <- function(X, y, alpha, n_grid) {
  if (alpha == 0 && ncol(X) > .newton_max_p) return(10^seq(5, -1, length.out = n_grid))
  if (alpha == 0) return(10^seq(4, -2, length.out = n_grid))
  nrow(X) * .lambda_max(X, y, alpha) * 10^seq(0, -3, length.out = n_grid)
}

# glmnet's lambda_max (mean scale, unpenalised intercept or baseline, no
# weights): max |X' r| / (n alpha), with r the residuals of the null model
# (martingale residuals of the null Cox model, Efron ties, for survival).
.lambda_max <- function(X, y, alpha) {
  r <- if (.is_surv(y)) {
    stats::residuals(survival::coxph(y ~ 1, ties = "efron"), type = "martingale")
  } else {
    y - mean(y)
  }
  max(abs(crossprod(X, r))) / (nrow(X) * max(alpha, 1e-3))
}

#' Prequential tuning of a penalty (E1)
#'
#' @param X Standardised predictor matrix.
#' @param y 0/1 outcome or a right-censored [survival::Surv()] object.
#' @param penalty `"ridge"`, `"lasso"` or `"enet"`.
#' @param scale `"precision"` (default, a fixed prior) or `"mean"` (glmnet's
#'   scale, fixed lambda); see proposition P5.
#' @param grid Candidate penalties: precisions `tau` on the precision scale,
#'   glmnet lambdas on the mean scale. By default 25 values on a log scale.
#' @param n_grid Grid length when `grid` is `NULL`.
#' @param alpha Elastic-net mixing; set by `penalty` unless given.
#' @inheritParams preq_code
#' @inheritParams learner_pe
#' @return A list of class `epi_tune`: `table` (one row per candidate with
#'   `L_preq`, `H_train` and `S` in nats), the chosen `grid_value`, the
#'   equivalent precision `tau` at the full sample size, `at_boundary` (the
#'   optimum is a grid end) and `coef`, the full-data fit at the chosen value.
#' @export
epi_tune <- function(X, y, penalty = c("ridge", "lasso", "enet"),
                     scale = c("precision", "mean"), grid = NULL, n_grid = 25L,
                     alpha = NULL, n0 = NULL, r = 2, K = 5L, seed = 1L,
                     cuts = NULL, n_int = 5L) {
  penalty <- match.arg(penalty)
  scale <- match.arg(scale)
  alpha <- alpha %||% c(ridge = 0, lasso = 1, enet = 0.5)[[penalty]]
  X <- as.matrix(X)
  n <- nrow(X)
  if (is.null(grid)) {
    grid <- .default_grid(X, y, alpha, n_grid)
    if (scale == "mean") grid <- grid / n
  }
  tau_at <- function(m) if (scale == "precision") grid else grid * m
  path <- function(Xm, ym) .penalty_path(Xm, ym, tau_at(nrow(Xm)), alpha,
                                         cuts, n_int)

  n0 <- n0 %||% .default_n0(n, ncol(X))
  sched <- block_schedule(n, n0, r)
  orders <- withr::with_seed(seed, purrr::map(seq_len(K), \(k) sample.int(n)))
  first_block <- if (.is_surv(y)) 0 else n0 * log(2)

  code_one <- function(ord) {
    Xo <- X[ord, , drop = FALSE]
    yo <- y[ord]
    total <- numeric(length(grid))
    for (b in seq_len(length(sched) - 1L)) {
      tr <- seq_len(sched[b])
      bl <- (sched[b] + 1L):sched[b + 1L]
      cfs <- path(Xo[tr, , drop = FALSE], yo[tr])
      total <- total + purrr::map_dbl(
        cfs, \(cf) sum(.loss(Xo[bl, , drop = FALSE], yo[bl], cf)))
    }
    total
  }
  L <- first_block + Reduce(`+`, purrr::map(orders, code_one)) / K
  full <- path(X, y)
  H <- purrr::map_dbl(full, \(cf) sum(.loss(X, y, cf)))
  best <- which.min(L)

  structure(list(
    table = tibble::tibble(grid = grid, tau = tau_at(n), L_preq = L,
                           H_train = H, S = L - H),
    grid_value = grid[best], tau = tau_at(n)[best],
    at_boundary = best %in% c(1L, length(grid)),
    coef = full[[best]], penalty = penalty, scale = scale, alpha = alpha,
    n0 = n0, r = r, K = K), class = "epi_tune")
}

#' Learner tuned by prequential coding (E1)
#'
#' Wraps [epi_tune()] so that it can be coded, shrunk, bootstrapped and
#' validated like any other learner.
#'
#' @inheritParams epi_tune
#' @return A learner. The chosen precision is in `attr(, "tau")`.
#' @export
learner_epi_tune <- function(penalty = c("ridge", "lasso", "enet"),
                             scale = c("precision", "mean"), grid = NULL,
                             n_grid = 25L, alpha = NULL, n0 = NULL, r = 2,
                             K = 5L, seed = 1L, cuts = NULL, n_int = 5L) {
  penalty <- match.arg(penalty)
  scale <- match.arg(scale)
  function(X, y) {
    tu <- epi_tune(X, y, penalty = penalty, scale = scale, grid = grid,
                   n_grid = n_grid, alpha = alpha, n0 = n0, r = r, K = K,
                   seed = seed, cuts = cuts, n_int = n_int)
    structure(tu$coef, tau = tu$tau, at_boundary = tu$at_boundary)
  }
}

#' @export
print.epi_tune <- function(x, ...) {
  cat(sprintf("Prequential %s tuning (%s scale), K = %d orderings\n",
              x$penalty, x$scale, x$K))
  cat(sprintf("chosen value %.4g (precision %.4g at n)%s\n", x$grid_value,
              x$tau, if (x$at_boundary) ", at the grid boundary" else ""))
  invisible(x)
}
