# dgm_blocks.R
# ------------------------------------------------------------------------------
# Part B data-generating mechanism: p predictors in blocks
# of 50 that share one latent factor each. Blocks 1-3 carry the signal
# (within-block correlation 0.5), blocks 4-5 are high-correlation traps
# without signal (0.9, so they lead the principal components), the rest are
# ordinary noise blocks (0.3). Block 6 is never missing and drives MAR.
# ------------------------------------------------------------------------------

#' Block design for the Part B simulation
#'
#' @param p Number of predictors (a multiple of `size`).
#' @param signal `"sparse"` (five non-zero effects in each signal block),
#'   `"distributed"` (all predictors of the signal blocks) or `"null"`.
#' @param size Block size.
#' @return A list: `block` (true block per column), `rho` (within-block
#'   correlation per block), `shape` (relative effects, length p), `signal`
#'   (the signal blocks), `trap` (the trap blocks), `anchor` (the MAR driver).
#' @export
block_design <- function(p, signal = c("sparse", "distributed", "null"), size = 50L) {
  signal <- match.arg(signal)
  stopifnot(p %% size == 0, p / size >= 6)
  G <- p %/% size
  block <- rep(seq_len(G), each = size)
  rho <- rep(0.3, G)
  rho[1:3] <- 0.5
  rho[4:5] <- 0.9
  within <- rep(seq_len(size), G)
  shape <- switch(signal,
    sparse = as.numeric(block <= 3 & within <= 5),
    distributed = as.numeric(block <= 3),
    null = rep(0, p))
  list(block = block, rho = rho, shape = shape, signal = 1:3, trap = 4:5,
       anchor = 6L, size = size, p = p)
}

# Equicorrelated blocks: x = sqrt(rho) f + sqrt(1 - rho) e, unit variance.
.draw_blocks <- function(n, design, cols = seq_len(design$p)) {
  blocks <- design$block[cols]
  ids <- unique(blocks)
  f <- matrix(stats::rnorm(n * length(ids)), n, length(ids))
  r <- design$rho[blocks]
  fi <- f[, match(blocks, ids), drop = FALSE]
  sweep(fi, 2, sqrt(r), "*") +
    sweep(matrix(stats::rnorm(n * length(cols)), n, length(cols)), 2, sqrt(1 - r), "*")
}

#' Coefficients and intercept for a Part B scenario
#'
#' Scales the effect pattern of `design` to concordance `c_target` and sets
#' the intercept for prevalence `prev`, on a reference sample of the signal
#' columns only (the others do not enter the true linear predictor).
#'
#' @param design From [block_design()].
#' @inheritParams dgm_logistic
#' @return A list with `beta` and `alpha`.
#' @export
dgm_blocks <- function(design, prev = 0.3, c_target = 0.8, n_ref = 1e5, seed = 1L) {
  cols <- which(design$shape != 0)
  if (length(cols) == 0L) {
    return(list(beta = rep(0, design$p), alpha = stats::qlogis(prev)))
  }
  Z <- withr::with_seed(seed, .draw_blocks(n_ref, design, cols))
  shape <- design$shape[cols]
  truth <- function(k) {
    lp <- drop(Z %*% (k * shape))
    a <- .calibrate_intercept(lp, prev)
    list(lp = lp, alpha = a, risk = stats::plogis(a + lp))
  }
  k <- stats::uniroot(function(k) {
    t <- truth(k)
    expected_c(t$lp, t$risk) - c_target
  }, c(1e-4, 5), tol = 1e-6)$root
  list(beta = k * design$shape, alpha = truth(k)$alpha)
}

#' Simulate Part B data
#'
#' @param n Sample size.
#' @param design From [block_design()].
#' @param beta,alpha From [dgm_blocks()].
#' @param family `"binary"` or `"surv"`. For survival, `alpha` is ignored and
#'   the Weibull arguments of [sim_cox()] apply.
#' @param shape,rate,cens_rate Weibull baseline and the rate of exponential
#'   random censoring (survival only; see [cens_rate_blocks()]).
#' @param t_admin Administrative censoring time (survival only).
#' @return A list with `X`, `y`, and `risk` (binary) or `lp` (survival).
#' @export
sim_blocks <- function(n, design, beta, alpha = 0, family = c("binary", "surv"),
                       shape = 1.5, rate = 0.1, cens_rate = 0, t_admin = Inf) {
  family <- match.arg(family)
  X <- .draw_blocks(n, design)
  lp <- drop(X %*% beta)
  if (family == "binary") {
    risk <- stats::plogis(alpha + lp)
    return(list(X = X, y = stats::rbinom(n, 1, risk), risk = risk))
  }
  t_ev <- (-log(stats::runif(n)) / (rate * exp(lp)))^(1 / shape)
  t_c <- if (cens_rate > 0) stats::rexp(n, cens_rate) else rep(Inf, n)
  t_obs <- pmin(t_ev, t_c, t_admin)
  list(X = X, y = survival::Surv(t_obs, as.integer(t_ev <= pmin(t_c, t_admin))),
       lp = lp)
}

#' Rate of random censoring for a target censored share
#'
#' @inheritParams sim_blocks
#' @param cens Target share censored by the random process.
#' @param n_ref,seed Reference sample.
#' @return Scalar rate.
#' @export
cens_rate_blocks <- function(design, beta, cens = 0.3, shape = 1.5, rate = 0.1,
                             n_ref = 2e4, seed = 2L) {
  cols <- which(beta != 0)
  lp <- if (length(cols)) {
    drop(withr::with_seed(seed, .draw_blocks(n_ref, design, cols)) %*% beta[cols])
  } else {
    rep(0, n_ref)
  }
  t_cal <- withr::with_seed(seed + 1L,
                            (-log(stats::runif(n_ref)) / (rate * exp(lp)))^(1 / shape))
  stats::uniroot(\(cr) mean(1 - exp(-cr * t_cal)) - cens, c(1e-8, 1e4), tol = 1e-10)$root
}

#' Make predictor values missing
#'
#' MCAR: every value outside the anchor block is missing with probability `q`.
#' MAR: with probability `q * 2 * pnorm(z)`, where `z` is the patient's
#' standardised mean of the anchor block, so the average rate stays `q`.
#'
#' @param X Complete predictor matrix.
#' @param design From [block_design()].
#' @param mechanism `"MCAR"` or `"MAR"`.
#' @param q Average share missing (at most 0.5).
#' @return `X` with `NA`s.
#' @export
add_missing <- function(X, design, mechanism = c("MCAR", "MAR"), q) {
  mechanism <- match.arg(mechanism)
  stopifnot(q <= 0.5)
  if (q == 0) return(X)
  anchor <- design$block == design$anchor
  prob <- if (mechanism == "MCAR") {
    rep(q, nrow(X))
  } else {
    a <- rowMeans(X[, anchor, drop = FALSE])
    rho <- design$rho[design$anchor]
    z <- a / sqrt(rho + (1 - rho) / sum(anchor))
    q * 2 * stats::pnorm(z)
  }
  M <- matrix(stats::runif(length(X)), nrow(X)) < prob
  M[, anchor] <- FALSE
  X[M] <- NA
  X
}
