# impute.R
# ------------------------------------------------------------------------------
# Part B preprocessing that a deployed model can repeat for one new patient:
# every step is fitted on the development data and then applied unchanged.
# Two imputation strategies (the Part B protocol, I1 and I2):
#   I1  development medians, plus one indicator per block with the share of
#       that block's values that were missing (Sisk et al. 2023 compare such
#       indicators for prediction at deployment);
#   I2  a rank-r approximation of the standardised development matrix, fitted
#       by iterated truncated SVD; a patient's missing values are filled from
#       the scores that best fit their observed values.
# Regularised multiple imputation (mice) does not scale to p = 5000 and needs
# a refit per new patient, so it is not used here.
# ------------------------------------------------------------------------------

#' Fit a low-rank imputer
#'
#' @param X Numeric matrix with missing values.
#' @param rank Rank of the approximation.
#' @param iter Number of SVD iterations.
#' @param ridge Ridge added when scores are fitted to a patient's observed
#'   values.
#' @return A function that takes a matrix with the same columns and returns it
#'   with missing values filled.
#' @export
fit_lowrank_imputer <- function(X, rank = 10L, iter = 20L, ridge = 1e-3) {
  X <- as.matrix(X)
  mu <- colMeans(X, na.rm = TRUE)
  sdv <- apply(X, 2, stats::sd, na.rm = TRUE)
  sdv[!is.finite(sdv) | sdv == 0] <- 1
  Z <- sweep(sweep(X, 2, mu), 2, sdv, "/")
  miss <- is.na(Z)
  Z[miss] <- 0
  r <- min(rank, nrow(Z) - 1L, ncol(Z) - 1L)
  for (it in seq_len(iter)) {
    s <- svd(Z, nu = r, nv = r)
    Zhat <- s$u %*% (s$d[seq_len(r)] * t(s$v))
    Z[miss] <- Zhat[miss]
  }
  V <- s$v
  function(Xnew) {
    Xnew <- as.matrix(Xnew)
    Zn <- sweep(sweep(Xnew, 2, mu), 2, sdv, "/")
    for (i in which(rowSums(is.na(Zn)) > 0)) {
      o <- !is.na(Zn[i, ])
      Vo <- V[o, , drop = FALSE]
      a <- solve(crossprod(Vo) + diag(ridge, r), crossprod(Vo, Zn[i, o]))
      Zn[i, !o] <- drop(V[!o, , drop = FALSE] %*% a)
    }
    sweep(sweep(Zn, 2, sdv, "*"), 2, mu, "+")
  }
}

#' Preprocess development and validation predictors for block methods
#'
#' Fits, on the development matrix only: imputation (none, I1 median plus
#' block indicators, or I2 low-rank), standardisation and the estimated block
#' partition. Applies the same steps to each validation matrix.
#'
#' @param X_dev Development predictors (may contain `NA`).
#' @param X_val A named list of validation matrices with the same columns.
#' @param imputation `"none"`, `"median"` (I1) or `"lowrank"` (I2).
#' @param size Target block size for [make_blocks()].
#' @param seed Seed for the block estimation.
#' @return A list with `dev` (standardised, with `attr(, "blocks")`), `val`
#'   (list of matrices with the same columns), `blocks` and `n_indicators`.
#' @export
prepare_blocks <- function(X_dev, X_val, imputation = c("none", "median", "lowrank"),
                           size = 50L, seed = 1L) {
  imputation <- match.arg(imputation)
  X_dev <- as.matrix(X_dev)
  p <- ncol(X_dev)
  fill <- switch(imputation,
    none = identity,
    median = {
      med <- apply(X_dev, 2, stats::median, na.rm = TRUE)
      med[!is.finite(med)] <- 0
      function(M) {
        idx <- which(is.na(M), arr.ind = TRUE)
        M[idx] <- med[idx[, 2]]
        M
      }
    },
    lowrank = fit_lowrank_imputer(X_dev))
  D <- fill(X_dev)
  ctr <- colMeans(D)
  sdv <- apply(D, 2, stats::sd)
  sdv[!is.finite(sdv) | sdv == 0] <- 1
  stdz <- function(M) sweep(sweep(M, 2, ctr), 2, sdv, "/")
  blocks <- make_blocks(stdz(D), size, seed = seed)

  # I1: share of each block's values missing, as extra columns in that block;
  # indicator columns constant in the development data are dropped
  ind_fun <- NULL
  if (imputation == "median") {
    ids <- sort(unique(blocks))
    share <- function(M) {
      vapply(ids, \(g) rowMeans(is.na(M[, blocks == g, drop = FALSE])), numeric(nrow(M)))
    }
    S <- matrix(share(X_dev), nrow(X_dev))
    keep <- apply(S, 2, stats::sd) > 0
    s_ctr <- colMeans(S)[keep]
    s_sd <- apply(S, 2, stats::sd)[keep]
    ind_fun <- function(M) {
      Sm <- matrix(share(M), nrow(M))[, keep, drop = FALSE]
      sweep(sweep(Sm, 2, s_ctr), 2, s_sd, "/")
    }
    ind_blocks <- ids[keep]
  }
  build <- function(M) {
    out <- stdz(fill(as.matrix(M)))
    if (!is.null(ind_fun)) out <- cbind(out, ind_fun(as.matrix(M)))
    out
  }
  all_blocks <- if (is.null(ind_fun)) blocks else c(blocks, ind_blocks)
  dev <- build(X_dev)
  attr(dev, "blocks") <- all_blocks
  list(dev = dev, val = purrr::map(X_val, build), blocks = all_blocks,
       n_indicators = length(all_blocks) - p)
}
