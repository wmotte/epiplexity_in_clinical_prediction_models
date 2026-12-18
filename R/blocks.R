# blocks.R
# ------------------------------------------------------------------------------
# Part B: predictor blocks for p >> n. Blocks are estimated from the
# development predictors (k-means on standardised columns), because real data
# have none given. E5 selects blocks by prequential code length: a block enters
# when the drop in final training loss it buys exceeds the epiplexity it adds,
#
#   L(A) - L(A + g) = [H(A) - H(A + g)] - [S(A + g) - S(A)],
#
# that is, by minimising S + H (predictive MDL), never by maximising S.
# Selecting predictors by code length is known (Rissanen 1986; Hansen and Yu
# 2001); the block-level use with E1's precision-scale ridge is what this
# project evaluates (the Part B protocol). Steyerberg (2019, Table 13.1) would
# file it under shrinkage combined with selection, next to the lasso; its
# block-level comparators are the group lasso and principal components.
# ------------------------------------------------------------------------------

#' Estimate predictor blocks
#'
#' Clusters the standardised columns of `X` by k-means into `ceiling(p / size)`
#' blocks, so that strongly correlated predictors share a block.
#'
#' @param X Numeric matrix.
#' @param size Target block size.
#' @param nstart Number of k-means starts.
#' @param seed Seed (the caller's RNG state is restored).
#' @return Integer vector of block labels, one per column, numbered by
#'   decreasing block size.
#' @export
make_blocks <- function(X, size = 50L, nstart = 10L, seed = 1L) {
  X <- scale(as.matrix(X))
  X[!is.finite(X)] <- 0
  G <- max(1L, as.integer(ceiling(ncol(X) / size)))
  if (G == 1L) return(rep(1L, ncol(X)))
  km <- withr::with_seed(seed, stats::kmeans(t(X), centers = G, nstart = nstart,
                                             iter.max = 50L))
  as.integer(factor(km$cluster, levels = order(-tabulate(km$cluster, G))))
}

# Blocks attached to X by the caller, or estimated here.
.blocks_of <- function(X, size = 50L, seed = 1L) {
  attr(X, "blocks") %||% make_blocks(X, size, seed = seed)
}

# Prequential code length of y given the columns `cols` of X, coded by E1
# ridge (minimum over the precision grid plus log(grid size), the two-part
# cost of choosing the precision) or, with no columns, by the intercept or
# baseline alone. Same orderings and first block for every column set, so
# differences between sets are honest gains. Returns L, S, H (nats) and the fit.
.code_length <- function(X, y, cols, n0, K, seed, n_grid, cuts = NULL, n_int = 5L) {
  if (length(cols) == 0L) {
    X0 <- X[, 0, drop = FALSE]
    pq <- preq_code(X0, y, learner_null(cuts, n_int), n0 = n0, K = K, seed = seed)
    return(list(L = pq$L_preq, S = pq$S, H = pq$H_train,
                coef = learner_null(cuts, n_int)(X0, y)))
  }
  et <- epi_tune(X[, cols, drop = FALSE], y, "ridge", n_grid = n_grid, n0 = n0,
                 K = K, seed = seed, cuts = cuts, n_int = n_int)
  best <- which.min(et$table$L_preq)
  list(L = et$table$L_preq[best] + log(n_grid), S = et$table$S[best],
       H = et$table$H_train[best], coef = et$coef, tau = et$tau)
}

#' Block selection by prequential code length (E5)
#'
#' Screens every block by its marginal gain in code length, then adds screened
#' blocks one at a time while the conditional gain, net of the cost of naming
#' the block, stays positive. See the Part B protocol.
#'
#' @param X Standardised predictor matrix.
#' @param y 0/1 outcome or a right-censored [survival::Surv()] object.
#' @param blocks Integer block label per column.
#' @param M Number of screened blocks that go forward.
#' @param K Number of orderings.
#' @param n_grid Length of the precision grid.
#' @param seed Seed for the orderings.
#' @inheritParams learner_pe
#' @return A list: `selected` (block labels, in order of entry), `steps` (one
#'   row per entered block with its gain split into the drop in training loss
#'   `dH` and the epiplexity cost `dS`), `screen` (marginal gains of all
#'   blocks) and `coef`, the E1 ridge fit on the selected columns, mapped back
#'   to all columns.
#' @export
epi_block_select <- function(X, y, blocks, M = 10L, K = 5L, n_grid = 25L,
                             seed = 1L, cuts = NULL, n_int = 5L) {
  X <- as.matrix(X)
  n <- nrow(X)
  n0 <- .default_n0(n, ncol(X))
  ids <- sort(unique(blocks))
  G <- length(ids)
  code <- function(sel) .code_length(X, y, which(blocks %in% sel), n0, K, seed,
                                     n_grid, cuts, n_int)
  empty <- code(integer(0))
  screen <- tibble::tibble(block = ids,
                           gain = purrr::map_dbl(ids, \(g) empty$L - code(g)$L))
  cand <- screen |>
    dplyr::filter(.data$gain > 0) |>
    dplyr::slice_max(.data$gain, n = M, with_ties = FALSE) |>
    dplyr::pull(.data$block)

  sel <- integer(0)
  cur <- empty
  steps <- list()
  repeat {
    left <- setdiff(cand, sel)
    if (length(left) == 0L) break
    trials <- purrr::map(left, \(g) code(c(sel, g)))
    gain <- purrr::map_dbl(trials, \(t) cur$L - t$L) - log(G - length(sel))
    if (max(gain) <= 0) break
    k <- which.max(gain)
    steps[[length(steps) + 1L]] <- tibble::tibble(
      block = left[k], gain = gain[k], dH = cur$H - trials[[k]]$H,
      dS = trials[[k]]$S - cur$S)
    sel <- c(sel, left[k])
    cur <- trials[[k]]
  }
  list(selected = sel, steps = dplyr::bind_rows(steps), screen = screen,
       coef = .expand_coef(cur$coef, which(blocks %in% sel), ncol(X)))
}

#' Learner: E5 block selection followed by E1 ridge
#'
#' Uses the blocks attached to `X` as `attr(X, "blocks")`, or estimates them
#' with [make_blocks()].
#'
#' @inheritParams epi_block_select
#' @param size Block size when blocks are estimated.
#' @return A learner. The coefficients carry the attributes `selected`
#'   (block labels) and `steps`.
#' @export
learner_epi_blocks <- function(M = 10L, K = 5L, n_grid = 25L, size = 50L,
                               seed = 1L, cuts = NULL, n_int = 5L) {
  function(X, y) {
    blocks <- .blocks_of(X, size, seed)
    res <- epi_block_select(X, y, blocks, M = M, K = K, n_grid = n_grid,
                            seed = seed, cuts = cuts, n_int = n_int)
    cf <- res$coef
    attr(cf, "selected") <- res$selected
    attr(cf, "steps") <- res$steps
    cf
  }
}

#' Learner: E1 ridge on k blocks chosen without the epiplexity ranking
#'
#' The comparators of aim B4 (the Part B protocol). They fit the same final
#' model as E5 to the same number of blocks, ranked by univariate association
#' (mean squared univariate score statistic of the block), by variance (first
#' eigenvalue of the block's correlation matrix) or at random.
#'
#' @param rank `"univariate"`, `"variance"` or `"random"`.
#' @param k Number of blocks.
#' @inheritParams learner_epi_blocks
#' @return A learner; the coefficients carry the attribute `selected`.
#' @export
learner_block_subset <- function(rank = c("univariate", "variance", "random"),
                                 k, size = 50L, seed = 1L, cuts = NULL, n_int = 5L) {
  rank <- match.arg(rank)
  function(X, y) {
    X <- as.matrix(X)
    blocks <- .blocks_of(X, size, seed)
    ids <- sort(unique(blocks))
    score <- switch(rank,
      univariate = {
        r <- if (.is_surv(y)) {
          stats::residuals(survival::coxph(y ~ 1, ties = "efron"), type = "martingale")
        } else {
          y - mean(y)
        }
        z2 <- drop(crossprod(scale(X), r))^2 / (sum(r^2) * (nrow(X) - 1))
        purrr::map_dbl(ids, \(g) mean(z2[blocks == g]))
      },
      variance = purrr::map_dbl(ids, \(g) {
        Z <- scale(X[, blocks == g, drop = FALSE])
        Z[!is.finite(Z)] <- 0
        svd(Z, nu = 0, nv = 0)$d[1]^2 / (nrow(X) - 1)
      }),
      random = withr::with_seed(seed, stats::runif(length(ids))))
    sel <- ids[order(score, decreasing = TRUE)][seq_len(min(k, length(ids)))]
    cols <- which(blocks %in% sel)
    if (length(cols) == 0L) {
      cf <- learner_null(cuts, n_int)(X[, 0, drop = FALSE], y)
    } else {
      cf <- learner_epi_tune("ridge", seed = seed, cuts = cuts, n_int = n_int)(
        X[, cols, drop = FALSE], y)
    }
    cf <- .expand_coef(cf, cols, ncol(X))
    attr(cf, "selected") <- if (length(cols)) sel else integer(0)
    cf
  }
}

#' Learner: group lasso on the blocks, tuned by cross-validation
#'
#' [grpreg::cv.grpreg()] (logistic) or [grpreg::cv.grpsurv()] (Cox) with the
#' group lasso penalty at the CV minimum. Cox fits get a piecewise-exponential
#' baseline refitted with the linear predictor as offset.
#'
#' @param nfolds Number of folds.
#' @inheritParams learner_epi_blocks
#' @return A learner; the coefficients carry the attribute `selected`.
#' @export
learner_grlasso_cv <- function(nfolds = 10L, size = 50L, seed = 1L, cuts = NULL,
                               n_int = 5L) {
  rlang::check_installed("grpreg")
  function(X, y) {
    X <- as.matrix(X)
    blocks <- .blocks_of(X, size, seed)
    if (.is_surv(y)) {
      cv <- grpreg::cv.grpsurv(X, y, group = blocks, penalty = "grLasso",
                               nfolds = nfolds, seed = seed)
      beta <- unname(stats::coef(cv))
      cf <- .refit_baseline(X, y, .template(y, cuts, n_int), beta)
    } else {
      cv <- grpreg::cv.grpreg(X, y, group = blocks, penalty = "grLasso",
                              family = "binomial", nfolds = nfolds, seed = seed)
      cf <- unname(stats::coef(cv))
    }
    attr(cf, "selected") <- sort(unique(blocks[.beta(cf) != 0]))
    cf
  }
}

#' Learner: principal components regression, components chosen by CV
#'
#' Chooses the number of components from `ks` by `nfolds`-fold cross-validated
#' loss (log-loss, or the piecewise-exponential loss for survival), with the
#' components recomputed in every training fold, and then fits
#' [learner_pca()] with that number to all data.
#'
#' @param ks Candidate numbers of components.
#' @param nfolds Number of folds.
#' @param seed Seed for the fold split.
#' @inheritParams learner_heuristic
#' @return A learner; the coefficients carry the attribute `k`.
#' @export
learner_pca_cv <- function(ks = c(1, 2, 3, 5, 8, 13, 20), nfolds = 10L, seed = 1L,
                           base = learner_ml()) {
  function(X, y) {
    X <- as.matrix(X)
    n <- nrow(X)
    folds <- withr::with_seed(seed, sample(rep_len(seq_len(nfolds), n)))
    cv_loss <- purrr::map(seq_len(nfolds), function(f) {
      tr <- folds != f
      Xtr <- X[tr, , drop = FALSE]
      mu <- colMeans(Xtr)
      Xc <- sweep(Xtr, 2, mu)
      kmax <- min(max(ks), ncol(X), sum(tr) - 2L)
      V <- svd(Xc, nu = 0, nv = kmax)$v
      purrr::map_dbl(ks, function(k) {
        if (k > kmax) return(NA_real_)
        Vk <- V[, seq_len(k), drop = FALSE]
        cz <- tryCatch(base(Xc %*% Vk, y[tr]), error = function(e) NULL)
        if (is.null(cz)) return(NA_real_)
        # slopes on the original predictors, baseline refitted on the fold
        cf <- .refit_baseline(Xtr, y[tr], cz, drop(Vk %*% .beta(cz)))
        sum(.loss(X[!tr, , drop = FALSE], y[!tr], cf))
      })
    })
    total <- Reduce(`+`, cv_loss)
    k <- ks[which.min(total)]
    structure(learner_pca(k, base)(X, y), k = k)
  }
}
