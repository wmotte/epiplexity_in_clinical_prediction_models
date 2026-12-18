# preq.R
# ------------------------------------------------------------------------------
# Prequential (predictive MDL) code length and the epiplexity estimates built
# on it, for binary and survival outcomes (family.R). Finzi et al. (2026, eq. 8) estimate epiplexity as
# the area under the learning curve above the final training loss:
#
#   S = sum_i [ l_i(theta_{<i}) - l_i(theta_n) ].
#
# We code in blocks whose size grows geometrically (ratio r): the model is
# refitted at the start of each block and frozen within it. The first n0
# observations get the same code for every learner, so it cancels when two
# learners are compared: the uniform code (log 2 nats each) for a binary
# outcome. A survival time has no natural uniform code, so there the first
# block is left out (cost 0). L_preq and S for survival are then defined up to
# that common constant, which does not touch differences between learners,
# slopes of S(m) or penalty choices.
#
# Units: nats internally; bits = nats / log(2).
# ------------------------------------------------------------------------------

#' Block schedule for prequential coding
#'
#' @param n Sample size.
#' @param n0 Size of the first block (coded with the uniform code).
#' @param r Growth ratio of the block boundaries.
#' @return Integer vector of block boundaries `n0 < m_1 < ... < n`.
#' @export
block_schedule <- function(n, n0, r = 2) {
  stopifnot(n0 < n, r > 1)
  m <- n0
  while (utils::tail(m, 1) < n) m <- c(m, min(n, ceiling(utils::tail(m, 1) * r)))
  # merge a final sliver smaller than half the previous block into it
  k <- length(m)
  if (k > 2 && (m[k] - m[k - 1]) < 0.5 * (m[k - 1] - m[k - 2])) m <- m[-(k - 1)]
  as.integer(m)
}

# Bernoulli log-loss in nats, per observation, with probabilities clipped.
.logloss <- function(y, eta) {
  p <- pmin(pmax(stats::plogis(eta), 1e-12), 1 - 1e-12)
  -(y * log(p) + (1 - y) * log(1 - p))
}

.eta <- function(X, coef) drop(cbind(1, X) %*% coef)

#' Prequential code length and epiplexity of a learner
#'
#' Codes the outcomes block by block, averaged over `K` random orderings. Each
#' block is predicted by the learner fitted to all earlier observations, so the
#' block losses are honest out-of-sample losses at known training sizes. Along
#' the way the training loss of each prefix fit is stored, which gives the
#' epiplexity curve `S(m)` at every block boundary.
#'
#' @param X Numeric matrix of standardised predictors (no intercept column).
#' @param y 0/1 outcome vector or a right-censored [survival::Surv()] object.
#' @param learner A learner, see [learner_ml()].
#' @param n0 First block size. Defaults to `max(20, 2 * (ncol(X) + 1))`, or to
#'   `max(20, n / 8)` when that would exceed a quarter of the sample.
#' @param r Block growth ratio.
#' @param K Number of random orderings.
#' @param seed Seed for the orderings (the caller's RNG state is restored).
#' @return A list of class `preq` with `blocks` (one row per ordering x block),
#'   `curve` (S(m) per ordering and boundary), and the scalars `L_preq`,
#'   `H_train`, `S` (nats, averaged over orderings), `n`, `p`, `fallbacks`.
#' @export
preq_code <- function(X, y, learner, n0 = NULL, r = 2, K = 1L, seed = 1L) {
  X <- as.matrix(X)
  n <- nrow(X)
  n0 <- n0 %||% .default_n0(n, ncol(X))
  sched <- block_schedule(n, n0, r)
  orders <- withr::with_seed(seed, purrr::map(seq_len(K), \(k) sample.int(n)))

  coef_n <- learner(X, y)
  H_train <- sum(.loss(X, y, coef_n))
  first_block <- if (.is_surv(y)) 0 else n0 * log(2)

  one_order <- function(ord, k) {
    Xo <- X[ord, , drop = FALSE]
    yo <- y[ord]
    nb <- length(sched) - 1L
    rows <- vector("list", nb)
    fallbacks <- 0L
    for (b in seq_len(nb)) {
      m <- sched[b]
      idx_tr <- seq_len(m)
      idx_bl <- (m + 1L):sched[b + 1L]
      coef <- learner(Xo[idx_tr, , drop = FALSE], yo[idx_tr])
      fallbacks <- fallbacks + isTRUE(attr(coef, "fallback"))
      rows[[b]] <- tibble::tibble(
        order = k, block = b, m_train = m, m_end = sched[b + 1L],
        n_block = length(idx_bl),
        loss_sum = sum(.loss(Xo[idx_bl, , drop = FALSE], yo[idx_bl], coef)),
        final_sum = sum(.loss(Xo[idx_bl, , drop = FALSE], yo[idx_bl], coef_n)),
        train_loss = sum(.loss(Xo[idx_tr, , drop = FALSE], yo[idx_tr], coef)))
    }
    out <- dplyr::bind_rows(rows)
    attr(out, "fallbacks") <- fallbacks
    out
  }

  per_order <- purrr::imap(orders, \(ord, k) one_order(ord, k))
  blocks <- dplyr::bind_rows(per_order) |>
    dplyr::mutate(loss_mean = .data$loss_sum / .data$n_block,
                  excess_mean = (.data$loss_sum - .data$final_sum) / .data$n_block)

  # S(m) at each boundary: uniform first block + block losses up to m, minus the
  # training loss of the fit on the first m observations (that fit is the one
  # used to code the next block; the last boundary uses the full-data fit).
  curve <- blocks |>
    dplyr::group_by(.data$order) |>
    dplyr::mutate(L_cum = first_block + cumsum(.data$loss_sum),
                  m = .data$m_end,
                  train_next = dplyr::lead(.data$train_loss, default = H_train),
                  S = .data$L_cum - .data$train_next) |>
    dplyr::ungroup() |>
    dplyr::select("order", "m", "L_cum", "S")

  L_preq <- first_block + mean(tapply(blocks$loss_sum, blocks$order, sum))
  structure(list(blocks = blocks, curve = curve, L_preq = L_preq,
                 H_train = H_train, S = L_preq - H_train, coef = coef_n,
                 n = n, p = ncol(X), n0 = n0, r = r, K = K,
                 fallbacks = sum(purrr::map_int(per_order, \(d) attr(d, "fallbacks")))),
            class = "preq")
}

#' Epiplexity effective degrees of freedom
#'
#' Two estimators of the learner's effective degrees of freedom at the scale of
#' the largest blocks:
#'
#' * `df_lc`, the learning-curve estimator: for each block, the mean of the
#'   area terms `l_i(theta_m) - l_i(theta_n)` of Finzi's eq. 8 (block loss
#'   minus the final model's loss on the same observations) is regressed on
#'   `1 / m_train` (weights = block sizes) over the last `n_last` blocks, and
#'   `df_lc = 2 * slope`. Under the expansion `E loss(m) = R* + c / m` the
#'   slope is `c`, and `2c` equals the dimension `p` for a regular model fitted
#'   by maximum likelihood (Rissanen 1986). Pairing each block with the final
#'   model on the same observations removes most between-observation noise.
#' * `df_naive`, twice the slope of `S(m)` against `log m` over the same range,
#'   the direct reading of "epiplexity grows as (p/2) log n". Because the model
#'   is frozen within a block, this overstates `2c` by the factor
#'   `(r - 1) / log(r)` (proposition P4); `df_naive_corrected` removes it.
#'
#' * `df_last`, from the last block alone: its mean area term estimates
#'   `c (1 / m + 1 / n)`, the out-of-sample excess of the prefix fit plus the
#'   in-sample optimism of the final fit, so `df_last = 2 * excess /
#'   (1 / m + 1 / n)`. It uses the largest prefix only, where the expansion is
#'   most accurate, at the price of more noise (Phase 1 pilot variant of E2).
#'
#' When `reference` is given (normally the intercept-only learner coded with the
#' same orderings), its degrees of freedom are subtracted.
#'
#' @param pq A `preq` object.
#' @param reference Optional `preq` object for the reference learner.
#' @param n_last Number of final blocks used.
#' @return A named numeric vector.
#' @export
epi_df <- function(pq, reference = NULL, n_last = 3L) {
  one <- function(obj) {
    agg <- obj$blocks |>
      dplyr::group_by(.data$block, .data$m_train) |>
      dplyr::summarise(excess = sum(.data$loss_sum - .data$final_sum) /
                         sum(.data$n_block),
                       w = sum(.data$n_block), .groups = "drop") |>
      dplyr::slice_tail(n = n_last)
    slope_lc <- stats::coef(stats::lm(excess ~ I(1 / m_train), data = agg,
                                      weights = agg$w))[2]
    cur <- obj$curve |>
      dplyr::group_by(.data$m) |>
      dplyr::summarise(S = mean(.data$S), .groups = "drop") |>
      dplyr::slice_tail(n = n_last)
    slope_s <- stats::coef(stats::lm(S ~ log(m), data = cur))[2]
    last <- utils::tail(agg, 1)
    df_last <- 2 * last$excess / (1 / last$m_train + 1 / obj$n)
    c(df_lc = 2 * unname(slope_lc), df_naive = 2 * unname(slope_s),
      df_last = unname(df_last))
  }
  out <- one(pq)
  if (!is.null(reference)) out <- out - one(reference)
  c(out, df_naive_corrected = unname(out["df_naive"]) * log(pq$r) / (pq$r - 1))
}
