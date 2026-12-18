# comparators.R
# ------------------------------------------------------------------------------
# Shrinkage methods as learners, grouped as in Steyerberg (2019, Table 13.1):
#
#   after estimation    heuristic factor, bootstrap factor, epiplexity factor
#                       (E2, a diagnostic since Phase 1)
#   during estimation   ridge tuned by AIC_pen, by cross-validation or by the
#                       Bayesian evidence (E3), Firth
#   with selection      lasso and elastic net tuned by cross-validation
#   dimension reduction principal components, then regression on the scores
#
# The prequential tuner E1 is in tune.R. Every learner returns coefficients on
# the scale of the supplied predictors, c(baseline, beta), so that coding,
# shrinkage and validation treat them alike. Learners take binary or survival
# outcomes unless their help page says otherwise.
# ------------------------------------------------------------------------------

# ---- Shrinkage after estimation ----------------------------------------------

#' Heuristic uniform shrinkage
#'
#' Fits `base`, then multiplies the slopes by
#' `s = (chi2 - df) / chi2` (van Houwelingen and le Cessie 1990; Steyerberg
#' 2019, p.249) and refits the baseline.
#'
#' @param base Base learner, by default maximum likelihood.
#' @param df Degrees of freedom charged; by default the number of candidate
#'   predictors, which includes any selection inside `base`.
#' @return A learner. The factor is stored in `attr(, "shrinkage")`.
#' @export
learner_heuristic <- function(base = learner_ml(), df = NULL) {
  function(X, y) {
    cf <- base(X, y)
    s <- shrink_factor(lr_chisq(X, y, cf), df %||% ncol(as.matrix(X)))
    structure(apply_shrinkage(X, y, cf, s), shrinkage = s)
  }
}

#' Bootstrap uniform shrinkage
#'
#' Fits `base`, then shrinks its slopes by [boot_shrinkage()], with every
#' step of `base` (selection included) repeated in each bootstrap sample.
#'
#' @inheritParams learner_heuristic
#' @inheritParams boot_shrinkage
#' @inherit learner_heuristic return
#' @export
learner_bootshrink <- function(base = learner_ml(), B = 200L, seed = 1L) {
  function(X, y) {
    cf <- base(X, y)
    s <- min(1, boot_shrinkage(X, y, base, B = B, seed = seed))
    structure(apply_shrinkage(X, y, cf, s), shrinkage = s)
  }
}

#' Epiplexity uniform shrinkage (E2)
#'
#' The heuristic factor with the degrees of freedom replaced by the
#' epiplexity estimate from [epi_df()], relative to `null` coded with the same
#' orderings. Phase 1 found this factor dominated by the heuristic and the
#' bootstrap in small samples, and too strong on top of a penalised learner
#' (propositions P3 and P6). It is kept as a diagnostic.
#'
#' @inheritParams learner_heuristic
#' @param null Reference learner (baseline only).
#' @param estimator Which element of [epi_df()] to use.
#' @inheritParams preq_code
#' @inherit learner_heuristic return
#' @export
learner_epi_shrink <- function(base = learner_ml(), null = learner_null(),
                               estimator = "df_naive_corrected", n0 = NULL,
                               r = 2, K = 5L, seed = 1L) {
  function(X, y) {
    pq <- preq_code(X, y, base, n0 = n0, r = r, K = K, seed = seed)
    pq0 <- preq_code(X, y, null, n0 = n0, r = r, K = K, seed = seed)
    df <- unname(epi_df(pq, pq0)[estimator])
    s <- shrink_factor(lr_chisq(X, y, pq$coef), df)
    structure(apply_shrinkage(X, y, pq$coef, s), shrinkage = s, df = df)
  }
}

# ---- Shrinkage during estimation ---------------------------------------------

# Ridge fits along a grid of precisions, warm-started from the largest. Returns
# the list of fits in grid order.
.ridge_path <- function(X, y, taus, cuts = NULL, n_int = 5L, info = TRUE) {
  cu <- if (.is_surv(y)) cuts %||% pe_cuts(y, n_int) else NULL
  fits <- vector("list", length(taus))
  start <- NULL
  for (i in order(taus, decreasing = TRUE)) {
    fits[[i]] <- .fit_pen(X, y, taus[i], start = start, cuts = cu, info = info)
    start <- fits[[i]]$coef
  }
  fits
}

#' Ridge tuned by penalised AIC
#'
#' Chooses the precision `tau` that maximises
#' `AIC_pen = chi2 - 2 * df_eff`, with `chi2` the likelihood-ratio statistic
#' of the penalised fit and `df_eff = trace[I(beta) cov(beta)]` (Steyerberg
#' 2019, p.252-253; the criterion of `rms::pentrace()` with `which = "aic"`).
#'
#' @param grid Precisions to search.
#' @inheritParams learner_pe
#' @return A learner. The chosen precision is in `attr(, "tau")`.
#' @export
learner_ridge_aic <- function(grid = 10^seq(-2, 4, length.out = 49),
                              cuts = NULL, n_int = 5L) {
  function(X, y) {
    fits <- .ridge_path(X, y, grid, cuts, n_int)
    aic <- purrr::map_dbl(fits, \(f) lr_chisq(X, y, f$coef) - 2 * .eff_df(f))
    best <- which.max(aic)
    structure(fits[[best]]$coef, tau = grid[best], df = .eff_df(fits[[best]]))
  }
}

#' Ridge tuned by the Bayesian evidence (E3)
#'
#' A Gaussian prior with precision `tau` on each standardised slope, with
#' `tau` chosen by maximising the Laplace-approximate marginal likelihood
#' (`mgcv::gam(..., paraPen, method = "ML")`). The evidence is the prequential
#' code length of the Bayesian mixture, the same for every ordering, so E3 is
#' the order-free form of prequential tuning on the precision scale (E1;
#' Fong and Holmes 2020). Survival outcomes are fitted as a Poisson model on
#' the piecewise-exponential split data.
#'
#' @inheritParams learner_pe
#' @return A learner. The chosen precision is in `attr(, "tau")`.
#' @export
learner_evidence_ridge <- function(cuts = NULL, n_int = 5L) {
  function(X, y) {
    X <- as.matrix(X)
    p <- ncol(X)
    pp <- list(X = list(diag(p)))
    if (!.is_surv(y)) {
      fit <- mgcv::gam(y ~ X, family = stats::binomial(), paraPen = pp,
                       method = "ML", data = list(y = y, X = X))
      return(structure(unname(stats::coef(fit)), tau = unname(fit$sp)))
    }
    cu <- cuts %||% pe_cuts(y, n_int)
    E <- .pe_exposure(y[, "time"], cu)
    jj <- .pe_interval(y[, "time"], cu)
    long <- which(E > 0, arr.ind = TRUE)
    ev <- as.numeric(y[long[, 1], "status"] == 1 & jj[long[, 1]] == long[, 2])
    dat <- list(ev = ev, iv = factor(long[, 2], levels = seq_along(cu)),
                Xl = X[long[, 1], , drop = FALSE], off = log(E[long]))
    fit <- mgcv::gam(ev ~ 0 + iv + Xl + offset(off), family = stats::poisson(),
                     paraPen = list(Xl = list(diag(p))), method = "ML",
                     data = dat, drop.unused.levels = FALSE)
    structure(unname(stats::coef(fit)), cuts = cu, tau = unname(fit$sp))
  }
}

#' Firth's penalised likelihood
#'
#' Jeffreys-prior penalty (Firth 1993; Heinze and Schemper 2002), fitted by
#' [logistf::logistf()], whose Newton steps with step halving also converge
#' when a binary predictor is present in a single patient. brglm2's
#' quasi-Fisher scoring, used before, diverged there (IST subsamples; see
#' the simulation protocol, amendment A5). Binary outcomes only. With `flic = TRUE`
#' the intercept is refitted with the slopes held fixed (Puhr et al. 2017),
#' which removes the bias of Firth's method towards a mean risk of one half. A
#' fit that does not converge is an error.
#'
#' @param flic Refit the intercept after estimation.
#' @param maxit Maximum number of iterations.
#' @return A learner.
#' @export
learner_firth <- function(flic = FALSE, maxit = 100L) {
  rlang::check_installed("logistf")
  function(X, y) {
    if (.is_surv(y)) stop("learner_firth() takes binary outcomes only.")
    X <- unname(as.matrix(X))
    fit <- logistf::logistf(y ~ X, pl = FALSE, alpha = 0.05,
                            control = logistf::logistf.control(maxit = maxit),
                            plcontrol = logistf::logistpl.control(maxit = maxit))
    if (fit$iter[1] >= maxit) stop("Firth fit did not converge", call. = FALSE)
    cf <- unname(stats::coef(fit))
    if (flic) cf <- .refit_baseline(X, y, cf, cf[-1])
    cf
  }
}

# ---- Selection ---------------------------------------------------------------

#' Backward elimination by Wald tests
#'
#' Starts from the full maximum likelihood model and repeatedly drops the
#' predictor with the largest Wald p-value above `p_out`, refitting each time.
#' `p_out = 0.157` is selection by AIC for one-df predictors (Steyerberg 2019,
#' Ch 11). The search is part of the learner, so bootstrap shrinkage repeats
#' it and the heuristic factor charges the candidate df by default.
#'
#' @param p_out Exit threshold for the Wald p-value.
#' @inheritParams learner_pe
#' @return A learner. Dropped predictors get slope 0.
#' @export
learner_backward <- function(p_out = 0.157, cuts = NULL, n_int = 5L) {
  function(X, y) {
    X <- as.matrix(X)
    cu <- if (.is_surv(y)) cuts %||% pe_cuts(y, n_int) else NULL
    keep <- seq_len(ncol(X))
    repeat {
      fit <- .fit_pen(X[, keep, drop = FALSE], y, 0, cuts = cu)
      if (!length(keep)) break
      nb <- .n_base(fit$coef)
      se <- sqrt(diag(solve(fit$hess)))[-seq_len(nb)]
      pv <- 2 * stats::pnorm(-abs(.beta(fit$coef) / se))
      if (!fit$converged || max(pv) <= p_out) break
      keep <- keep[-which.max(pv)]
    }
    beta <- rep(0, ncol(X))
    beta[keep] <- .beta(fit$coef)
    tmpl <- if (is.null(cu)) numeric(0) else structure(numeric(0), cuts = cu)
    structure(.refit_baseline(X, y, tmpl, beta), kept = keep)
  }
}

# ---- Shrinkage with selection (glmnet) ---------------------------------------

#' Penalised regression tuned by cross-validation (glmnet)
#'
#' Elastic-net family with mixing `alpha` (0 ridge, 1 lasso), penalty chosen
#' by `glmnet::cv.glmnet()` on deviance. Predictors are used as given
#' (`standardize = FALSE`; standardise them beforehand). For survival the
#' slopes come from the penalised partial likelihood and the baseline hazards
#' are then fitted with the linear predictor as offset.
#'
#' @param alpha Elastic-net mixing parameter.
#' @param s `"lambda.min"` or `"lambda.1se"`.
#' @param nfolds Number of folds (reduced when events are scarce).
#' @param seed Seed for the fold assignment (the caller's RNG state is
#'   restored).
#' @inheritParams learner_pe
#' @return A learner. The chosen penalty, on glmnet's mean scale, is in
#'   `attr(, "lambda")`.
#' @export
learner_glmnet_cv <- function(alpha = 1, s = "lambda.min", nfolds = 10L,
                              seed = 1L, cuts = NULL, n_int = 5L) {
  function(X, y) {
    X <- as.matrix(X)
    surv <- .is_surv(y)
    n_ev <- if (surv) sum(y[, "status"]) else min(sum(y), sum(1 - y))
    nf <- as.integer(min(nfolds, max(3L, floor(n_ev / 2))))
    args <- c(list(X, y, family = if (surv) "cox" else "binomial",
                   alpha = alpha, nfolds = nf, standardize = FALSE),
              .glmnet_ties(y))
    cv <- withr::with_seed(seed, do.call(glmnet::cv.glmnet, args))
    cf <- as.numeric(stats::coef(cv, s = s))
    if (surv) cf <- .refit_baseline(X, y, .template(y, cuts, n_int), cf)
    structure(cf, lambda = unname(cv[[s]]))
  }
}

#' @rdname learner_glmnet_cv
#' @export
learner_ridge_cv <- function(s = "lambda.min", nfolds = 10L, seed = 1L,
                             cuts = NULL, n_int = 5L) {
  learner_glmnet_cv(0, s, nfolds, seed, cuts, n_int)
}

#' @rdname learner_glmnet_cv
#' @export
learner_lasso_cv <- function(s = "lambda.min", nfolds = 10L, seed = 1L,
                             cuts = NULL, n_int = 5L) {
  learner_glmnet_cv(1, s, nfolds, seed, cuts, n_int)
}

#' @rdname learner_glmnet_cv
#' @export
learner_enet_cv <- function(alpha = 0.5, s = "lambda.min", nfolds = 10L,
                            seed = 1L, cuts = NULL, n_int = 5L) {
  learner_glmnet_cv(alpha, s, nfolds, seed, cuts, n_int)
}

# Efron ties for Cox fits, as in survival::coxph (glmnet's default is moving
# from Breslow to Efron and warns until it is set).
.glmnet_ties <- function(y) if (.is_surv(y)) list(cox.ties = "efron") else list()

# ---- Dimension reduction -----------------------------------------------------

#' Principal components regression
#'
#' Fits `base` on the first `k` principal component scores of the centred
#' predictors and maps the result back to slopes on the original predictors,
#' `beta = V_k gamma`, with the baseline refitted. The components ignore the
#' outcome, so the selection costs no outcome degrees of freedom, but a
#' high-variance block of irrelevant predictors can take them over.
#'
#' @param k Number of components.
#' @inheritParams learner_heuristic
#' @return A learner.
#' @export
learner_pca <- function(k, base = learner_ml()) {
  function(X, y) {
    X <- as.matrix(X)
    Xc <- sweep(X, 2, colMeans(X))
    k_use <- min(k, ncol(X), nrow(X) - 1L)
    V <- svd(Xc, nu = 0, nv = k_use)$v
    cz <- base(Xc %*% V, y)
    .refit_baseline(X, y, cz, drop(V %*% .beta(cz)))
  }
}
