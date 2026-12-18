# Fast numerical checks of the propositions P3 to P6 (see math/checks).
# The full checks, with more replications, are math/checks/check_ml.R and
# math/checks/check_props.R; their results are in math/checks/results/.
# Set EPIPLEXR_SLOW_TESTS=true to run the slower checks here as well.

slow <- function() testthat::skip_if_not(Sys.getenv("EPIPLEXR_SLOW_TESTS") == "true")

test_that("P3: residual-shrinkage formula matches the oracle slope (mean-scale ridge)", {
  beta <- c(0.8, 0.6, 0.4, 0.3, 0.2, 0.1, 0, 0, 0, 0)
  val <- withr::with_seed(99, sim_logistic(1e5, beta, prev = 0.3))
  w <- stats::plogis(val$alpha + drop(val$X %*% beta)); w <- w * (1 - w)
  Z <- cbind(1, val$X); J <- crossprod(Z, Z * w) / nrow(Z)
  Js <- J[-1, -1] - J[-1, 1, drop = FALSE] %*% J[1, -1, drop = FALSE] / J[1, 1]
  eg <- eigen(Js, symmetric = TRUE)
  n <- 4000; lambda <- 0.05
  s <- eg$values / (eg$values + lambda)
  a <- n * eg$values * drop(crossprod(eg$vectors, beta))^2
  s_star <- sum(a * s) / sum(s^2 * (a + 1))
  slopes <- purrr::map_dbl(1:10, function(r) {
    d <- withr::with_seed(r, sim_logistic(n, beta, prev = 0.3))
    cf <- learner_ridge_mean(lambda)(d$X, d$y)
    oracle_calibration(val$X, val$risk, cf)["slope"]
  })
  expect_equal(mean(slopes), s_star, tolerance = 0.05)
  expect_gt(s_star, 1.2)   # heavy penalty: the fit must be expanded, not shrunk
})

test_that("P3: the model chi-square of a shrunk fit is sum s(2 - s)(a + 1), not sum s^2(a + 1)", {
  # E2 uses lr_chisq(), twice the log-likelihood gain of the fitted (shrunk)
  # coefficients. To second order it falls short of the maximum likelihood
  # chi-square in the same sample by sum (1 - s)^2 (a + 1). The quadratic form
  # m * ||u_hat||^2 would fall short by sum (1 - s^2)(a + 1). Comparing within
  # samples removes the non-local part shared with maximum likelihood.
  beta <- c(0.8, 0.6, 0.4, 0.3, 0.2, 0.1, 0, 0, 0, 0)
  val <- withr::with_seed(99, sim_logistic(1e5, beta, prev = 0.3))
  w <- stats::plogis(val$alpha + drop(val$X %*% beta)); w <- w * (1 - w)
  Z <- cbind(1, val$X); J <- crossprod(Z, Z * w) / nrow(Z)
  Js <- J[-1, -1] - J[-1, 1, drop = FALSE] %*% J[1, -1, drop = FALSE] / J[1, 1]
  eg <- eigen(Js, symmetric = TRUE)
  n <- 4000; lambda <- 0.2
  s <- eg$values / (eg$values + lambda)
  a <- n * eg$values * drop(crossprod(eg$vectors, beta))^2
  drop_lr <- sum((1 - s)^2 * (a + 1))
  drop_q <- sum((1 - s^2) * (a + 1))
  obs <- purrr::map_dbl(1:20, function(r) {
    d <- withr::with_seed(r, sim_logistic(n, beta, prev = 0.3))
    lr_chisq(d$X, d$y, learner_logistic(0)(d$X, d$y)) -
      lr_chisq(d$X, d$y, learner_ridge_mean(lambda)(d$X, d$y))
  })
  expect_equal(mean(obs), drop_lr, tolerance = 0.05)
  expect_lt(mean(obs), 0.6 * drop_q)
})

test_that("P4: naive S-slope is inflated by (r - 1) / log(r)", {
  slow()
  res <- purrr::map(1:40, function(r) {
    d <- withr::with_seed(r, sim_logistic(3200, rep(0.35, 10), prev = 0.2))
    pm <- preq_code(d$X, d$y, learner_logistic(0), K = 10, seed = r)
    p0 <- preq_code(d$X, d$y, learner_null(), K = 10, seed = r)
    epi_df(pm, p0)
  }) |> do.call(what = rbind)
  expect_equal(mean(res[, "df_naive"]) / mean(res[, "df_naive_corrected"]),
               1 / log(2), tolerance = 1e-8)
  expect_equal(mean(res[, "df_naive_corrected"]), 10, tolerance = 0.15)
})

test_that("P5: prequential tuning picks a smaller penalty on the precision scale", {
  slow()
  beta <- c(0.8, 0.6, 0.4, 0.3, 0.2, 0.1, 0, 0, 0, 0)
  grid <- c(1, 2, 4, 8, 16, 32, 64)
  pick <- purrr::map_dfr(1:20, function(r) {
    d <- withr::with_seed(r, sim_logistic(500, beta, prev = 0.3))
    Lt <- purrr::map_dbl(grid, \(t) preq_code(d$X, d$y, learner_logistic(t), K = 5, seed = r)$L_preq)
    Lm <- purrr::map_dbl(grid / 500, \(l) preq_code(d$X, d$y, learner_ridge_mean(l), K = 5, seed = r)$L_preq)
    tibble::tibble(tau_prec = grid[which.min(Lt)], tau_mean = grid[which.min(Lm)])
  })
  expect_gt(stats::median(pick$tau_mean), 2 * stats::median(pick$tau_prec))
})

test_that("P1 for survival: the PE code's epiplexity df is close to p", {
  # Rissanen's (p/2) log n carries over to the piecewise-exponential full
  # likelihood, relative to the baseline-only code with the same cut points.
  b <- c(0.8, -0.5, 0.4, 0.3, 0, 0, -0.2, 0.1)
  df <- purrr::map_dbl(1:40, function(rep) {
    d <- withr::with_seed(1000 + rep, sim_cox(3200, b, cens = 0.3))
    pq <- preq_code(d$X, d$y, learner_ml(n_int = 5), K = 2, seed = rep)
    pq0 <- preq_code(d$X, d$y, learner_null(n_int = 5), K = 2, seed = rep)
    epi_df(pq, pq0)[["df_naive_corrected"]]
  })
  # mean 7.76, MCSE about 0.65 at the time of writing; 3 MCSE tolerance
  expect_lt(abs(mean(df) - length(b)), 3 * sd(df) / sqrt(length(df)))
})
