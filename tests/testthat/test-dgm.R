# Scenario truth for the simulation study: concordance and prevalence targets,
# the noise-free c-statistic, the fixed intercept, and the selection learner.

test_that("expected_c equals the sample c-statistic in a large sample", {
  d <- withr::with_seed(51, sim_logistic(2e5, rep(0.5, 4)))
  lp <- qlogis(d$risk)
  n1 <- sum(d$y)
  c_obs <- (sum(rank(lp)[d$y == 1]) - n1 * (n1 + 1) / 2) / (n1 * sum(1 - d$y))
  expect_equal(expected_c(lp, d$risk), c_obs, tolerance = 5e-3)
})

test_that("dgm_logistic hits the concordance and prevalence targets", {
  for (pat in c("equal", "decaying", "sparse")) {
    tr <- dgm_logistic(10, pat, prev = 0.2, c_target = 0.8, rho = 0.3)
    d <- withr::with_seed(52, sim_logistic(1e5, tr$beta, alpha = tr$alpha,
                                           rho = 0.3))
    expect_equal(mean(d$risk), 0.2, tolerance = 0.02)
    expect_equal(expected_c(qlogis(d$risk), d$risk), 0.8, tolerance = 0.01)
  }
  expect_true(all(dgm_logistic(5, "null")$beta == 0))
})

test_that("a fixed intercept is used as given", {
  d <- withr::with_seed(53, sim_logistic(50, rep(0.3, 3), alpha = -2))
  expect_equal(d$alpha, -2)
})

test_that("backward elimination keeps all with p_out = 1 and drops noise", {
  d <- withr::with_seed(54, sim_logistic(2000, c(1, 0.8, 0, 0, 0, 0)))
  expect_equal(learner_backward(p_out = 1)(d$X, d$y), learner_ml()(d$X, d$y),
               ignore_attr = TRUE, tolerance = 1e-6)
  cf <- learner_backward(p_out = 0.01)(d$X, d$y)
  expect_true(all(c(1, 2) %in% attr(cf, "kept")))
  expect_lte(length(attr(cf, "kept")), 4)
  ds <- withr::with_seed(55, sim_cox(800, c(1, 0.8, 0, 0)))
  cs <- learner_backward()(ds$X, ds$y)
  expect_false(is.null(attr(cs, "cuts")))
})

test_that("last-block df is close to p for maximum likelihood", {
  b <- c(0.8, -0.5, 0.4, 0.3, 0, 0, -0.2, 0.1)
  df <- purrr::map_dbl(1:30, function(rep) {
    d <- withr::with_seed(2000 + rep, sim_logistic(3200, b))
    pq <- preq_code(d$X, d$y, learner_ml(), K = 2, seed = rep)
    pq0 <- preq_code(d$X, d$y, learner_null(), K = 2, seed = rep)
    epi_df(pq, pq0)[["df_last"]]
  })
  expect_lt(abs(mean(df) - length(b)), 3 * sd(df) / sqrt(length(df)))
})

test_that("oracle_surv is calibrated for the true model", {
  tr <- withr::with_seed(56, sim_cox(2e4, rep(0.4, 4), cens = 0))
  t_star <- unname(quantile(tr$y[, 1], 0.5))
  # the truth written as a PE model with many intervals
  cf <- learner_pe(n_int = 30)(tr$X, tr$y)
  o <- oracle_surv(tr$X, tr$y, tr$lp, cf, t_star, tr$shape, tr$rate)
  expect_lt(abs(o[["slope"]] - 1), 0.05)
  expect_lt(abs(o[["oe"]] - 1), 0.05)
  expect_lt(o[["rmse"]], 0.03)
})
