test_that("block_schedule grows geometrically and ends at n", {
  s <- block_schedule(1000, 25, r = 2)
  expect_equal(s[1], 25L)
  expect_equal(utils::tail(s, 1), 1000L)
  expect_true(all(diff(s) > 0))
})

test_that("preq_code is reproducible and internally consistent", {
  d <- withr::with_seed(1, sim_logistic(400, rep(0.4, 4), prev = 0.3))
  a <- preq_code(d$X, d$y, learner_logistic(0), K = 3, seed = 7)
  b <- preq_code(d$X, d$y, learner_logistic(0), K = 3, seed = 7)
  expect_identical(a$L_preq, b$L_preq)
  expect_equal(a$S, a$L_preq - a$H_train)
  expect_equal(a$L_preq, a$n0 * log(2) +
                 mean(tapply(a$blocks$loss_sum, a$blocks$order, sum)))
  # the final curve point equals S of that ordering
  last <- a$curve |> dplyr::group_by(order) |> dplyr::slice_tail(n = 1)
  expect_equal(mean(last$S), a$S)
})

test_that("maximum likelihood carries more epiplexity than the null model", {
  d <- withr::with_seed(2, sim_logistic(800, rep(0.5, 5), prev = 0.3))
  pm <- preq_code(d$X, d$y, learner_logistic(0), K = 5)
  p0 <- preq_code(d$X, d$y, learner_null(), K = 5)
  expect_gt(pm$S, p0$S)
})

test_that("heuristic shrinkage reproduces Steyerberg's GUSTO-I numbers", {
  # Steyerberg 2019, p.250: (62.6 - 8) / 62.6 and (73.5 - 17) / 73.5
  expect_equal(round(shrink_factor(62.6, 8), 2), 0.87)
  expect_equal(round(shrink_factor(73.5, 17), 2), 0.77)
})

test_that("apply_shrinkage keeps calibration-in-the-large", {
  d <- withr::with_seed(3, sim_logistic(500, rep(0.5, 5), prev = 0.25))
  cf <- learner_logistic(0)(d$X, d$y)
  sh <- apply_shrinkage(d$X, d$y, cf, 0.8)
  expect_equal(mean(stats::plogis(.eta(d$X, sh))), mean(d$y), tolerance = 1e-6)
  expect_equal(sh[-1], 0.8 * cf[-1])
})
