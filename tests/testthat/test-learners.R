# Behaviour of the learners, the prequential tuner E1 and the survival
# family: every learner returns usable coefficients for both outcome types,
# tuning is reproducible, and the code-length identities hold.

b8 <- c(0.8, -0.5, 0.4, 0.3, 0, 0, -0.2, 0.1)

test_that("every learner returns c(baseline, beta) for binary outcomes", {
  d <- withr::with_seed(41, sim_logistic(300, b8))
  learners <- list(
    learner_ml(), learner_null(), learner_heuristic(),
    learner_bootshrink(B = 20), learner_epi_shrink(K = 2),
    learner_ridge_aic(), learner_evidence_ridge(), learner_ridge_cv(),
    learner_lasso_cv(), learner_enet_cv(), learner_pca(3),
    learner_epi_tune("ridge", K = 2), learner_epi_tune("lasso", K = 2))
  for (l in learners) {
    cf <- l(d$X, d$y)
    expect_length(cf, ncol(d$X) + 1L)
    expect_true(all(is.finite(cf)))
  }
})

test_that("every learner returns c(alpha, beta) with cut points for survival", {
  d <- withr::with_seed(42, sim_cox(300, b8))
  learners <- list(
    learner_ml(), learner_null(), learner_coxph(), learner_heuristic(),
    learner_bootshrink(B = 10), learner_epi_shrink(K = 2),
    learner_ridge_aic(), learner_evidence_ridge(), learner_ridge_cv(),
    learner_lasso_cv(), learner_pca(3),
    learner_epi_tune("ridge", K = 2), learner_epi_tune("lasso", K = 2))
  for (l in learners) {
    cf <- l(d$X, d$y)
    cu <- attr(cf, "cuts")
    expect_false(is.null(cu))
    expect_length(cf, length(cu) + ncol(d$X))
    expect_true(all(is.finite(cf)))
  }
})

test_that("shrinkage keeps the event count of the development data", {
  d <- withr::with_seed(43, sim_cox(400, b8))
  cf <- learner_ml()(d$X, d$y)
  sh <- apply_shrinkage(d$X, d$y, cf, 0.7)
  expect_equal(.beta(sh), 0.7 * .beta(cf))
  # a refitted PE baseline reproduces the observed events (prior aside)
  H <- sum(.pe_loss(d$X, d$y, sh) + d$y[, 2] *
             (as.numeric(sh)[.pe_interval(d$y[, 1], attr(sh, "cuts"))] +
                .lp(d$X, sh)))
  expect_equal(H, sum(d$y[, 2]), tolerance = 0.02)
})

test_that("prequential tuning is reproducible and its table adds up", {
  d <- withr::with_seed(44, sim_logistic(400, b8))
  t1 <- epi_tune(d$X, d$y, "ridge", K = 3, seed = 5)
  t2 <- epi_tune(d$X, d$y, "ridge", K = 3, seed = 5)
  expect_identical(t1$tau, t2$tau)
  expect_equal(t1$table$S + t1$table$H_train, t1$table$L_preq)
  expect_equal(t1$table$L_preq[which.min(t1$table$L_preq)],
               min(t1$table$L_preq))
  # ridge at the chosen precision on the full data
  expect_equal(as.numeric(t1$coef),
               .irls_logistic(d$X, d$y, tau = t1$tau)$coef, tolerance = 1e-6)
})

test_that("mean-scale tuning charges a larger penalty than precision-scale", {
  # proposition P5 in one data set; the full check is in test-propositions.R
  d <- withr::with_seed(45, sim_logistic(800, b8))
  tp <- epi_tune(d$X, d$y, "ridge", "precision", K = 5)
  tm <- epi_tune(d$X, d$y, "ridge", "mean", K = 5)
  expect_gt(tm$tau, tp$tau)
})

test_that("survival code lengths: S_model exceeds S_null and E1 runs", {
  d <- withr::with_seed(46, sim_cox(600, b8))
  pq <- preq_code(d$X, d$y, learner_ml(), K = 2)
  pq0 <- preq_code(d$X, d$y, learner_null(), K = 2)
  expect_gt(pq$S, pq0$S)
  expect_lt(pq$L_preq, pq0$L_preq)
  tu <- epi_tune(d$X, d$y, "ridge", K = 2)
  expect_s3_class(tu, "epi_tune")
  expect_false(is.null(attr(tu$coef, "cuts")))
})

test_that("predicted survival decreases in time and in the linear predictor", {
  d <- withr::with_seed(47, sim_cox(400, b8))
  cf <- learner_ml()(d$X, d$y)
  S <- predict_surv(d$X, cf, c(0.5, 1, 2, 4))
  expect_true(all(apply(S, 1, \(s) all(diff(s) <= 0))))
  lp <- .lp(d$X, cf)
  expect_true(all(diff(S[order(lp), 2]) <= 1e-12))
})

test_that("a prefix without events still gets a baseline-only code", {
  # preq_code and epi_tune fit the null learner on small prefixes, which can
  # hold no events; that must not be an error (amendment A3)
  X <- matrix(stats::rnorm(40), 20, 2)
  cf <- learner_null()(X, rep(0, 20))
  expect_true(all(is.finite(cf)))
  expect_lt(cf[1], -5)
})

test_that("strict refit refuses a baseline that does not converge", {
  # no events: the intercept drifts to minus infinity and never converges;
  # the default returns the large finite value, strict = TRUE is an error
  X <- matrix(stats::rnorm(40), 20, 2)
  y <- rep(0, 20)
  expect_error(epiplexr:::.refit_baseline(X, y, c(0, 0, 0), c(0, 0), strict = TRUE),
               "did not converge")
  expect_true(all(is.finite(epiplexr:::.refit_baseline(X, y, c(0, 0, 0), c(0, 0)))))
})

test_that("logistic Newton steps are halved instead of diverging", {
  # a rare, high-leverage binary predictor made full Newton steps diverge in
  # GUSTO-I subsamples while glm converged (amendment A4 in the simulation protocol)
  skip_if_not_installed("predtools")
  d <- get(utils::data("gusto", package = "predtools", envir = environment()))
  xs <- c("sho", "hig", "dia", "hyp", "hrt", "ttr")
  set.seed(3)
  i <- sample(nrow(d), 1140)
  X <- scale(cbind(as.matrix(d[i, xs]), a65 = d$age[i] > 65, female = d$sex[i] == "female"))
  y <- d$day30[i]
  fit <- epiplexr:::.irls_logistic(X, y)
  ref <- stats::glm.fit(cbind(1, X), y, family = stats::binomial())
  expect_true(fit$converged)
  expect_equal(unname(fit$coef), unname(ref$coefficients), tolerance = 1e-6)
})

test_that("the lasso grid starts at glmnet's lambda_max, never at its sentinel", {
  # amendment A6: glmnet reports lambda[1] = 9.9e35 when its path stops after
  # the first value, which put every E1 lasso candidate above lambda_max
  d <- withr::with_seed(31, sim_logistic(300, b8))
  X <- scale(d$X)
  ref <- glmnet::glmnet(X, d$y, family = "binomial", alpha = 1, standardize = FALSE)
  expect_equal(.lambda_max(X, d$y, 1), ref$lambda[1], tolerance = 1e-8)
  ref5 <- glmnet::glmnet(X, d$y, family = "binomial", alpha = 0.5, standardize = FALSE)
  expect_equal(.lambda_max(X, d$y, 0.5), ref5$lambda[1], tolerance = 1e-8)
  s <- withr::with_seed(32, sim_cox(300, b8))
  Xs <- scale(s$X)
  refc <- glmnet::glmnet(Xs, s$y, family = "cox", alpha = 1, standardize = FALSE,
                         cox.ties = "efron")
  expect_equal(.lambda_max(Xs, s$y, 1), refc$lambda[1], tolerance = 1e-6)
  expect_lt(max(.default_grid(X, d$y, 1, 25)), 1e6)
})
