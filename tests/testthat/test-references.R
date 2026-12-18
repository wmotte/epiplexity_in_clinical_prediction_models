# Correctness against reference implementations: glm, glmnet, rms, mgcv,
# brglm2, survival, pROC and riskRegression.

b8 <- c(0.8, -0.5, 0.4, 0.3, 0, 0, -0.2, 0.1)

test_that("logistic ML and ridge match glm and glmnet", {
  d <- withr::with_seed(11, sim_logistic(300, b8))
  ml <- .irls_logistic(d$X, d$y)$coef
  expect_equal(ml, unname(coef(glm(d$y ~ d$X, family = binomial()))),
               tolerance = 1e-6)
  tau <- 7
  rid <- .irls_logistic(d$X, d$y, tau = tau)$coef
  gl <- glmnet::glmnet(d$X, d$y, family = "binomial", alpha = 0,
                       lambda = tau / nrow(d$X), standardize = FALSE,
                       control = list(thresh = 1e-14))
  expect_equal(rid, as.numeric(coef(gl)), tolerance = 1e-4)
})

test_that("penalised fit, effective df and AIC_pen match rms", {
  skip_if_not_installed("rms")
  d <- withr::with_seed(12, sim_logistic(300, b8))
  X <- scale(d$X)  # rms penalises on the SD scale; SD = 1 makes them equal
  colnames(X) <- paste0("x", seq_len(ncol(X)))
  dd <- data.frame(y = d$y, X)
  f <- rms::lrm(y ~ ., data = dd, penalty = 5, x = TRUE, y = TRUE)
  fit <- .irls_logistic(X, d$y, tau = 5)
  expect_equal(fit$coef, unname(coef(f)), tolerance = 1e-6)
  # rms counts the intercept as one effective df, we do not
  expect_equal(.eff_df(fit), sum(f$effective.df.diagonal) - 1, tolerance = 1e-6)
  grid <- 10^seq(-2, 4, length.out = 49)
  f0 <- rms::lrm(y ~ ., data = dd, x = TRUE, y = TRUE)
  pt <- rms::pentrace(f0, penalty = grid, which = "aic")
  expect_equal(attr(learner_ridge_aic(grid)(X, d$y), "tau"), pt$penalty)
})

test_that("likelihood-ratio chi-square matches glm deviances", {
  d <- withr::with_seed(13, sim_logistic(300, b8))
  g <- glm(d$y ~ d$X, family = binomial())
  expect_equal(lr_chisq(d$X, d$y, unname(coef(g))),
               g$null.deviance - g$deviance, tolerance = 1e-6)
})

test_that("evidence ridge uses the precision scale of this package", {
  d <- withr::with_seed(14, sim_logistic(400, b8))
  cf <- learner_evidence_ridge()(d$X, d$y)
  ours <- .irls_logistic(d$X, d$y, tau = attr(cf, "tau"))$coef
  expect_equal(as.numeric(cf), ours, tolerance = 1e-4)
})

test_that("Firth agrees with brglm2 and logistf, and FLIC restores calibration-in-the-large", {
  skip_if_not_installed("brglm2")
  d <- withr::with_seed(15, sim_logistic(200, b8, prev = 0.1))
  ref <- glm(d$y ~ d$X, family = binomial(), method = brglm2::brglmFit,
             type = "AS_mean")
  expect_equal(learner_firth()(d$X, d$y), unname(coef(ref)), tolerance = 1e-6)
  cf <- learner_firth(flic = TRUE)(d$X, d$y)
  expect_equal(mean(plogis(.eta(d$X, cf))), mean(d$y), tolerance = 1e-6)
  expect_equal(cf[-1], unname(coef(ref))[-1], tolerance = 1e-6)
})

test_that("Firth stays finite under separation by a single patient, like logistf", {
  # a binary predictor present in one patient, who has no event: ML and
  # brglm2's scoring diverge; Firth's estimate is finite (logistf as reference)
  skip_if_not_installed("logistf")
  set.seed(21)
  n <- 300
  X <- cbind(matrix(stats::rnorm(n * 3), n, 3), rare = 0)
  y <- stats::rbinom(n, 1, stats::plogis(-0.5 + X[, 1]))
  X[which(y == 0)[1], "rare"] <- 1
  ours <- learner_firth()(X, y)
  ref <- logistf::logistf(y ~ X, pl = FALSE, control = logistf::logistf.control(maxit = 200))
  expect_true(all(is.finite(ours)))
  expect_equal(ours, unname(coef(ref)), tolerance = 1e-5)
})

test_that("PCA regression with all components equals maximum likelihood", {
  d <- withr::with_seed(16, sim_logistic(300, b8, rho = 0.5))
  expect_equal(learner_pca(ncol(d$X))(d$X, d$y),
               learner_ml()(d$X, d$y), ignore_attr = TRUE, tolerance = 1e-6)
})

test_that("piecewise-exponential fit equals a Poisson GLM on split data", {
  d <- withr::with_seed(21, sim_cox(300, b8[1:4]))
  cu <- pe_cuts(d$y, 4)
  fit <- .irls_pe(d$X, d$y, cu, prior_events = 0)
  E <- .pe_exposure(d$y[, "time"], cu)
  jj <- .pe_interval(d$y[, "time"], cu)
  long <- which(E > 0, arr.ind = TRUE)
  ev <- as.numeric(d$y[long[, 1], "status"] == 1 & jj[long[, 1]] == long[, 2])
  g <- glm(ev ~ 0 + factor(long[, 2]) + d$X[long[, 1], ] + offset(log(E[long])),
           family = poisson())
  expect_equal(as.numeric(fit$coef), unname(coef(g)), tolerance = 1e-6)
  # the code length is the Poisson deviance up to terms free of parameters
  link <- predict(g, type = "link")  # includes the offset log(E)
  ll_pois <- sum(ev * (link - log(E[long])) - exp(link))
  expect_equal(sum(.pe_loss(d$X, d$y, fit$coef)), -ll_pois, tolerance = 1e-6)
})

test_that("piecewise-exponential slopes approach Cox slopes", {
  d <- withr::with_seed(22, sim_cox(1500, b8[1:4]))
  pe <- .beta(learner_pe(n_int = 20)(d$X, d$y))
  cx <- unname(coef(survival::coxph(d$y ~ d$X)))
  expect_lt(max(abs(pe - cx)), 0.02)
})

test_that("binary validation metrics match pROC and glm", {
  skip_if_not_installed("pROC")
  d <- withr::with_seed(31, sim_logistic(2000, b8))
  eta <- qlogis(d$risk)
  v <- val_binary(d$y, eta)
  expect_equal(v$c, as.numeric(pROC::auc(d$y, eta, quiet = TRUE)),
               tolerance = 1e-10)
  expect_equal(v$slope, unname(coef(glm(d$y ~ eta, family = binomial()))[2]),
               tolerance = 1e-6)
  expect_lt(abs(v$slope - 1), 0.2)
  expect_lt(v$ici, 0.03)
})

test_that("survival validation matches riskRegression and the true model", {
  skip_if_not_installed("riskRegression")
  # Score() evaluates Hist() and Surv() in the search path
  withr::local_package("survival")
  withr::local_package("prodlim")
  d <- withr::with_seed(32, sim_cox(5000, b8))
  t_star <- unname(quantile(d$y[d$y[, 2] == 1, 1], 0.5))
  s_true <- exp(-d$rate * t_star^d$shape * exp(d$lp))
  v <- val_surv(d$y, d$lp, t_star, s_true)
  expect_lt(abs(v$slope - 1), 0.06)
  expect_lt(abs(v$oe - 1), 0.05)
  df <- data.frame(time = d$y[, 1], status = d$y[, 2])
  sc <- riskRegression::Score(
    list(m = matrix(1 - s_true, ncol = 1)),
    formula = Hist(time, status) ~ 1, data = df, times = t_star,
    metrics = "brier", cens.model = "km", null.model = FALSE)
  expect_equal(v$brier, sc$Brier$score$Brier, tolerance = 1e-8)
})
