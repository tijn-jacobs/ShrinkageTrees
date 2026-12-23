# ── predict.ShrinkageTrees ────────────────────────────────────────────────────

test_that("predict.ShrinkageTrees works for continuous outcome", {
  n <- 50; p <- 3
  X <- matrix(runif(n * p), ncol = p)
  y <- X[, 1] + rnorm(n)

  set.seed(1)
  fit <- HorseTrees(
    y = y, X_train = X,
    outcome_type = "continuous",
    number_of_trees = 5,
    N_post = 10, N_burn = 5,
    store_posterior_sample = TRUE,
    verbose = FALSE
  )

  X_new <- matrix(runif(20 * p), ncol = p)
  pred <- predict(fit, newdata = X_new)

  expect_s3_class(pred, "ShrinkageTreesPrediction")
  expect_length(pred$mean, 20)
  expect_length(pred$lower, 20)
  expect_length(pred$upper, 20)
  expect_true(all(pred$lower <= pred$mean))
  expect_true(all(pred$mean <= pred$upper))
  expect_false(any(is.na(pred$mean)))
  expect_true(all(is.finite(pred$mean)))

  # print and summary should work
  expect_no_error(capture.output(print(pred)))
  expect_no_error(capture.output(summary(pred)))
})


test_that("predict.ShrinkageTrees works for binary outcome", {
  n <- 50; p <- 3
  X <- matrix(rnorm(n * p), ncol = p)
  y <- ifelse(X[, 1] + rnorm(n) > 0, 1, 0)

  set.seed(1)
  fit <- HorseTrees(
    y = y, X_train = X,
    outcome_type = "binary",
    number_of_trees = 5,
    N_post = 10, N_burn = 5,
    store_posterior_sample = TRUE,
    verbose = FALSE
  )

  X_new <- matrix(rnorm(15 * p), ncol = p)
  pred <- predict(fit, newdata = X_new)

  expect_s3_class(pred, "ShrinkageTreesPrediction")
  expect_length(pred$mean, 15)
  # Probabilities should be in [0, 1]
  expect_true(all(pred$mean >= 0 & pred$mean <= 1))
  expect_true(all(pred$lower >= 0 & pred$lower <= 1))
  expect_true(all(pred$upper >= 0 & pred$upper <= 1))
  expect_true(all(pred$lower <= pred$upper))
})


test_that("predict.ShrinkageTrees works for right-censored survival", {
  n <- 50; p <- 3
  X <- matrix(rnorm(n * p), ncol = p)

  true_time <- rexp(n, rate = exp(0.3 * X[, 1]))
  censor_time <- rexp(n, rate = 0.5)
  time_obs <- pmin(true_time, censor_time)
  status <- as.numeric(true_time <= censor_time)

  set.seed(1)
  fit <- HorseTrees(
    y = time_obs, X_train = X,
    status = status,
    outcome_type = "right-censored",
    number_of_trees = 5,
    N_post = 10, N_burn = 5,
    store_posterior_sample = TRUE,
    verbose = FALSE
  )

  X_new <- matrix(rnorm(10 * p), ncol = p)
  pred <- predict(fit, newdata = X_new)

  expect_s3_class(pred, "ShrinkageTreesPrediction")
  expect_length(pred$mean, 10)
  expect_true(all(is.finite(pred$mean)))
  expect_true(all(pred$lower <= pred$upper))

  # Survival predictions should include posterior samples and sigma
  expect_true(!is.null(pred$predictions_sample))
  expect_equal(nrow(pred$predictions_sample), 10)  # N_post
  expect_equal(ncol(pred$predictions_sample), 10)   # n_new
  expect_true(!is.null(pred$sigma))
  expect_length(pred$sigma, 10)
  expect_true(all(pred$sigma > 0))
})


test_that("predict.ShrinkageTrees errors on dimension mismatch", {
  n <- 50; p <- 3
  X <- matrix(runif(n * p), ncol = p)
  y <- rnorm(n)

  set.seed(1)
  fit <- HorseTrees(
    y = y, X_train = X,
    outcome_type = "continuous",
    number_of_trees = 5,
    N_post = 10, N_burn = 5,
    store_posterior_sample = TRUE,
    verbose = FALSE
  )

  X_wrong <- matrix(runif(20 * 5), ncol = 5)  # wrong number of columns
  expect_error(predict(fit, newdata = X_wrong), "columns")
})


# ── predict.CausalShrinkageForest ────────────────────────────────────────────

test_that("predict.CausalShrinkageForest works for continuous outcome", {
  n <- 50; p <- 3
  X <- matrix(runif(n * p), ncol = p)
  treatment <- rbinom(n, 1, 0.5)
  y <- X[, 1] + treatment * 2 + rnorm(n)
  lh <- 0.1 / sqrt(5)

  set.seed(1)
  fit <- CausalShrinkageForest(
    y = y,
    X_train_control = X, X_train_treat = X,
    treatment_indicator_train = treatment,
    outcome_type = "continuous",
    number_of_trees_control = 5, number_of_trees_treat = 5,
    prior_type_control = "horseshoe", prior_type_treat = "horseshoe",
    local_hp_control = lh, global_hp_control = lh,
    local_hp_treat = lh, global_hp_treat = lh,
    N_post = 10, N_burn = 5,
    store_posterior_sample = TRUE,
    verbose = FALSE
  )

  X_new <- matrix(runif(15 * p), ncol = p)
  pred <- predict(fit, newdata_control = X_new, newdata_treat = X_new)

  expect_s3_class(pred, "CausalShrinkageForestPrediction")
  expect_equal(pred$n, 15)

  # Prognostic component
  expect_length(pred$prognostic$mean, 15)
  expect_length(pred$prognostic$lower, 15)
  expect_length(pred$prognostic$upper, 15)
  expect_true(all(pred$prognostic$lower <= pred$prognostic$upper))

  # CATE component
  expect_length(pred$cate$mean, 15)
  expect_true(all(pred$cate$lower <= pred$cate$upper))

  # Total component
  expect_length(pred$total$mean, 15)
  expect_true(all(pred$total$lower <= pred$total$upper))

  # No NAs
  expect_false(any(is.na(pred$prognostic$mean)))
  expect_false(any(is.na(pred$cate$mean)))
  expect_false(any(is.na(pred$total$mean)))

  # ATE summary and stored CATE samples
  expect_true(isTRUE(pred$bayesian_bootstrap))
  expect_equal(dim(pred$cate_samples), c(10, 15))
  expect_true(is.numeric(pred$ate$mean))
  expect_true(pred$ate$lower <= pred$ate$mean)
  expect_true(pred$ate$mean <= pred$ate$upper)

  # MATE path should match rowMeans of stored CATE samples.
  pred_mate <- predict(fit, newdata_control = X_new, newdata_treat = X_new,
                       bayesian_bootstrap = FALSE)
  expect_false(isTRUE(pred_mate$bayesian_bootstrap))
  ate_rowmean <- mean(rowMeans(pred_mate$cate_samples))
  expect_equal(pred_mate$ate$mean, ate_rowmean)

  # Standalone helper on a prediction object.
  bb <- bayesian_bootstrap_ate(pred)
  expect_equal(bb$n, 15)
  expect_equal(bb$mate_samples, rowMeans(pred$cate_samples))

  # print and summary
  expect_no_error(capture.output(print(pred)))
  expect_no_error(capture.output(summary(pred)))
})


test_that("predict.CausalShrinkageForest works for right-censored survival", {
  n <- 50; p <- 3
  X <- matrix(runif(n * p), ncol = p)
  treatment <- rbinom(n, 1, 0.5)

  log_T0 <- X[, 1] + rnorm(n)
  log_T <- log_T0 + treatment * (-0.5)
  true_time <- exp(log_T)
  censor_time <- rexp(n, rate = 0.1)
  time_obs <- pmin(true_time, censor_time)
  status <- as.integer(true_time <= censor_time)

  lh <- 0.1 / sqrt(5)

  set.seed(1)
  fit <- CausalShrinkageForest(
    y = time_obs, status = status,
    X_train_control = X, X_train_treat = X,
    treatment_indicator_train = treatment,
    outcome_type = "right-censored", timescale = "log",
    number_of_trees_control = 5, number_of_trees_treat = 5,
    prior_type_control = "horseshoe", prior_type_treat = "horseshoe",
    local_hp_control = lh, global_hp_control = lh,
    local_hp_treat = lh, global_hp_treat = lh,
    N_post = 10, N_burn = 5,
    store_posterior_sample = TRUE,
    verbose = FALSE
  )

  X_new <- matrix(runif(10 * p), ncol = p)
  pred <- predict(fit, newdata_control = X_new, newdata_treat = X_new)

  expect_s3_class(pred, "CausalShrinkageForestPrediction")
  expect_equal(pred$n, 10)
  expect_length(pred$prognostic$mean, 10)
  expect_length(pred$cate$mean, 10)
  expect_length(pred$total$mean, 10)
  expect_false(any(is.na(pred$prognostic$mean)))
  expect_true(all(is.finite(pred$cate$mean)))
})


test_that("predict.CausalShrinkageForest errors on dimension mismatch", {
  n <- 30; p <- 3
  X <- matrix(runif(n * p), ncol = p)
  treatment <- rbinom(n, 1, 0.5)
  y <- X[, 1] + treatment * 2 + rnorm(n)
  lh <- 0.1 / sqrt(5)

  set.seed(1)
  fit <- CausalShrinkageForest(
    y = y,
    X_train_control = X, X_train_treat = X,
    treatment_indicator_train = treatment,
    outcome_type = "continuous",
    number_of_trees_control = 5, number_of_trees_treat = 5,
    prior_type_control = "horseshoe", prior_type_treat = "horseshoe",
    local_hp_control = lh, global_hp_control = lh,
    local_hp_treat = lh, global_hp_treat = lh,
    N_post = 10, N_burn = 5,
    store_posterior_sample = TRUE,
    verbose = FALSE
  )

  X_wrong <- matrix(runif(10 * 5), ncol = 5)
  expect_error(predict(fit, newdata_control = X_wrong, newdata_treat = X_wrong),
               "columns")

  # Row mismatch
  X_a <- matrix(runif(10 * p), ncol = p)
  X_b <- matrix(runif(5 * p), ncol = p)
  expect_error(predict(fit, newdata_control = X_a, newdata_treat = X_b),
               "same number of rows")
})



# ── Survival fits with a fixed sigma ──────────────────────────────────────────
# A fixed sigma is stored once per chain. predict() and the
# survival curves of the fitted object must repeat it once per posterior draw.

test_that("survival fits with a fixed sigma give one sigma per draw", {
  set.seed(1)
  n <- 40; p <- 3
  X      <- matrix(runif(n * p), ncol = p)
  X_test <- matrix(runif(5 * p), ncol = p)
  time   <- exp(0.5 * X[, 1] + rnorm(n, sd = 0.4))
  status <- rbinom(n, 1, 0.7)
  sigma  <- 0.4

  fit <- HorseTrees(
    y = time, status = status, X_train = X,
    outcome_type = "right-censored", sigma = sigma,
    number_of_trees = 5, N_post = 15, N_burn = 5,
    store_posterior_sample = TRUE, verbose = FALSE
  )
  expect_true(fit$preprocess$sigma_known)

  # predict(): previously an empty vector
  pred <- predict(fit, newdata = X_test)
  expect_length(pred$sigma, 15)
  expect_equal(pred$sigma, rep(sigma, 15))

  # Survival curves of the fitted object: previously used sigma^2 and a
  # single draw. Compare one curve with the AFT formula computed by hand.
  t_grid <- c(0.5, 1, 2, 4)
  sc <- ShrinkageTrees:::.survival_curves(fit, obs = 1, t_grid = t_grid,
                                          level = 0.95)
  mu <- fit$train_predictions_sample[, 1]
  expected <- colMeans(1 - pnorm((outer(rep(1, 15), log(t_grid)) - mu) / sigma))
  expect_equal(sc$surv_mean, expected)
})

test_that("survival plots work for a fit with a fixed sigma", {
  skip_if_not_installed("ggplot2")
  set.seed(2)
  n <- 30; p <- 3
  X      <- matrix(runif(n * p), ncol = p)
  X_test <- matrix(runif(5 * p), ncol = p)
  time   <- exp(0.5 * X[, 1] + rnorm(n, sd = 0.4))
  status <- rbinom(n, 1, 0.7)

  fit <- HorseTrees(
    y = time, status = status, X_train = X,
    outcome_type = "right-censored", sigma = 0.4,
    number_of_trees = 5, N_post = 10, N_burn = 5,
    store_posterior_sample = TRUE, verbose = FALSE
  )

  expect_s3_class(expect_no_error(plot(fit, type = "survival")), "gg")
  pred <- predict(fit, newdata = X_test)
  expect_s3_class(expect_no_error(plot(pred, type = "survival")), "gg")
})


# ── Scale of sigma in the sampler ────────────────────────────────────────────
# The sampler works on the outcome divided by sigma_hat. Up to 2.1.2 the prior
# of sigma, a sigma supplied by the user, and the fixed sigma in predict() for
# causal fits were not on that scale. The standard and Dirichlet priors did not
# standardize the outcome at all.

# predict() reruns the sampler. With the seed of the fit it must reproduce the
# draws of the fit for the same test rows.
test_that("predict() for causal fits reproduces the fit under the same seed", {
  d <- refactor_data(401)

  outcomes <- list(
    # Scaled so that sigma_hat is far from 1
    continuous = list(y = 8 * d$y_causal, outcome_type = "continuous"),
    censored   = list(y = d$time^3, status = d$status,
                      outcome_type = "right-censored", timescale = "time")
  )
  for (outcome in outcomes) {
    for (sigma in list(NULL, 2)) {
      args <- c(outcome, list(
        X_train_control = d$X, X_train_treat = d$X,
        treatment_indicator_train = d$trt,
        X_test_control = d$X_test, X_test_treat = d$X_test,
        sigma = sigma, number_of_trees = 5, N_post = 20, N_burn = 10,
        store_posterior_sample = TRUE, verbose = FALSE
      ))

      set.seed(1)
      fit <- do.call(CausalHorseForest, args)
      set.seed(1)
      pred <- predict(fit, newdata_control = d$X_test, newdata_treat = d$X_test)

      expect_equal(pred$cate_samples, fit$test_predictions_sample_treat)
      expect_equal(pred$prognostic$mean,
                   colMeans(fit$test_predictions_sample_control))
    }
  }
})

# The fit predicts the outcome for treatment_indicator_test, which is 1 by
# default. Under the same seed this is the total of predict(), for every coding.
test_that("total is the expected outcome under treatment for every coding", {
  d <- refactor_data(403)
  n_new <- nrow(d$X_test)
  e     <- seq(0.3, 0.7, length.out = nrow(d$X))
  e_new <- seq(0.2, 0.8, length.out = n_new)

  for (coding in c("centered", "binary", "adaptive", "invariant")) {
    set.seed(1)
    fit <- CausalHorseForest(
      y = 8 * d$y_causal, X_train_control = d$X, X_train_treat = d$X,
      treatment_indicator_train = d$trt,
      X_test_control = d$X_test, X_test_treat = d$X_test,
      treatment_coding = coding,
      propensity = if (coding == "adaptive") e,
      propensity_test = if (coding == "adaptive") e_new,
      number_of_trees = 5, N_post = 20, N_burn = 10, verbose = FALSE
    )
    set.seed(1)
    pred <- predict(fit, newdata_control = d$X_test, newdata_treat = d$X_test,
                    propensity = if (coding == "adaptive") e_new)
    expect_equal(pred$total$mean, fit$test_predictions, label = coding)
  }

  # Adaptive coding needs the propensity scores of the new observations
  args <- list(y = d$y_causal, X_train_control = d$X, X_train_treat = d$X,
               treatment_indicator_train = d$trt,
               treatment_coding = "adaptive", propensity = e,
               number_of_trees = 5, N_post = 10, N_burn = 5, verbose = FALSE)
  fit <- do.call(CausalHorseForest, args)
  expect_warning(
    pred <- predict(fit, newdata_control = d$X_test, newdata_treat = d$X_test),
    "propensity"
  )
  expect_null(pred$total)
  expect_no_error(capture.output(print(pred), print(summary(pred))))
  expect_error(predict(fit, newdata_control = d$X_test,
                       newdata_treat = d$X_test, propensity = 0.5),
               "propensity")
})

# Multiplying the outcome by a constant only changes its unit, so the
# predictions scale along, for an estimated and for a supplied sigma. A power
# of 2 keeps the arithmetic exact.
test_that("single-forest fits do not depend on the unit of the outcome", {
  d    <- refactor_data(402)
  unit <- 64

  fit_in_unit <- function(u, prior, sigma_known) {
    # The conjugate normal prior takes local_hp in the unit of the outcome
    local_hp <- if (prior %in% c("standard", "dirichlet")) 0.4 * u else 0.4
    set.seed(1)
    ShrinkageTrees(y = u * d$y_cont, X_train = d$X, X_test = d$X_test,
                   prior_type = prior, local_hp = local_hp,
                   global_hp = if (prior == "horseshoe") 0.4,
                   sigma = if (sigma_known) u, number_of_trees = 5,
                   N_post = 20, N_burn = 10,
                   store_posterior_sample = TRUE, verbose = FALSE)
  }

  for (prior in c("horseshoe", "half-cauchy", "standard", "dirichlet")) {
    for (sigma_known in c(FALSE, TRUE)) {
      one <- fit_in_unit(1, prior, sigma_known)
      big <- fit_in_unit(unit, prior, sigma_known)
      expect_equal(big$train_predictions_sample,
                   unit * one$train_predictions_sample)
      # sigma is in the unit of the outcome, sampled or supplied
      expect_equal(big$sigma, unit * one$sigma)

      # predict() reruns the sampler, so it reproduces the fit
      set.seed(1)
      expect_equal(predict(big, newdata = d$X_test)$mean, big$test_predictions)
    }
  }
})

test_that("causal fits do not depend on the unit of the outcome", {
  d    <- refactor_data(403)
  unit <- 64

  fit_in_unit <- function(u, sigma_known) {
    set.seed(1)
    CausalHorseForest(
      y = u * d$y_causal, X_train_control = d$X, X_train_treat = d$X,
      treatment_indicator_train = d$trt, outcome_type = "continuous",
      sigma = if (sigma_known) u, number_of_trees = 5, N_post = 20, N_burn = 10,
      store_posterior_sample = TRUE, verbose = FALSE)
  }

  for (sigma_known in c(FALSE, TRUE)) {
    one <- fit_in_unit(1, sigma_known)
    big <- fit_in_unit(unit, sigma_known)
    expect_equal(big$train_predictions_sample_treat,
                 unit * one$train_predictions_sample_treat)
    expect_equal(big$sigma, unit * one$sigma)
  }
})
