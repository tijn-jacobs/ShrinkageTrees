test_that("CausalShrinkageForest works for continuous outcome", {
  
  n <- 50
  p <- 3
  X <- matrix(runif(n * p), ncol = p)
  X_treat <- X_control <- X
  treatment <- rbinom(n, 1, X[, 1])
  tau <- 2
  y <- X[, 1] + (0.5 - treatment) * tau + rnorm(n)
  
  # Fit the model
  set.seed(1)
  fit <- CausalShrinkageForest(
    y = y,
    X_train_control = X_control,
    X_train_treat = X_treat,
    treatment_indicator_train = treatment,
    outcome_type = "continuous",
    number_of_trees_treat = 5,
    number_of_trees_control = 5,
    prior_type_control = "horseshoe",
    prior_type_treat = "horseshoe",
    local_hp_control = 0.1 / sqrt(5),
    local_hp_treat = 0.1 / sqrt(5),
    global_hp_control = 0.1 / sqrt(5),
    global_hp_treat = 0.1 / sqrt(5),
    N_post = 10,
    N_burn = 5,
    store_posterior_sample = TRUE,
    verbose = FALSE
  )
  
  # Basic checks
  expect_type(fit, "list")
  expect_true("train_predictions" %in% names(fit))
  expect_length(fit$train_predictions, n)
  expect_length(fit$sigma, 10)  # N_post draws; burn-in is dropped
  
  # Numerical checks
  fit_numeric <- unlist(fit[vapply(fit, is.numeric, logical(1))])
  expect_false(any(is.na(fit_numeric)))
  expect_true(all(is.finite(fit_numeric)))
  
  # Check acceptance ratios
  expect_length(fit$acceptance_ratio_control, 1)
  expect_length(fit$acceptance_ratio_treat, 1)
  expect_true(fit$acceptance_ratio_control >= 0 & fit$acceptance_ratio_control <= 1)
  expect_true(fit$acceptance_ratio_treat >= 0 & fit$acceptance_ratio_treat <= 1)
  
  # Check posterior samples
  expect_equal(dim(fit$train_predictions_sample_control), c(10, n))
  expect_equal(dim(fit$train_predictions_sample_treat), c(10, n))
  
  # Check predictions are not all constant
  expect_true(sd(fit$train_predictions) > 0)
  expect_true(sd(fit$train_predictions_control) > 0)
  expect_true(sd(fit$train_predictions_treat) > 0)
  
  # Check reproducibility
  set.seed(1)
  fit2 <- CausalShrinkageForest(
    y = y,
    X_train_control = X_control,
    X_train_treat = X_treat,
    treatment_indicator_train = treatment,
    outcome_type = "continuous",
    number_of_trees_treat = 5,
    number_of_trees_control = 5,
    prior_type_control = "horseshoe",
    prior_type_treat = "horseshoe",
    local_hp_control = 0.1 / sqrt(5),
    local_hp_treat = 0.1 / sqrt(5),
    global_hp_control = 0.1 / sqrt(5),
    global_hp_treat = 0.1 / sqrt(5),
    N_post = 10,
    N_burn = 5,
    store_posterior_sample = TRUE,
    verbose = FALSE
  )
  expect_equal(fit$train_predictions, fit2$train_predictions)
})


test_that("CausalShrinkageForest works for right-censored survival outcome", {
  
  n <- 50
  p <- 3
  X <- matrix(runif(n * p), ncol = p)
  X_treat <- X_control <- X
  treatment <- rbinom(n, 1, 0.5)
  tau <- -0.5  # protective effect
  
  log_T0 <- X[, 1] + rnorm(n)
  log_T <- log_T0 + treatment * tau
  true_time <- exp(log_T)
  
  censor_time <- rexp(n, rate = 0.1)
  time_obs <- pmin(true_time, censor_time)
  status <- as.integer(true_time <= censor_time)
  
  # Fit the model
  set.seed(1)
  fit <- CausalShrinkageForest(
    y = time_obs,
    status = status,
    X_train_control = X_control,
    X_train_treat = X_treat,
    treatment_indicator_train = treatment,
    outcome_type = "right-censored",
    timescale = "log",
    number_of_trees_treat = 5,
    number_of_trees_control = 5,
    prior_type_control = "horseshoe",
    prior_type_treat = "horseshoe",
    local_hp_control = 0.1 / sqrt(5),
    local_hp_treat = 0.1 / sqrt(5),
    global_hp_control = 0.1 / sqrt(5),
    global_hp_treat = 0.1 / sqrt(5),
    N_post = 10,
    N_burn = 5,
    store_posterior_sample = TRUE,
    verbose = FALSE
  )
  
  # Basic checks
  expect_type(fit, "list")
  expect_true("train_predictions" %in% names(fit))
  expect_length(fit$train_predictions, n)
  expect_length(fit$sigma, 10)
  
  # Numerical checks
  fit_numeric <- unlist(fit[vapply(fit, is.numeric, logical(1))])
  expect_false(any(is.na(fit_numeric)))
  expect_true(all(is.finite(fit_numeric)))
  
  # Check acceptance ratios
  expect_length(fit$acceptance_ratio_control, 1)
  expect_length(fit$acceptance_ratio_treat, 1)
  expect_true(fit$acceptance_ratio_control >= 0 & fit$acceptance_ratio_control <= 1)
  expect_true(fit$acceptance_ratio_treat >= 0 & fit$acceptance_ratio_treat <= 1)
  
  # Check posterior samples
  expect_equal(dim(fit$train_predictions_sample_control), c(10, n))
  expect_equal(dim(fit$train_predictions_sample_treat), c(10, n))
  
  # Check predictions are not all constant
  expect_true(sd(fit$train_predictions) > 0)
  expect_true(sd(fit$train_predictions_control) > 0)
  expect_true(sd(fit$train_predictions_treat) > 0)
  
  # Check reproducibility
  set.seed(1)
  fit2 <- CausalShrinkageForest(
    y = time_obs,
    status = status,
    X_train_control = X_control,
    X_train_treat = X_treat,
    treatment_indicator_train = treatment,
    outcome_type = "right-censored",
    timescale = "log",
    number_of_trees_treat = 5,
    number_of_trees_control = 5,
    prior_type_control = "horseshoe",
    prior_type_treat = "horseshoe",
    local_hp_control = 0.1 / sqrt(5),
    local_hp_treat = 0.1 / sqrt(5),
    global_hp_control = 0.1 / sqrt(5),
    global_hp_treat = 0.1 / sqrt(5),
    N_post = 10,
    N_burn = 5,
    store_posterior_sample = TRUE,
    verbose = FALSE
  )
  expect_equal(fit$train_predictions, fit2$train_predictions)
})


test_that("CausalShrinkageForest works for continuous outcome with half-cauchy prior", {
  
  n <- 50
  p <- 3
  X <- matrix(runif(n * p), ncol = p)
  X_treat <- X_control <- X
  treatment <- rbinom(n, 1, X[, 1])
  tau <- 2
  y <- X[, 1] + (0.5 - treatment) * tau + rnorm(n)

  set.seed(1)
  fit <- CausalShrinkageForest(
    y = y,
    X_train_control = X_control,
    X_train_treat = X_treat,
    treatment_indicator_train = treatment,
    outcome_type = "continuous",
    number_of_trees_treat = 5,
    number_of_trees_control = 5,
    prior_type_control = "half-cauchy",
    prior_type_treat = "half-cauchy",
    local_hp_control = 1 / sqrt(5),
    local_hp_treat = 1 / sqrt(5),
    N_post = 10,
    N_burn = 5,
    store_posterior_sample = TRUE,
    verbose = FALSE
  )
  
  expect_type(fit, "list")
  expect_true("train_predictions" %in% names(fit))
  expect_length(fit$train_predictions, n)
  expect_length(fit$sigma, 10)
  fit_numeric <- unlist(fit[vapply(fit, is.numeric, logical(1))])
  expect_false(any(is.na(fit_numeric)))
  expect_true(all(is.finite(fit_numeric)))
  expect_true(sd(fit$train_predictions) > 0)
  expect_true(sd(fit$train_predictions_control) > 0)
  expect_true(sd(fit$train_predictions_treat) > 0)
  expect_equal(dim(fit$train_predictions_sample_control), c(10, n))
  expect_equal(dim(fit$train_predictions_sample_treat), c(10, n))
})

# ── treatment_coding ──────────────────────────────────────────────────────────

test_that("CausalShrinkageForest works with treatment_coding = 'binary'", {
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
    treatment_coding = "binary",
    number_of_trees_control = 5, number_of_trees_treat = 5,
    prior_type_control = "horseshoe", prior_type_treat = "horseshoe",
    local_hp_control = lh, global_hp_control = lh,
    local_hp_treat  = lh, global_hp_treat  = lh,
    N_post = 10, N_burn = 5,
    store_posterior_sample = TRUE,
    verbose = FALSE
  )

  expect_s3_class(fit, "CausalShrinkageForest")
  expect_equal(fit$treatment_coding, "binary")
  expect_length(fit$train_predictions, n)
  fit_numeric <- unlist(fit[vapply(fit, is.numeric, logical(1))])
  expect_false(any(is.na(fit_numeric)))
  expect_true(all(is.finite(fit_numeric)))
  expect_true(sd(fit$train_predictions) > 0)
})

test_that("CausalShrinkageForest works with treatment_coding = 'adaptive'", {
  n <- 50; p <- 3
  X <- matrix(runif(n * p), ncol = p)
  treatment <- rbinom(n, 1, X[, 1])
  y <- X[, 1] + treatment * 2 + rnorm(n)
  propensity <- X[, 1]  # true propensity
  lh <- 0.1 / sqrt(5)

  set.seed(1)
  fit <- CausalShrinkageForest(
    y = y,
    X_train_control = X, X_train_treat = X,
    treatment_indicator_train = treatment,
    outcome_type = "continuous",
    treatment_coding = "adaptive",
    propensity = propensity,
    number_of_trees_control = 5, number_of_trees_treat = 5,
    prior_type_control = "horseshoe", prior_type_treat = "horseshoe",
    local_hp_control = lh, global_hp_control = lh,
    local_hp_treat  = lh, global_hp_treat  = lh,
    N_post = 10, N_burn = 5,
    store_posterior_sample = TRUE,
    verbose = FALSE
  )

  expect_s3_class(fit, "CausalShrinkageForest")
  expect_equal(fit$treatment_coding, "adaptive")
  expect_length(fit$train_predictions, n)
  fit_numeric <- unlist(fit[vapply(fit, is.numeric, logical(1))])
  expect_false(any(is.na(fit_numeric)))
  expect_true(all(is.finite(fit_numeric)))
  expect_true(sd(fit$train_predictions) > 0)
})

test_that("CausalShrinkageForest errors when adaptive coding used without propensity", {
  n <- 30; p <- 3
  X <- matrix(runif(n * p), ncol = p)
  treatment <- rbinom(n, 1, 0.5)
  y <- X[, 1] + treatment * 2 + rnorm(n)
  lh <- 0.1 / sqrt(5)

  expect_error(
    CausalShrinkageForest(
      y = y,
      X_train_control = X, X_train_treat = X,
      treatment_indicator_train = treatment,
      outcome_type = "continuous",
      treatment_coding = "adaptive",
      number_of_trees_control = 5, number_of_trees_treat = 5,
      prior_type_control = "horseshoe", prior_type_treat = "horseshoe",
      local_hp_control = lh, global_hp_control = lh,
      local_hp_treat  = lh, global_hp_treat  = lh,
      N_post = 10, N_burn = 5,
      verbose = FALSE
    ),
    "propensity"
  )
})

test_that("CausalShrinkageForest works with treatment_coding = 'invariant'", {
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
    treatment_coding = "invariant",
    number_of_trees_control = 5, number_of_trees_treat = 5,
    prior_type_control = "horseshoe", prior_type_treat = "horseshoe",
    local_hp_control = lh, global_hp_control = lh,
    local_hp_treat  = lh, global_hp_treat  = lh,
    N_post = 10, N_burn = 5,
    store_posterior_sample = TRUE,
    verbose = FALSE
  )

  expect_s3_class(fit, "CausalShrinkageForest")
  expect_equal(fit$treatment_coding, "invariant")
  expect_length(fit$train_predictions, n)

  # b0 and b1 posterior draws should be returned
  expect_length(fit$b0, 10)
  expect_length(fit$b1, 10)
  expect_true(all(is.finite(fit$b0)))
  expect_true(all(is.finite(fit$b1)))

  fit_numeric <- unlist(fit[vapply(fit, is.numeric, logical(1))])
  expect_false(any(is.na(fit_numeric)))
  expect_true(all(is.finite(fit_numeric)))
  expect_true(sd(fit$train_predictions) > 0)
})


# ── S3 class and methods ──────────────────────────────────────────────────────

test_that("CausalShrinkageForest returns CausalShrinkageForest S3 object with working methods", {
  n <- 30; p <- 3
  X <- matrix(runif(n * p), ncol = p)
  treatment <- rbinom(n, 1, X[, 1])
  y <- X[, 1] + (0.5 - treatment) * 2 + rnorm(n)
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
    local_hp_treat  = lh, global_hp_treat  = lh,
    N_post = 10, N_burn = 5,
    store_posterior_sample = TRUE,
    verbose = FALSE
  )

  expect_s3_class(fit, "CausalShrinkageForest")
  expect_no_error(capture.output(print(fit)))
  expect_no_error(smry <- summary(fit))
  expect_type(smry, "list")
  expect_true(!is.null(smry$sigma))
  # ATE should be available since store_posterior_sample = TRUE
  expect_true(!is.null(smry$treatment_effect$ate))
  expect_true(!is.null(smry$treatment_effect$ate_lower))
})


# ── Bayesian bootstrap PATE ───────────────────────────────────────────────────

test_that("bayesian_bootstrap widens the ATE credible interval", {
  n <- 40; p <- 3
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
    local_hp_treat  = lh, global_hp_treat  = lh,
    N_post = 200, N_burn = 50,
    store_posterior_sample = TRUE,
    verbose = FALSE
  )

  set.seed(2); smry_pate <- summary(fit, bayesian_bootstrap = TRUE)
  smry_mate <- summary(fit, bayesian_bootstrap = FALSE)

  te_p <- smry_pate$treatment_effect
  te_m <- smry_mate$treatment_effect

  expect_true(isTRUE(te_p$bayesian_bootstrap))
  expect_false(isTRUE(te_m$bayesian_bootstrap))

  # MATE CI matches legacy rowMeans behaviour.
  ate_rowmean <- rowMeans(fit$train_predictions_sample_treat)
  expect_equal(te_m$ate_lower, unname(quantile(ate_rowmean, 0.025)))
  expect_equal(te_m$ate_upper, unname(quantile(ate_rowmean, 0.975)))

  # Posterior means track each other closely.
  expect_equal(te_p$ate, te_m$ate, tolerance = 0.2)
})


test_that(".ate_samples PATE variance decomposes correctly and beats MATE on a fixed matrix", {
  # Construct a tau matrix with clear between-observation spread so the
  # Dirichlet reweighting has room to add variance beyond the MCMC variation.
  set.seed(42)
  S <- 5000
  n <- 50
  tau_iter  <- rnorm(S, mean = 0.5, sd = 0.1)             # iteration-level signal
  tau_obs   <- rnorm(n, mean = 0,   sd = 1.0)             # across-observation spread
  tau <- matrix(tau_iter, S, n) + matrix(tau_obs, S, n, byrow = TRUE)

  mate <- ShrinkageTrees:::.ate_samples(tau, bayesian_bootstrap = FALSE)
  pate <- ShrinkageTrees:::.ate_samples(tau, bayesian_bootstrap = TRUE)

  # MATE equals rowMeans exactly.
  expect_equal(mate, rowMeans(tau))

  # With large S the PATE variance is (very reliably) larger than MATE variance,
  # because the Dirichlet reweighting injects extra variability from F_X.
  expect_gt(var(pate), var(mate))

  # Posterior means agree in expectation.
  expect_equal(mean(pate), mean(mate), tolerance = 0.01)
})


test_that("bayesian_bootstrap_ate helper returns coherent PATE and MATE", {
  n <- 40; p <- 3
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
    local_hp_treat  = lh, global_hp_treat  = lh,
    N_post = 200, N_burn = 50,
    store_posterior_sample = TRUE,
    verbose = FALSE
  )

  set.seed(3)
  bb <- bayesian_bootstrap_ate(fit)

  expect_named(bb, c("pate_mean", "pate_ci", "pate_samples",
                     "mate_mean", "mate_ci", "mate_samples", "n", "S"))
  expect_equal(bb$n, n)
  expect_equal(bb$S, 200)
  expect_length(bb$pate_samples, 200)
  expect_length(bb$mate_samples, 200)
  expect_equal(bb$mate_samples, rowMeans(fit$train_predictions_sample_treat))
  expect_true(bb$pate_ci$lower <= bb$pate_mean)
  expect_true(bb$pate_mean <= bb$pate_ci$upper)
  expect_equal(bb$pate_mean, bb$mate_mean, tolerance = 0.2)
})


test_that("bayesian_bootstrap_ate errors without stored posterior samples", {
  n <- 30; p <- 3
  X <- matrix(runif(n * p), ncol = p)
  treatment <- rbinom(n, 1, 0.5)
  y <- X[, 1] + treatment + rnorm(n)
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
    local_hp_treat  = lh, global_hp_treat  = lh,
    N_post = 10, N_burn = 5,
    store_posterior_sample = FALSE,
    verbose = FALSE
  )

  expect_error(bayesian_bootstrap_ate(fit), "store_posterior_sample")
  expect_error(bayesian_bootstrap_ate(list()), "CausalShrinkageForest")
})


# ── Multi-chain (n_chains) ────────────────────────────────────────────────────

test_that("CausalShrinkageForest n_chains > 1 pools chains correctly", {
  n <- 30; p <- 3
  X <- matrix(runif(n * p), ncol = p)
  treatment <- rbinom(n, 1, X[, 1])
  y <- X[, 1] + (0.5 - treatment) * 2 + rnorm(n)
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
    local_hp_treat  = lh, global_hp_treat  = lh,
    N_post = 10, N_burn = 5,
    n_chains = 2,
    verbose = FALSE
  )

  expect_s3_class(fit, "CausalShrinkageForest")
  expect_length(fit$sigma, 20)
  expect_equal(fit$mcmc$n_chains, 2)
  expect_length(fit$chains$acceptance_ratios_control, 2)
  expect_length(fit$chains$acceptance_ratios_treat,   2)

  # Split counts are pooled over both chains, one row per retained draw
  expect_equal(dim(fit$split_counts_control), c(20, p))
  expect_equal(dim(fit$split_counts_treat),   c(20, p))
  expect_false(any(c("store_split_counts_control", "store_split_counts_treat")
                   %in% names(fit)))
})


# ── Treatment weights in the standard-prior engine (fixed in 2.1.1) ───────────
#
# The treatment forest fits (y - mu(x)) / b_i with weights b_i^2. Before
# 2.1.1 the engine behind the "standard" and "dirichlet" priors ignored those
# weights:
#   * binary coding: controls (b = 0) entered as residual 0 with full weight,
#     pulling the effect to about tau * p / (1 + p) = tau / 3 here;
#   * centered coding: the effect was overconfident and sigma collapsed.
#
# The signal is strong (n = 400, effect 2, noise SD 0.5). Over three seeds
# and two generators the correct fit gave effects of 1.88 to 2.06 and noise
# SDs of 0.44 to 0.49; the code before the fix gave an effect of 0.59
# (binary) and noise SDs of 0.81 (binary) and 0.28 (centered). The
# tolerances sit well away from both, so the tests hold for any seed and any
# random number generator.

for (coding in c("binary", "centered")) {
  test_that(paste0("standard-prior treatment forest uses the treatment weights (",
                   coding, " coding)"), {
    skip_on_cran()

    set.seed(2025)
    n <- 400
    p <- 3
    tau <- 2
    sigma_true <- 0.5
    X <- matrix(runif(n * p), ncol = p)
    treatment <- rbinom(n, 1, 0.5)
    y <- X[, 1] + treatment * tau + rnorm(n, sd = sigma_true)

    fit <- CausalShrinkageForest(
      y = y,
      X_train_control = X,
      X_train_treat = X,
      treatment_indicator_train = treatment,
      outcome_type = "continuous",
      number_of_trees_control = 50,
      number_of_trees_treat = 20,
      prior_type_control = "standard",
      prior_type_treat = "standard",
      local_hp_control = 2 / sqrt(50),
      local_hp_treat = 1 / sqrt(20),
      treatment_coding = coding,
      N_post = 300,
      N_burn = 300,
      verbose = FALSE
    )

    # Average effect: about 2 when the weights are used, about 0.6 when not
    expect_lt(abs(mean(fit$train_predictions_treat) - tau), 0.5)

    # Noise SD: about 0.44 to 0.49 when the weights are used. Before the fix
    # it was 0.81 (binary) and 0.28 (centered).
    expect_lt(abs(mean(fit$sigma) / sigma_true - 1), 0.25)
  })
}


# ── The control forest uses the current censored times ───────────────────────
#
# Up to 2.1.2 the control forest was fitted to the censored times of one sweep
# earlier. The test makes that lag visible. With a constant covariate no tree
# can split, so each forest is a single mean, and the prior keeps the treatment
# effect near zero. About 93% of the outcomes are censored, so each draw of the
# control mean depends strongly on the previous one. With the lag, the even and
# odd sweeps form two separate chains and the lag-1 autocorrelation is zero.
#
# In a stand-alone simulation of this design over eight seeds, the lag-1
# autocorrelation was 0.58 to 0.77, and -0.06 to 0.08 with the lag.

test_that("the control forest is fitted to the current censored times", {
  skip_on_cran()

  set.seed(2026)
  n      <- 100
  cutoff <- -1.5
  log_t  <- rnorm(n)
  X      <- matrix(1, nrow = n, ncol = 1)

  fit <- CausalShrinkageForest(
    y = pmin(log_t, cutoff),
    status = as.integer(log_t <= cutoff),
    X_train_control = X,
    X_train_treat = X,
    treatment_indicator_train = rbinom(n, 1, 0.5),
    outcome_type = "right-censored",
    timescale = "log",
    number_of_trees_control = 1,
    number_of_trees_treat = 1,
    prior_type_control = "standard",
    prior_type_treat = "standard",
    local_hp_control = 1,
    local_hp_treat = 0.01,
    sigma = 1,
    N_post = 2000,
    N_burn = 200,
    store_posterior_sample = TRUE,
    verbose = FALSE
  )

  mu <- fit$train_predictions_sample_control[, 1]
  expect_gt(cor(mu[-1], mu[-length(mu)]), 0.3)
})
