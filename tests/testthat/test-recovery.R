# Recovery of a known truth with the horseshoe and half-Cauchy priors, for the
# fitted models and for predict().
#
# The data are simulated from a known function with a strong signal. The model is
# evaluated at new covariate values. An intercept-only model has an RMSE equal to
# the SD of the true function, so the bounds on the RMSE are fractions of that SD.
# The chains are longer than in the other tests, so CRAN skips this file.

# `fit` is a list with mean, lower and upper (95% intervals) per observation
expect_recovery <- function(fit, truth, max_rmse, case) {
  rmse     <- sqrt(mean((fit$mean - truth)^2))
  coverage <- mean(fit$lower <= truth & truth <= fit$upper)
  width    <- mean(fit$upper - fit$lower)

  expect_lt(rmse, max_rmse * sd(truth), label = paste("RMSE,", case))
  expect_gt(coverage, 0.8, label = paste("Coverage,", case))
  # Wide intervals would cover the truth without any recovery
  expect_lt(width, 4 * max_rmse * sd(truth), label = paste("Width,", case))
}

summarise_draws <- function(draws) {
  list(mean  = colMeans(draws),
       lower = apply(draws, 2, quantile, 0.025),
       upper = apply(draws, 2, quantile, 0.975))
}

single_priors <- list(
  horseshoe     = list(prior_type = "horseshoe"),   # default scales
  `half-cauchy` = list(prior_type = "half-cauchy", local_hp = 1 / sqrt(50))
)

# Two of the ten covariates matter
single_data <- function() {
  set.seed(1)
  n     <- 300
  X     <- matrix(runif(n * 10), ncol = 10)
  X_new <- matrix(runif(200 * 10), ncol = 10)
  f     <- function(X) 3 * X[, 1] + 2 * (X[, 2] > 0.5)
  list(X = X, X_new = X_new, f_new = f(X_new), sigma = 0.5,
       y = f(X) + rnorm(n, sd = 0.5))
}

# Fit with each prior and check the fit, predict() and sigma
check_single <- function(outcome, d) {
  for (prior in names(single_priors)) {
    set.seed(2)
    fit <- do.call(ShrinkageTrees, c(outcome, single_priors[[prior]], list(
      X_train = d$X, X_test = d$X_new, number_of_trees = 50,
      N_post = 100, N_burn = 100, store_posterior_sample = TRUE,
      verbose = FALSE
    )))
    pred <- predict(fit, newdata = d$X_new)

    expect_recovery(summarise_draws(fit$test_predictions_sample), d$f_new,
                    max_rmse = 1 / 3, case = paste(prior, "fit"))
    expect_recovery(pred, d$f_new,
                    max_rmse = 1 / 3, case = paste(prior, "predict()"))
    # No systematic shift, for instance from ignoring the censoring
    expect_lt(abs(mean(pred$mean - d$f_new)), 0.15, label = paste("Bias,", prior))
    expect_lt(abs(mean(fit$sigma) / d$sigma - 1), 0.2,
              label = paste("Relative error of sigma,", prior))
  }
}

test_that("a known function is recovered for a continuous outcome", {
  skip_on_cran()
  d <- single_data()
  check_single(list(y = d$y, outcome_type = "continuous"), d)
})

test_that("a known function is recovered for a right-censored outcome", {
  skip_on_cran()
  d <- single_data()
  # About 30% censored. Treating these times as events would shift the mean of
  # the log times by about 0.3.
  log_cens <- rnorm(length(d$y), mean = 3.5)
  check_single(list(y = exp(pmin(d$y, log_cens)),
                    status = as.numeric(d$y <= log_cens),
                    outcome_type = "right-censored"), d)
})

test_that("a known function is recovered for an interval-censored outcome", {
  skip_on_cran()
  d <- single_data()
  # Inspections at every 0.5 on the log scale, up to 4
  left  <- pmin(floor(d$y / 0.5) * 0.5, 4)
  right <- ifelse(left == 4, Inf, left + 0.5)
  check_single(list(left_time = exp(left), right_time = exp(right),
                    outcome_type = "interval-censored"), d)
})

test_that("known probabilities are recovered for a binary outcome", {
  skip_on_cran()
  set.seed(1)
  n     <- 500
  X     <- matrix(runif(n * 10), ncol = 10)
  X_new <- matrix(runif(200 * 10), ncol = 10)
  prob  <- function(X) pnorm(-1 + 2.5 * (X[, 1] > 0.5))   # 0.16 or 0.93
  y     <- rbinom(n, 1, prob(X))

  for (prior in names(single_priors)) {
    set.seed(2)
    fit <- do.call(ShrinkageTrees, c(single_priors[[prior]], list(
      y = y, X_train = X, X_test = X_new, outcome_type = "binary",
      number_of_trees = 50, N_post = 100, N_burn = 100,
      store_posterior_sample = TRUE, verbose = FALSE
    )))
    expect_recovery(summarise_draws(fit$test_probabilities_sample), prob(X_new),
                    max_rmse = 1 / 3, case = paste(prior, "fit"))
    expect_recovery(predict(fit, newdata = X_new), prob(X_new),
                    max_rmse = 1 / 3, case = paste(prior, "predict()"))
  }
})

test_that("known treatment effects are recovered by CausalHorseForest()", {
  skip_on_cran()
  set.seed(1)
  n     <- 500
  X     <- matrix(runif(n * 5), ncol = 5)
  X_new <- matrix(runif(200 * 5), ncol = 5)
  tau   <- function(X) 1 + 1.5 * (X[, 2] > 0.5)

  # X1 affects both the treatment and the outcome, so the difference in means
  # is about 0.3 too large
  trt <- rbinom(n, 1, 0.25 + 0.5 * X[, 1])
  y   <- 2 * X[, 1] + trt * tau(X) + rnorm(n, sd = 0.5)
  log_cens <- rnorm(n, mean = 3)   # about 25% censored

  outcomes <- list(
    continuous       = list(y = y, outcome_type = "continuous"),
    `right-censored` = list(y = exp(pmin(y, log_cens)),
                            status = as.numeric(y <= log_cens),
                            outcome_type = "right-censored")
  )

  for (outcome in names(outcomes)) {
    set.seed(2)
    fit <- do.call(CausalHorseForest, c(outcomes[[outcome]], list(
      X_train_control = X, X_train_treat = X, treatment_indicator_train = trt,
      X_test_control = X_new, X_test_treat = X_new,
      treatment_indicator_test = rep(1, nrow(X_new)),
      number_of_trees = 50, N_post = 100, N_burn = 100,
      store_posterior_sample = TRUE, verbose = FALSE
    )))
    pred <- predict(fit, newdata_control = X_new, newdata_treat = X_new)

    expect_recovery(summarise_draws(fit$test_predictions_sample_treat),
                    tau(X_new), max_rmse = 1 / 2, case = paste(outcome, "fit"))
    expect_recovery(pred$cate, tau(X_new), max_rmse = 1 / 2,
                    case = paste(outcome, "predict()"))
    expect_lt(abs(pred$ate$mean - mean(tau(X_new))), 0.2,
              label = paste("Error of the ATE,", outcome))
    expect_lt(abs(mean(fit$sigma) / 0.5 - 1), 0.2,
              label = paste("Relative error of sigma,", outcome))
  }
})
