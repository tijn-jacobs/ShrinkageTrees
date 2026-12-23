test_that("SurvivalBCF works for right-censored survival outcome", {
  
  n <- 50
  p <- 3
  
  # Generate covariates
  set.seed(123)
  X <- matrix(rnorm(n * p), ncol = p)
  treatment <- rbinom(n, 1, 0.5)
  
  # Generate AFT-style log survival times
  tau <- -0.5   # protective effect
  log_T0 <- 0.5 * X[, 1] + rnorm(n)
  log_T  <- log_T0 + treatment * tau
  true_time <- exp(log_T)
  
  # Censoring
  censor_time <- rexp(n, rate = 0.2)
  time_obs <- pmin(true_time, censor_time)
  status <- as.integer(true_time <= censor_time)
  
  # Fit model
  set.seed(1)
  fit <- SurvivalBCF(
    time = time_obs,
    status = status,
    X_train = X,
    treatment = treatment,
    timescale = "log",
    N_post = 10,
    N_burn = 5,
    verbose = FALSE
  )
  
  # --------------------
  # Basic structure
  # --------------------
  expect_type(fit, "list")
  
  expect_true("train_predictions" %in% names(fit))
  expect_true("train_predictions_control" %in% names(fit))
  expect_true("train_predictions_treat" %in% names(fit))
  expect_true("sigma" %in% names(fit))
  
  # --------------------
  # Dimensions
  # --------------------
  expect_length(fit$train_predictions, n)
  expect_length(fit$train_predictions_control, n)
  expect_length(fit$train_predictions_treat, n)
  expect_length(fit$sigma, 10)
  
  # --------------------
  # Numerical sanity
  # --------------------
  fit_numeric <- unlist(fit[vapply(fit, is.numeric, logical(1))])
  expect_false(any(is.na(fit_numeric)))
  expect_true(all(is.finite(fit_numeric)))
  expect_true(all(fit$sigma > 0))
  
  # --------------------
  # Posterior samples
  # --------------------
  expect_true("train_predictions_sample_control" %in% names(fit))
  expect_true("train_predictions_sample_treat" %in% names(fit))
  
  expect_equal(dim(fit$train_predictions_sample_control), c(10, n))
  expect_equal(dim(fit$train_predictions_sample_treat), c(10, n))
  
  # --------------------
  # Non-degeneracy
  # --------------------
  expect_true(sd(fit$train_predictions) > 0)
  expect_true(sd(fit$train_predictions_control) > 0)
  expect_true(sd(fit$train_predictions_treat) > 0)
  
  # --------------------
  # Reproducibility
  # --------------------
  set.seed(1)
  fit2 <- SurvivalBCF(
    time = time_obs,
    status = status,
    X_train = X,
    treatment = treatment,
    timescale = "log",
    N_post = 10,
    N_burn = 5,
    verbose = FALSE
  )
  
  expect_equal(fit$train_predictions, fit2$train_predictions)
})


test_that("the prior SD of the treatment forest follows the SD of the log times", {
  set.seed(31)
  n <- 40
  X <- matrix(rnorm(n * 2), ncol = 2)
  treatment <- rep(0:1, n / 2)
  log_time <- 0.5 * X[, 1] + rnorm(n)
  status <- rep(c(1, 1, 1, 0), n / 4)

  fit_bcf <- function(fun, log_time) {
    fun(time = log_time, status = status, X_train = X, treatment = treatment,
        timescale = "log", number_of_trees_control = 5,
        number_of_trees_treat = 4, N_post = 10, N_burn = 5, verbose = FALSE)
  }

  for (fun in list(SurvivalBCF, SurvivalShrinkageBCF)) {
    fit   <- fit_bcf(fun, log_time)
    fit_3 <- fit_bcf(fun, 3 * log_time)

    # The sampler works in units of sigma_hat. There the SD of one step height
    # is 1 / (0.674 * sqrt(trees)), whatever the data
    expect_equal(fit$args$treat$param1, 1 / (0.674 * sqrt(4)))
    expect_equal(fit_3$args$treat$param1, 1 / (0.674 * sqrt(4)))

    # So on the log-time scale the prior SD of the treatment effect is
    # sigma_hat / 0.674, and it triples with the log times
    expect_equal(fit_3$preprocess$sigma_hat, 3 * fit$preprocess$sigma_hat,
                 tolerance = 1e-3)
  }
})
