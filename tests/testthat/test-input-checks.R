# Checks of the arguments, added in 2.2.0.
# None of them changes the result of a valid call.

small <- list(number_of_trees = 5, N_post = 10, N_burn = 5, verbose = FALSE)

fit_horse <- function(d, ...) {
  args <- utils::modifyList(
    c(list(y = d$y_cont, X_train = d$X, outcome_type = "continuous"), small),
    list(...), keep.null = TRUE)
  do.call(HorseTrees, args)
}

fit_causal <- function(d, ...) {
  args <- utils::modifyList(
    c(list(y = d$y_causal, X_train_control = d$X, X_train_treat = d$X,
           treatment_indicator_train = d$trt, outcome_type = "continuous"),
      small),
    list(...), keep.null = TRUE)
  do.call(CausalHorseForest, args)
}


# ── Timescale ────────────────────────────────────────────────────────────

test_that("a misspelled timescale gives an error", {
  d <- refactor_data(601)

  expect_error(fit_horse(d, y = d$time, status = d$status,
                         outcome_type = "right-censored", timescale = "Time"),
               "should be one of")
  expect_error(fit_causal(d, y = d$time, status = d$status,
                          outcome_type = "right-censored", timescale = "logs"),
               "should be one of")
  expect_error(SurvivalBART(time = d$time, status = d$status, X_train = d$X,
                            timescale = "Time", number_of_trees = 5,
                            N_post = 10, N_burn = 5, verbose = FALSE),
               "should be one of")
  expect_error(SurvivalBCF(time = d$time, status = d$status, X_train = d$X,
                           treatment = d$trt, timescale = "Time",
                           N_post = 10, N_burn = 5, verbose = FALSE),
               "should be one of")

  # The two valid values still work
  for (ts in c("time", "log")) {
    y <- if (ts == "time") d$time else log(d$time)
    fit <- fit_horse(d, y = y, status = d$status,
                     outcome_type = "right-censored", timescale = ts)
    expect_identical(fit$timescale, ts)
  }
})


# ── Outcome, covariates and sampler settings ─────────────────────────────

test_that("missing or invalid outcome values give a clear error", {
  d <- refactor_data(602)

  y_na <- d$y_cont; y_na[2] <- NA
  expect_error(fit_horse(d, y = y_na), "'y' contains missing values")
  expect_error(fit_causal(d, y = y_na), "'y' contains missing values")
  expect_error(fit_horse(d, y = as.character(d$y_cont)), "'y' must be numeric")

  y_inf <- d$y_cont; y_inf[1] <- Inf
  expect_error(fit_horse(d, y = y_inf), "'y' contains infinite values")

  # Survival times: a missing time, a missing status, a status that is not 0/1
  t_na <- d$time; t_na[3] <- NA
  expect_error(fit_horse(d, y = t_na, status = d$status,
                         outcome_type = "right-censored"),
               "'y' contains missing values")
  s_na <- d$status; s_na[4] <- NA
  expect_error(fit_horse(d, y = d$time, status = s_na,
                         outcome_type = "right-censored"),
               "'status' contains missing values")
  expect_error(fit_horse(d, y = d$time, status = d$status + 1,
                         outcome_type = "right-censored"),
               "'status' must contain only 0")
  expect_error(SurvivalBART(time = t_na, status = d$status, X_train = d$X,
                            number_of_trees = 5, N_post = 10, N_burn = 5,
                            verbose = FALSE),
               "'time' contains missing values")

  # Interval bounds: Inf is an open right end, NA is not allowed
  l_na <- d$left; l_na[1] <- NA
  expect_error(fit_horse(d, y = NULL, left_time = l_na, right_time = d$right,
                         outcome_type = "interval-censored"),
               "'left_time' contains missing values")
  r_na <- d$right; r_na[1] <- NA
  expect_error(fit_horse(d, y = NULL, left_time = d$left, right_time = r_na,
                         outcome_type = "interval-censored"),
               "'right_time' contains missing values")
  expect_true(any(is.infinite(d$right)))
  fit <- fit_horse(d, y = NULL, left_time = d$left, right_time = d$right,
                   outcome_type = "interval-censored")
  expect_length(fit$train_predictions, d$n)
})

test_that("covariates that are not finite numbers give an error", {
  d <- refactor_data(603)

  X_df <- data.frame(a = d$X[, 1], b = factor(rep(c("u", "v"), d$n / 2)))
  expect_error(fit_horse(d, X_train = X_df), "X_train must be numeric")
  expect_error(fit_causal(d, X_train_treat = X_df),
               "X_train_treat must be numeric")

  X_inf <- d$X; X_inf[2, 1] <- Inf
  expect_error(fit_horse(d, X_train = X_inf),
               "X_train contains infinite values")

  # A numeric data frame and a logical matrix are still accepted
  expect_s3_class(fit_horse(d, X_train = as.data.frame(d$X)), "ShrinkageTrees")
  expect_s3_class(fit_horse(d, X_train = d$X > 0.5), "ShrinkageTrees")
})

test_that("sampler settings outside their range give an error", {
  d <- refactor_data(604)

  expect_error(fit_horse(d, p_grow = 0.7, p_prune = 0.7), "p_grow and p_prune")
  expect_error(fit_horse(d, p_grow = 0), "p_grow and p_prune")
  expect_error(fit_causal(d, p_grow = 0.6, p_prune = 0.6),
               "p_grow and p_prune")
  expect_error(fit_horse(d, N_post = 0), "N_post must be")
  expect_error(fit_horse(d, N_burn = -1), "N_burn must be")
  expect_error(fit_horse(d, number_of_trees = 0), "at least 1")

  # The limits themselves are valid
  expect_s3_class(fit_horse(d, p_grow = 0.5, p_prune = 0.5, N_burn = 0),
                  "ShrinkageTrees")

  fit <- fit_horse(d)
  expect_error(predict(fit, newdata = d$X_test, level = 1.5), "'level'")
  expect_error(predict(fit, newdata = d$X_test, level = 0), "'level'")
})


# ── Test data of a causal fit ────────────────────────────────────────────

test_that("test data of a causal fit are checked", {
  d     <- refactor_data(605)
  n_new <- nrow(d$X_test)
  e_new <- seq(0.2, 0.8, length.out = n_new)

  adaptive <- function(...)
    fit_causal(d, X_test_control = d$X_test, X_test_treat = d$X_test,
               treatment_coding = "adaptive", propensity = d$propensity, ...)

  # One propensity score per test row
  expect_error(adaptive(propensity_test = 0.5), "propensity_test")
  expect_error(adaptive(propensity_test = c(e_new, 0.5)), "propensity_test")
  e_na <- e_new; e_na[1] <- NA
  expect_error(adaptive(propensity_test = e_na), "propensity_test")
  expect_no_warning(fit <- adaptive(propensity_test = e_new))
  expect_length(fit$test_predictions, n_new)

  # Without it 0.5 is used, and the user is told
  expect_warning(fit <- adaptive(), "propensity_test")
  expect_length(fit$test_predictions_treat, n_new)

  # Other codings do not need it
  expect_no_warning(
    fit_causal(d, X_test_control = d$X_test, X_test_treat = d$X_test))

  # Both test matrices, or neither
  expect_error(fit_causal(d, X_test_control = d$X_test), "Supply both")
  expect_error(fit_causal(d, X_test_treat = d$X_test), "Supply both")

  expect_error(
    fit_causal(d, X_test_control = d$X_test, X_test_treat = d$X_test,
               treatment_indicator_test = rep(2, n_new)),
    "treatment_indicator_test must contain only 0 and 1")

  p_na <- d$propensity; p_na[1] <- NA
  expect_error(fit_causal(d, treatment_coding = "adaptive", propensity = p_na),
               "'propensity' must be numeric")
})


# ── Blank column names ───────────────────────────────────────────────────

test_that(".clean_names fills blank names and removes duplicates", {
  expect_identical(.clean_names(NULL, 3), c("X1", "X2", "X3"))
  expect_identical(.clean_names(c("propensity", "", NA), 3),
                   c("propensity", "X2", "X3"))
  expect_identical(.clean_names(c("a", "b"), 2), c("a", "b"))
  expect_identical(.clean_names(c("a", "a"), 2), c("a", "a.1"))
  # A vector of the wrong length is not used
  expect_identical(.clean_names("a", 2), c("X1", "X2"))
})

test_that("a propensity column next to unnamed covariates gets usable labels", {
  d <- refactor_data(606)
  expect_null(colnames(d$X))

  set.seed(1)
  fit <- SurvivalShrinkageBCF(
    time = d$time, status = d$status, X_train = d$X, treatment = d$trt,
    propensity = plogis(d$X[, 1] - 0.5),
    number_of_trees_control = 5, number_of_trees_treat = 5,
    N_post = 20, N_burn = 10, verbose = FALSE
  )
  # cbind(propensity, X) names only the first column
  expect_identical(colnames(fit$data$X_train_control),
                   c("propensity", rep("", d$p)))

  expected <- c("propensity", paste0("X", 2:(d$p + 1)))
  smry <- summary(fit, bayesian_bootstrap = FALSE)
  expect_setequal(names(smry$variable_importance_control), expected)
  expect_setequal(names(smry$variable_importance_treat),
                  paste0("X", seq_len(d$p)))

  skip_if_not_installed("ggplot2")
  # Up to 2.2.0 the blank names were duplicated factor levels, an error
  p <- plot(fit, type = "vi", forest = "control")
  expect_setequal(levels(p$data$variable), expected)
})

test_that("posterior_projection can select covariates next to a propensity column", {
  d <- refactor_data(607)

  set.seed(1)
  fit <- CausalHorseForest(
    y = d$y_causal, X_train_control = cbind(propensity = d$propensity, d$X),
    X_train_treat = d$X, treatment_indicator_train = d$trt,
    number_of_trees = 5, N_post = 20, N_burn = 10,
    store_posterior_sample = TRUE, verbose = FALSE
  )
  pp <- posterior_projection(fit, target = "prognostic", family = "linear",
                             covariates = c("X2", "X3"))
  expect_true(all(c("X2", "X3") %in% colnames(pp$coefficients)))
})


# ── Draws of the step-height SD ──────────────────────────────────────────

test_that("the draws of the step-height SD are kept draws on the outcome scale", {
  d <- refactor_data(608)

  fit_bcf <- function(y, n_chains = 1) {
    set.seed(1)
    CausalShrinkageForest(
      y = y, X_train_control = d$X, X_train_treat = d$X,
      treatment_indicator_train = d$trt, outcome_type = "continuous",
      prior_type_control = "standard-halfcauchy", prior_type_treat = "standard",
      local_hp_treat = 0.3,
      number_of_trees_control = 5, number_of_trees_treat = 5,
      N_post = 20, N_burn = 10, n_chains = n_chains, verbose = FALSE
    )
  }

  fit <- fit_bcf(d$y_causal)
  eta <- fit$global_parameters_control
  # Burn-in is dropped, as for sigma
  expect_length(eta, 20)
  expect_true(all(is.finite(eta) & eta > 0))
  # Only this forest has the half-Cauchy prior
  expect_null(fit$global_parameters_treat)

  # Another unit of the outcome scales the draws, as it scales sigma
  fit10 <- fit_bcf(10 * d$y_causal)
  expect_equal(fit10$sigma, 10 * fit$sigma)
  expect_equal(fit10$global_parameters_control, 10 * eta)

  # The draws of all chains are kept
  fit2 <- fit_bcf(d$y_causal, n_chains = 2)
  expect_length(fit2$global_parameters_control, 40)
  expect_length(fit2$sigma, 40)
})


# ── One covariate as a vector in the survival BCF wrappers ───────────────

test_that("the survival BCF wrappers accept a single covariate as a vector", {
  d <- refactor_data(609)
  x <- d$X[, 1]

  fit <- SurvivalBCF(time = d$time, status = d$status, X_train = x,
                     treatment = d$trt,
                     number_of_trees_control = 5, number_of_trees_treat = 5,
                     N_post = 10, N_burn = 5, verbose = FALSE)
  expect_s3_class(fit, "CausalShrinkageForest")
  expect_equal(fit$data_info$p_treat, 1)
  expect_length(fit$train_predictions_treat, d$n)

  fit <- SurvivalShrinkageBCF(time = d$time, status = d$status, X_train = x,
                              treatment = d$trt, propensity = d$propensity,
                              number_of_trees_control = 5,
                              number_of_trees_treat = 5,
                              N_post = 10, N_burn = 5, verbose = FALSE)
  expect_equal(fit$data_info$p_control, 2)
  expect_equal(fit$data_info$p_treat, 1)
})


# ── Trace and density plots need draws of sigma ──────────────────────────

test_that("trace and density plots explain why there is nothing to plot", {
  skip_if_not_installed("ggplot2")
  d <- refactor_data(610)

  fit_fixed <- fit_horse(d, sigma = 1)
  expect_error(plot(fit_fixed, type = "trace"), "sigma was fixed")
  expect_error(plot(fit_fixed, type = "density"), "sigma was fixed")

  fit_bin <- fit_horse(d, y = d$y_bin, outcome_type = "binary")
  expect_error(plot(fit_bin, type = "trace"), "binary outcome has no sigma")

  fit_c <- fit_causal(d, sigma = 1)
  expect_error(plot(fit_c, type = "trace"), "sigma was fixed")
})


# ── predict() does not need the stored draws ─────────────────────────────

test_that("predict() works without stored posterior draws", {
  d <- refactor_data(611)

  fit <- fit_horse(d, store_posterior_sample = FALSE)
  expect_null(fit$train_predictions_sample)
  pred <- predict(fit, newdata = d$X_test)
  expect_length(pred$mean, nrow(d$X_test))

  fit_c <- fit_causal(d, store_posterior_sample = FALSE)
  pred_c <- predict(fit_c, newdata_control = d$X_test,
                    newdata_treat = d$X_test)
  expect_length(pred_c$cate$mean, nrow(d$X_test))
})


# ── Test draws of a causal fit with two chains ───────────────────────────

test_that("a causal fit with two chains pools the test draws", {
  d     <- refactor_data(612)
  n_new <- nrow(d$X_test)

  set.seed(1)
  fit <- fit_causal(d, X_test_control = d$X_test, X_test_treat = d$X_test,
                    n_chains = 2, store_posterior_sample = TRUE)
  expect_equal(dim(fit$test_predictions_sample_control), c(20, n_new))
  expect_equal(dim(fit$test_predictions_sample_treat), c(20, n_new))
  expect_equal(fit$test_predictions_control,
               colMeans(fit$test_predictions_sample_control))
  expect_equal(fit$test_predictions_treat,
               colMeans(fit$test_predictions_sample_treat))
  expect_length(fit$test_predictions, n_new)
  # The two chains are not copies of each other
  expect_false(identical(fit$test_predictions_sample_treat[1:10, ],
                         fit$test_predictions_sample_treat[11:20, ]))
})


# ── Found by a stress test with odd input ────────────────────────────────────

test_that("data without rows give an error", {
  d     <- refactor_data(613)
  empty <- d$X[0, , drop = FALSE]

  expect_error(fit_horse(d, X_train = empty),
               "X_train must have at least one row")
  expect_error(fit_horse(d, X_test = empty),
               "X_test must have at least one row")
  expect_error(fit_causal(d, X_train_control = empty),
               "X_train_control must have at least one row")
  expect_error(fit_causal(d, X_test_control = empty, X_test_treat = empty),
               "X_test_control must have at least one row")

  fit <- fit_horse(d)
  expect_error(predict(fit, newdata = empty),
               "newdata must have at least one row")
  fit_c <- fit_causal(d)
  expect_error(predict(fit_c, newdata_control = empty, newdata_treat = empty),
               "newdata_control must have at least one row")
})

test_that("sigma must be a single positive number", {
  d <- refactor_data(614)

  for (bad in list(0, -1, c(1, 2), NA_real_, Inf, "1")) {
    expect_error(fit_horse(d, sigma = bad), "'sigma' must be")
    expect_error(fit_causal(d, sigma = bad), "'sigma' must be")
  }

  # A valid value is used as given
  expect_identical(fit_horse(d, sigma = 0.5)$sigma, 0.5)
})

test_that("an outcome without variation gives a clear error", {
  d       <- refactor_data(615)
  y_const <- rep(3, d$n)

  expect_error(fit_horse(d, y = y_const), "could not be estimated")
  expect_error(fit_causal(d, y = y_const), "could not be estimated")

  # One observation has no standard deviation
  expect_error(fit_horse(d, y = 1.5, X_train = d$X[1, , drop = FALSE]),
               "could not be estimated")

  # A fixed sigma needs no estimate
  expect_s3_class(fit_horse(d, y = y_const, sigma = 1), "ShrinkageTrees")
})

test_that("summary() works for a fit with one posterior draw", {
  d <- refactor_data(616)

  fit <- fit_horse(d, N_post = 1, N_burn = 0)
  s   <- summary(fit)
  expect_s3_class(s, "summary.ShrinkageTrees")
  expect_null(s$diagnostics)
  expect_output(print(s), "sigma")

  # Also with one draw per chain
  set.seed(1)
  fit_2 <- fit_horse(d, N_post = 1, N_burn = 0, n_chains = 2)
  expect_null(summary(fit_2)$diagnostics)

  # Two draws are enough for the diagnostics
  skip_if_not_installed("coda")
  expect_named(summary(fit_horse(d, N_post = 2, N_burn = 0))$diagnostics,
               c("ess", "rhat"))
})
