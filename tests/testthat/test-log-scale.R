# Survival results are on the log-time scale.
#
# timescale only describes the input. Up to 2.1.2 a fit with timescale = "time"
# returned exponentiated predictions, and a multi-chain fit averaged the
# exponentiated draws while a single chain took the exponential of the mean.

# Fits that should not depend on timescale. Each takes the times on the scale
# given by ts, and unit rescales the times.
survival_fits <- function(d) {
  to_input <- function(x, ts, unit) if (ts == "time") unit * x else log(unit * x)
  mcmc <- list(N_post = 15, N_burn = 5, store_posterior_sample = TRUE,
               verbose = FALSE)

  # The right-censored and the interval-censored version of one model
  both <- function(fun, args, time_arg = "y", set_type = TRUE) {
    run <- function(type) function(ts, unit = 1) {
      times <- if (type == "right-censored") {
        c(setNames(list(to_input(d$time, ts, unit)), time_arg),
          list(status = d$status))
      } else {
        list(left_time  = to_input(d$left,  ts, unit),
             right_time = to_input(d$right, ts, unit))
      }
      set.seed(1)
      do.call(fun, c(times, args, mcmc, list(timescale = ts),
                     if (set_type) list(outcome_type = type)))
    }
    list(right = run("right-censored"), interval = run("interval-censored"))
  }

  single <- list(X_train = d$X, X_test = d$X_test, number_of_trees = 5)
  bcf    <- list(X_train = d$X, treatment = d$trt,
                 number_of_trees_control = 5, number_of_trees_treat = 5)

  list(
    HorseTrees   = both(HorseTrees, single),
    SurvivalBART = both(SurvivalBART, single, "time", set_type = FALSE),
    SurvivalDART = both(SurvivalDART, single, "time", set_type = FALSE),
    CausalHorseForest = both(CausalHorseForest, list(
      X_train_control = d$X, X_train_treat = d$X, X_test_control = d$X_test,
      X_test_treat = d$X_test, treatment_indicator_train = d$trt,
      number_of_trees = 5)),
    SurvivalBCF  = both(SurvivalBCF, bcf, "time", set_type = FALSE),
    SurvivalShrinkageBCF = both(SurvivalShrinkageBCF, bcf, "time",
                                set_type = FALSE)
  )
}

test_that("times and log times give the same fit", {
  fits <- survival_fits(refactor_data(601))

  # Everything except the record of the input
  results <- function(fit) {
    fit$call      <- NULL
    fit$timescale <- NULL
    fit
  }
  for (model in names(fits)) {
    for (type in names(fits[[model]])) {
      fit <- fits[[model]][[type]]
      expect_equal(results(fit("time")), results(fit("log")),
                   info = paste(model, type))
    }
  }
})

# Another time unit adds a constant to the log times. Up to 2.1.2 the prior of
# the treatment effect in the two BCF wrappers depended on the unit.
test_that("the time unit only shifts the predictions", {
  fits <- survival_fits(refactor_data(602))
  unit <- 365

  for (model in names(fits)) {
    for (type in names(fits[[model]])) {
      info <- paste(model, type)
      one  <- fits[[model]][[type]]("time")
      big  <- fits[[model]][[type]]("time", unit = unit)

      expect_equal(big$train_predictions, one$train_predictions + log(unit),
                   tolerance = 1e-6, info = info)
      expect_equal(big$sigma, one$sigma, tolerance = 1e-6, info = info)
      expect_equal(big$train_predictions_treat, one$train_predictions_treat,
                   tolerance = 1e-6, info = info)
    }
  }
})

test_that("reported means are the means of the stored draws", {
  d <- refactor_data(603)

  for (n_chains in 1:2) {
    fit <- HorseTrees(
      y = d$time, status = d$status, X_train = d$X, X_test = d$X_test,
      outcome_type = "right-censored", timescale = "time",
      number_of_trees = 5, N_post = 15, N_burn = 5, n_chains = n_chains,
      store_posterior_sample = TRUE, verbose = FALSE
    )
    expect_equal(fit$train_predictions, colMeans(fit$train_predictions_sample))
    expect_equal(fit$test_predictions,  colMeans(fit$test_predictions_sample))

    causal <- CausalHorseForest(
      y = d$time, status = d$status, X_train_control = d$X, X_train_treat = d$X,
      treatment_indicator_train = d$trt, outcome_type = "right-censored",
      timescale = "time", number_of_trees = 5, N_post = 15, N_burn = 5,
      n_chains = n_chains, store_posterior_sample = TRUE, verbose = FALSE
    )
    for (part in c("control", "treat")) {
      expect_equal(
        causal[[paste0("train_predictions_", part)]],
        colMeans(causal[[paste0("train_predictions_sample_", part)]])
      )
    }
  }
})

test_that("sigma is on the log-time scale in fits, predictions and curves", {
  d      <- refactor_data(604)
  t_grid <- c(0.5, 1, 2, 4)

  fit_chains <- function(n_chains) {
    set.seed(1)
    HorseTrees(
      y = d$time^3, status = d$status, X_train = d$X, X_test = d$X_test,
      outcome_type = "right-censored", timescale = "time",
      number_of_trees = 5, N_post = 15, N_burn = 5, n_chains = n_chains,
      store_posterior_sample = TRUE, verbose = FALSE
    )
  }
  curve_by_hand <- function(mu, sigma) {
    log_t <- outer(rep(1, length(sigma)), log(t_grid))
    colMeans(1 - pnorm((log_t - mu) / sigma))
  }

  for (n_chains in 1:2) {
    fit <- fit_chains(n_chains)
    sc  <- .survival_curves(fit, obs = 1, t_grid = t_grid, level = 0.95)
    expect_equal(sc$surv_mean,
                 curve_by_hand(fit$train_predictions_sample[, 1], fit$sigma))
  }

  # predict() reruns the sampler, so with the seed of the fit it returns the
  # same draws
  fit <- fit_chains(1)
  set.seed(1)
  pred <- predict(fit, newdata = d$X_test)
  expect_equal(pred$mean,  fit$test_predictions)
  expect_equal(pred$sigma, fit$sigma)
  sc <- .survival_curves_pred(pred, obs = 1, t_grid = t_grid, level = 0.95)
  expect_equal(sc$surv_mean,
               curve_by_hand(pred$predictions_sample[, 1], pred$sigma))
})

test_that("methods report survival results on the log-time scale", {
  d    <- refactor_data(605)
  fits <- survival_fits(d)

  fit  <- fits$HorseTrees$right("time")
  pred <- predict(fit, newdata = d$X_test)
  expect_output(print(fit), "log-time scale")
  smry      <- summary(fit)
  smry$call <- NULL   # would print the source of HorseTrees() as well
  expect_output(print(smry), "log-time scale")
  expect_output(print(pred), "log survival time")
  expect_equal(posterior_projection(fit, covariates = 1:2)$scale, "log-time")

  causal <- fits$CausalHorseForest$right("time")
  pred   <- predict(causal, newdata_control = d$X_test, newdata_treat = d$X_test,
                    bayesian_bootstrap = FALSE)
  expect_output(print(causal), "log-time scale")
  expect_output(print(pred), "log-time scale")
  expect_output(print(summary(pred)), "log-time scale")

  # The ATE is the mean of the additive effects, not a time ratio
  expect_equal(pred$ate$mean, mean(pred$cate$mean))

  # The projection uses the stored draws as they are
  pp <- posterior_projection(causal, covariates = 1:2)
  by_hand <- posterior_projection(causal$train_predictions_sample_treat,
                                  X = d$X[, 1:2])
  expect_equal(pp$scale, "log-time")
  expect_equal(unname(pp$coefficients), unname(by_hand$coefficients))
})
