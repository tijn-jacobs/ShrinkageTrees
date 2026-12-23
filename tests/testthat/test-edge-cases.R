# ── N_burn = 0 ───────────────────────────────────────────────────────────────

test_that("N_burn = 0 keeps every posterior draw of sigma", {
  d <- refactor_data(301)

  fit <- HorseTrees(y = d$time, status = d$status, X_train = d$X,
                    outcome_type = "right-censored", timescale = "time",
                    number_of_trees = 5, N_post = 20, N_burn = 0,
                    store_posterior_sample = TRUE, verbose = FALSE)
  expect_length(fit$sigma, 20)
  expect_true(all(is.finite(fit$sigma) & fit$sigma > 0))

  pred <- predict(fit, newdata = d$X_test)
  expect_length(pred$sigma, 20)

  fit_causal <- CausalHorseForest(
    y = d$y_causal, X_train_control = d$X, X_train_treat = d$X,
    treatment_indicator_train = d$trt, outcome_type = "continuous",
    number_of_trees = 5, N_post = 20, N_burn = 0, verbose = FALSE
  )
  expect_length(fit_causal$sigma, 20)
})


# ── Covariates the sampler cannot handle ─────────────────────────────────────

test_that("missing covariate values give an error", {
  d     <- refactor_data(302)
  X_na  <- d$X
  X_na[3, 2] <- NA
  Xt_na <- d$X_test
  Xt_na[1, 1] <- NaN

  fit_st <- function(X = d$X, X_test = NULL)
    HorseTrees(y = d$y_cont, X_train = X, X_test = X_test,
               number_of_trees = 5, N_post = 10, N_burn = 5, verbose = FALSE)
  expect_error(fit_st(X = X_na), "X_train contains missing values")
  expect_error(fit_st(X_test = Xt_na), "X_test contains missing values")
  expect_error(predict(fit_st(), newdata = Xt_na),
               "newdata contains missing values")

  fit_csf <- function(Xc = d$X, Xt = d$X, Xc_test = NULL, Xt_test = NULL)
    CausalHorseForest(
      y = d$y_causal, X_train_control = Xc, X_train_treat = Xt,
      treatment_indicator_train = d$trt, X_test_control = Xc_test,
      X_test_treat = Xt_test, outcome_type = "continuous",
      number_of_trees = 5, N_post = 10, N_burn = 5, verbose = FALSE)
  expect_error(fit_csf(Xc = X_na), "X_train_control contains missing values")
  expect_error(fit_csf(Xt = X_na), "X_train_treat contains missing values")
  expect_error(fit_csf(Xc_test = d$X_test, Xt_test = Xt_na),
               "X_test_treat contains missing values")
  expect_error(predict(fit_csf(), newdata_control = Xt_na,
                       newdata_treat = d$X_test),
               "newdata_control contains missing values")
})

test_that("a covariate matrix without columns gives an error", {
  d  <- refactor_data(303)
  X0 <- d$X[, 0, drop = FALSE]

  for (prior in c("horseshoe", "standard", "dirichlet")) {
    expect_error(
      ShrinkageTrees(y = d$y_cont, X_train = X0, prior_type = prior,
                     local_hp = 0.5,
                     global_hp = if (prior == "horseshoe") 0.5,
                     number_of_trees = 5, N_post = 10, N_burn = 5,
                     verbose = FALSE),
      "X_train must have at least one column"
    )
  }
  expect_error(
    CausalHorseForest(y = d$y_causal, X_train_control = d$X,
                      X_train_treat = X0, treatment_indicator_train = d$trt,
                      outcome_type = "continuous", number_of_trees = 5,
                      N_post = 10, N_burn = 5, verbose = FALSE),
    "X_train_treat must have at least one column"
  )
})
