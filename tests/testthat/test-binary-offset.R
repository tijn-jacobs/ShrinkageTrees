# Binary outcomes: the sampler fits P(y = 1) = pnorm(f + offset), with
# offset = qnorm(mean(y)). Up to 2.1.2 the reported predictions and
# probabilities were those of f alone, so probabilities were pulled towards 0.5.

test_that("probabilities match the event rate when nothing can be learned", {
  set.seed(1)
  n <- 200
  y <- rep(c(1, 0), c(20, 180))
  X <- matrix(1, nrow = n, ncol = 1)   # no tree can split

  fit <- HorseTrees(y = y, X_train = X, outcome_type = "binary",
                    number_of_trees = 5, N_post = 200, N_burn = 100,
                    verbose = FALSE)

  # Without the offset these were close to 0.5
  expect_equal(mean(fit$train_probabilities), 0.1, tolerance = 0.5)
  pred <- predict(fit, newdata = X[1:2, , drop = FALSE])
  expect_equal(pred$mean, c(0.1, 0.1), tolerance = 0.5)
  expect_true(all(pred$lower < 0.1 & pred$upper < 0.3))
})

test_that("binary fits recover known probabilities", {
  skip_on_cran()
  set.seed(1)
  n <- 400
  X <- matrix(runif(n * 3), ncol = 3)
  p_true <- pnorm(-1.2 + X[, 1])
  y <- rbinom(n, 1, p_true)

  fit <- HorseTrees(y = y, X_train = X, outcome_type = "binary",
                    number_of_trees = 50, N_post = 500, N_burn = 500,
                    verbose = FALSE)

  # The RMSE was 0.24 without the offset, and 0.04 with it
  expect_lt(sqrt(mean((fit$train_probabilities - p_true)^2)), 0.1)
  expect_lt(abs(mean(fit$train_probabilities) - mean(y)), 0.05)
})

test_that("predictions, probabilities and predict() agree", {
  d <- refactor_data(701)
  y <- as.numeric(d$y_cont > quantile(d$y_cont, 0.8))

  priors <- list(
    horseshoe = list(prior_type = "horseshoe"),
    cauchy    = list(prior_type = "half-cauchy", local_hp = 0.4),
    standard  = list(prior_type = "standard", local_hp = 0.4)
  )
  for (prior in names(priors)) {
    set.seed(1)
    fit <- do.call(ShrinkageTrees, c(priors[[prior]], list(
      y = y, X_train = d$X, X_test = d$X_test, outcome_type = "binary",
      number_of_trees = 5, N_post = 20, N_burn = 10,
      store_posterior_sample = TRUE, verbose = FALSE
    )))

    # The reported means are the means of the draws
    for (set in c("train", "test")) {
      f <- fit[[paste0(set, "_predictions")]]
      s <- fit[[paste0(set, "_predictions_sample")]]
      expect_equal(fit[[paste0(set, "_probabilities")]], colMeans(pnorm(s)),
                   info = prior)
      expect_equal(fit[[paste0(set, "_probabilities_sample")]], pnorm(s),
                   info = prior)
      expect_equal(f, colMeans(s), info = prior)
    }

    # predict() reruns the sampler, so with the seed of the fit it agrees
    set.seed(1)
    pred <- predict(fit, newdata = d$X_test)
    expect_equal(pred$mean, fit$test_probabilities, info = prior)
    expect_equal(pred$lower,
                 apply(fit$test_probabilities_sample, 2, quantile, 0.025),
                 info = prior)
  }
})

test_that("local_hp is the prior SD of a step height for the standard prior", {
  # A constant covariate allows no split, so each tree is one step height. With
  # a small local_hp the ten observations add almost nothing to the prior, and
  # the SD of the sum of the trees is sqrt(number_of_trees) * local_hp.
  set.seed(1)
  fit <- ShrinkageTrees(y = rep(0:1, 5), X_train = matrix(1, 10, 1),
                        outcome_type = "binary", prior_type = "standard",
                        local_hp = 0.01, number_of_trees = 5,
                        N_post = 2000, N_burn = 100,
                        store_posterior_sample = TRUE, verbose = FALSE)

  # Up to 2.1.2 local_hp was used as the variance, which gave about 0.2
  expect_equal(sd(fit$train_predictions_sample[, 1]), sqrt(5) * 0.01,
               tolerance = 0.15)
})

test_that("mean probabilities do not depend on chains or on storing the draws", {
  # Up to 2.1.2 a single chain returned pnorm() of the mean prediction, and
  # several chains the mean of the probabilities.
  d <- refactor_data(702)
  fit <- function(n_chains, store) {
    set.seed(1)
    HorseTrees(y = d$y_bin, X_train = d$X, X_test = d$X_test,
               outcome_type = "binary", number_of_trees = 5, N_post = 20,
               N_burn = 10, store_posterior_sample = store,
               n_chains = n_chains, verbose = FALSE)
  }
  for (n_chains in 1:2) {
    stored     <- fit(n_chains, store = TRUE)
    not_stored <- fit(n_chains, store = FALSE)
    for (set in c("train", "test")) {
      means <- colMeans(stored[[paste0(set, "_probabilities_sample")]])
      name  <- paste0(set, "_probabilities")
      expect_equal(stored[[name]], means, info = n_chains)
      expect_equal(not_stored[[name]], means, info = n_chains)
    }
  }
})

test_that("the Dirichlet prior gives a clear error for binary outcomes", {
  d <- refactor_data(703)
  expect_error(
    ShrinkageTrees(y = d$y_bin, X_train = d$X, outcome_type = "binary",
                   prior_type = "dirichlet", local_hp = 0.4,
                   number_of_trees = 5, N_post = 5, N_burn = 5,
                   verbose = FALSE),
    "not available for outcome_type = 'binary'"
  )
})

test_that("a binary outcome needs both classes", {
  X <- matrix(runif(40), ncol = 2)
  for (value in 0:1) {
    expect_error(
      HorseTrees(y = rep(value, 20), X_train = X, outcome_type = "binary",
                 number_of_trees = 5, N_post = 5, N_burn = 5, verbose = FALSE),
      "both 0 and 1"
    )
  }
})
