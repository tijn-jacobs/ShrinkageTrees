# Tests of single steps of the sampler that the recovery tests do not cover.

# ── Imputed event times ──────────────────────────────────────────────────────

# Run the sampler on standardized data and return the imputed times. The
# sampler overwrites y in place. The step heights are nearly zero, so the
# bounds are in units of sigma from the prediction.
impute_times <- function(y, status, left, right, interval, N_post) {
  n <- length(y)
  y <- y + 0   # own copy, because it is overwritten
  ShrinkageTrees:::HorseTrees_cpp(
    nSEXP = n, pSEXP = 1L, n_testSEXP = 1L,
    X_trainSEXP = seq_len(n) / n, ySEXP = y,
    status_indicatorSEXP = status, is_survivalSEXP = TRUE,
    observed_left_timeSEXP = left, observed_right_timeSEXP = right,
    interval_censoring_indicatorSEXP = interval, X_testSEXP = 0.5,
    number_of_treesSEXP = 1L, N_postSEXP = N_post, N_burnSEXP = 0L,
    delayed_proposalSEXP = 0, powerSEXP = 2, baseSEXP = 0.95,
    p_growSEXP = 0.5, p_pruneSEXP = 0.5, nuSEXP = 3, lambdaSEXP = 0.2,
    dirichlet_boolSEXP = FALSE, a_dirichletSEXP = 0.5, b_dirichletSEXP = 1,
    rho_dirichletSEXP = 1, sigmaSEXP = 1, sigma_knownSEXP = TRUE,
    omegaSEXP = 1, param1SEXP = 1e-6, param2SEXP = 1,
    prior_typeSEXP = "standard", reversibleSEXP = FALSE,
    store_posterior_sampleSEXP = FALSE, verboseSEXP = FALSE
  )
  y
}

test_that("imputed event times stay within the censoring bounds", {
  right_censored <- c(-2, 0, 3, 4.5, 6, 20)
  left  <- c(-2, 5, 8, -9)
  right <- c( 1, 5.5, 30, -7)

  y        <- c(right_censored, left)
  status   <- rep(0, length(y))
  interval <- c(rep(0, length(right_censored)), rep(1, length(left)))
  lower    <- y
  upper    <- c(rep(Inf, length(right_censored)), right)
  # The sampler reads the censoring time of a right-censored row as right bound
  right_cpp <- c(right_censored, right)

  set.seed(1)
  for (N_post in 1:50) {
    z <- impute_times(y, status, lower, right_cpp, interval, N_post)
    expect_true(all(is.finite(z) & z >= lower & z <= upper))
  }
})

test_that("imputed event times follow the truncated normal distribution", {
  # Mean of N(0, 1) above the bound: dnorm(b) / pnorm(b, lower.tail = FALSE)
  n <- 4000
  set.seed(2)
  for (bound in c(-1, 1, 5)) {
    b <- rep(bound, n)
    z <- impute_times(b, rep(0, n), numeric(n), b, numeric(n), 1L)
    expected <- dnorm(bound) / pnorm(bound, lower.tail = FALSE)
    expect_lt(abs(mean(z) - expected), 0.08)
  }
})


# ── Dirichlet prior: theta is sampled ────────────────────────────────────────

test_that("the concentration parameter of the Dirichlet prior is sampled", {
  set.seed(3)
  n <- 60; p <- 5
  X <- matrix(runif(n * p), ncol = p)
  y <- X[, 1] + rnorm(n, sd = 0.3)

  fit_theta <- function(n_chains = 1, ...) {
    ShrinkageTrees(y = y, X_train = X, outcome_type = "continuous",
                   prior_type = "dirichlet", local_hp = 0.1,
                   number_of_trees = 20, N_post = 100, N_burn = 100,
                   n_chains = n_chains, verbose = FALSE, ...)$alpha_dirichlet
  }

  theta <- fit_theta()
  expect_length(theta, 100)
  expect_true(all(theta > 0))
  expect_gt(length(unique(theta)), 10)

  # The hyperparameters of its prior have an effect
  expect_gt(median(fit_theta(a_dirichlet = 50, b_dirichlet = 1)),
            median(fit_theta(a_dirichlet = 1, b_dirichlet = 50)))

  # Draws of all chains are kept
  expect_length(fit_theta(n_chains = 2), 200)
})

test_that("theta is sampled in both forests of a causal fit", {
  set.seed(4)
  n <- 60; p <- 4
  X <- matrix(runif(n * p), ncol = p)
  A <- rbinom(n, 1, 0.5)
  y <- X[, 1] + A * X[, 2] + rnorm(n, sd = 0.3)

  fit <- CausalShrinkageForest(
    y = y, X_train_control = X, X_train_treat = X,
    treatment_indicator_train = A,
    prior_type_control = "dirichlet", prior_type_treat = "dirichlet",
    local_hp_control = 0.2, local_hp_treat = 0.2,
    number_of_trees_control = 10, number_of_trees_treat = 10,
    N_post = 50, N_burn = 50, verbose = FALSE
  )
  expect_gt(length(unique(fit$alpha_dirichlet_control)), 10)
  expect_gt(length(unique(fit$alpha_dirichlet_treat)), 10)
})


# ── Half-Cauchy prior on the SD of the step heights ──────────────────────────

test_that("the SD of the step heights has a half-Cauchy prior", {
  skip_on_cran()
  # Six observations cannot be split, and their information is negligible
  # compared with this small scale. The draws then follow the prior, which has
  # quartiles (sqrt(2) - 1) * A, A and (sqrt(2) + 1) * A: a ratio of 5.8.
  set.seed(5)
  n <- 6; m <- 5; scale <- 0.01
  X <- matrix(runif(n), ncol = 1)

  fit <- CausalShrinkageForest(
    y = rnorm(n), X_train_control = X, X_train_treat = X,
    treatment_indicator_train = rep(0:1, 3), sigma = 1,
    prior_type_control = "standard-halfcauchy", prior_type_treat = "standard",
    local_hp_control = scale, local_hp_treat = 1e-4,
    number_of_trees_control = m, number_of_trees_treat = 1,
    N_post = 5000, N_burn = 200, verbose = FALSE
  )
  A <- scale / sqrt(m)
  # Only the kept draws are returned, in outcome units (sigma_hat is 1 here)
  expect_length(fit$global_parameters_control, 5000)
  q <- quantile(fit$global_parameters_control, c(0.25, 0.5, 0.75),
                names = FALSE) / A
  expect_gt(q[3] / q[1], 2.8)
  expect_gt(q[2], 0.4)
  expect_lt(q[2], 2.5)
})


# ── delayed_proposal ─────────────────────────────────────────────────────────

test_that("a horseshoe forest keeps its proposals next to a conjugate forest", {
  set.seed(6)
  n <- 40
  X <- matrix(runif(n * 2), ncol = 2)
  A <- rbinom(n, 1, 0.5)
  y <- X[, 1] + rnorm(n, sd = 0.3)

  args <- list(y = y, X_train_control = X, X_train_treat = X,
               treatment_indicator_train = A,
               prior_type_control = "horseshoe", prior_type_treat = "standard",
               local_hp_treat = 0.1, number_of_trees_control = 5,
               number_of_trees_treat = 5, N_post = 5, N_burn = 5,
               verbose = FALSE)
  fit <- do.call(CausalShrinkageForest, args)
  expect_equal(fit$args$delayed_proposal, 5)

  expect_error(do.call(CausalShrinkageForest, c(args, delayed_proposal = 0)),
               "delayed_proposal")
  expect_error(HorseTrees(y = y, X_train = X, delayed_proposal = 0,
                          N_post = 5, N_burn = 5, verbose = FALSE),
               "delayed_proposal")
})


# ── Fixed sigma, event times of zero, Turnbull estimate ──────────────────────

test_that("summary() works for a fit with a fixed sigma", {
  skip_if_not_installed("coda")
  set.seed(7)
  X   <- matrix(runif(60), ncol = 2)
  fit <- HorseTrees(y = rnorm(30), X_train = X, sigma = 1,
                    number_of_trees = 5, N_post = 20, N_burn = 5,
                    verbose = FALSE)
  expect_no_error(smry <- summary(fit))
  expect_null(smry$diagnostics)
  expect_error(coda::as.mcmc.list(fit), "fixed")
})

test_that("event times of zero give an error on the time scale", {
  X <- matrix(runif(20), ncol = 2)
  time <- c(0, 1:9); status <- rep(1, 10)
  expect_error(HorseTrees(y = time, status = status, X_train = X,
                          outcome_type = "right-censored", verbose = FALSE),
               "strictly positive")
  expect_error(CausalHorseForest(y = time, status = status,
                                 X_train_control = X, X_train_treat = X,
                                 treatment_indicator_train = rep(0:1, 5),
                                 outcome_type = "right-censored",
                                 verbose = FALSE),
               "strictly positive")
})

test_that("km = TRUE uses the interval bounds for interval-censored outcomes", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("survival")
  set.seed(8)
  n <- 40
  X     <- matrix(runif(n * 2), ncol = 2)
  time  <- exp(rnorm(n))
  left  <- time * runif(n, 0.5, 0.9)
  right <- time * runif(n, 1.1, 2)
  left[1:5]  <- right[1:5] <- time[1:5]   # exact events
  right[6:12] <- Inf                      # right-censored

  fit <- HorseTrees(left_time = left, right_time = right, X_train = X,
                    outcome_type = "interval-censored", number_of_trees = 5,
                    N_post = 10, N_burn = 5, verbose = FALSE)
  p <- plot(fit, type = "survival", km = TRUE)

  right[6:12] <- NA
  expected <- survival::survfit(
    survival::Surv(left, right, type = "interval2") ~ 1)
  overlay <- Filter(function(l) "surv" %in% names(l$data), p$layers)
  expect_length(overlay, 1)
  expect_equal(overlay[[1]]$data$time, expected$time, tolerance = 1e-6)
  expect_equal(overlay[[1]]$data$surv, expected$surv, tolerance = 1e-6)
})


# ── Minimum leaf size in the treatment forest ────────────────────────────────

test_that("the minimum leaf size counts observations and not weights", {
  fit_small <- function(n) {
    set.seed(9)
    X <- matrix(runif(n * 2), ncol = 2)
    CausalHorseForest(
      y = rnorm(n), X_train_control = X, X_train_treat = X,
      treatment_indicator_train = rep(0:1, length.out = n),
      number_of_trees = 20, N_post = 100, N_burn = 0, verbose = FALSE
    )
  }
  # Centred coding gives every observation weight 1/4: 30 observations have a
  # total weight of 7.5, too little for two leaves if weights were counted
  expect_gt(sum(fit_small(30)$split_counts_treat), 0)

  # Nine observations cannot fill two leaves of five
  fit <- fit_small(9)
  expect_equal(sum(fit$split_counts_treat), 0)
  expect_equal(sum(fit$split_counts_control), 0)
})

test_that("multi-chain fits keep the treatment codes of all chains", {
  set.seed(10)
  X <- matrix(runif(60), ncol = 2)
  fit <- CausalHorseForest(
    y = rnorm(30), X_train_control = X, X_train_treat = X,
    treatment_indicator_train = rep(0:1, 15), treatment_coding = "invariant",
    number_of_trees = 5, N_post = 10, N_burn = 5, n_chains = 2, verbose = FALSE
  )
  expect_length(fit$b0, 20)
  expect_length(fit$b1, 20)
})


# ── Tree prior of the reversible-jump moves ──────────────────────────────────

# Average number of splits per tree when the data say nothing about the tree.
# The default design has one covariate with six values and five observations
# per value: every tree without an empty leaf can be reached. The prior scale
# of the step heights is so small that the likelihood is flat, so the trees
# follow the tree prior.
# X: one row per observation. p_move: the probability of a grow move and of a
# prune move; what is left goes to the change move. The default has only grow
# and prune moves.
prior_splits_per_tree <- function(prior_type, param1, param2, delayed,
                                  X = matrix(rep(1:6, each = 5)),
                                  p_move = 0.5, m = 20, N_post = 4000L) {
  n <- nrow(X)
  y <- rnorm(n)
  y <- y - mean(y)
  fit <- ShrinkageTrees:::HorseTrees_cpp(
    nSEXP = n, pSEXP = ncol(X), n_testSEXP = 1L,
    X_trainSEXP = as.numeric(t(X)), ySEXP = y,
    status_indicatorSEXP = rep(1, n), is_survivalSEXP = FALSE,
    observed_left_timeSEXP = numeric(n), observed_right_timeSEXP = y + 0,
    interval_censoring_indicatorSEXP = numeric(n),
    X_testSEXP = as.numeric(X[1, ]),
    number_of_treesSEXP = m, N_postSEXP = N_post, N_burnSEXP = 500L,
    delayed_proposalSEXP = delayed, powerSEXP = 2, baseSEXP = 0.95,
    p_growSEXP = p_move, p_pruneSEXP = p_move, nuSEXP = 3, lambdaSEXP = 0.2,
    dirichlet_boolSEXP = FALSE, a_dirichletSEXP = 0.5, b_dirichletSEXP = 1,
    rho_dirichletSEXP = 1, sigmaSEXP = 1, sigma_knownSEXP = TRUE,
    omegaSEXP = 1, param1SEXP = param1, param2SEXP = param2,
    prior_typeSEXP = prior_type, reversibleSEXP = TRUE,
    store_posterior_sampleSEXP = FALSE, verboseSEXP = FALSE
  )
  # store_split_counts: one row per draw, one column per covariate
  sum(fit$store_split_counts) / (N_post * m)
}

test_that("grow and prune follow the tree prior", {
  skip_on_cran()
  # With a fixed variance the step height is drawn from its exact conditional,
  # so the acceptance ratio is exact and the trees follow the tree prior: the
  # cut is uniform over the cut points left at the node, and a leaf that
  # cannot split has no factor for not splitting. Listing all 188 trees of
  # this design gives 1.263 splits per tree.
  # Before 2.2.0 the grow move drew the cut from all six cut points, and
  # counted the factor for a leaf that cannot split. That gave 1.065.
  set.seed(21)
  splits <- prior_splits_per_tree("standard", 1e-8, 1, 1)
  expect_gt(splits, 1.22)
  expect_lt(splits, 1.31)
})

test_that("the horseshoe and half-Cauchy forests use the same grow move", {
  skip_on_cran()
  # For these priors the acceptance ratio uses the product of the conditional
  # densities of the proposed step heights. That is an approximation, and it
  # makes the trees a little smaller than the tree prior: 1.00 splits per tree
  # in this design, in a long run of the C++ tree code outside R. With the
  # old grow move it was 0.86.
  set.seed(22)
  for (prior in list(list("halfcauchy", 1e-4, 1), list("horseshoe", 1e-4, 1e-4))) {
    splits <- prior_splits_per_tree(prior[[1]], prior[[2]], prior[[3]], 5)
    expect_gt(splits, 0.96)
    expect_lt(splits, 1.05)
  }
})

test_that("the change move follows the tree prior", {
  skip_on_cran()
  # Two covariates with three values each, and 40% change moves. With exact
  # step heights the trees follow the tree prior: 1.199 splits per tree, from
  # listing all trees. A change move that fits the grow and prune moves leaves
  # this number as it is.
  # Before 2.2.0 the change move had no minimum node size and no factor for a
  # leaf that can no longer split after the change. That gave 1.175. Thirty
  # runs of this length of the C++ tree code outside R gave 1.197 to 1.202
  # with the change move of 2.2.0, and 1.174 to 1.180 with the old one.
  set.seed(23)
  X <- as.matrix(expand.grid(1:3, 1:3))[rep(1:9, each = 5), ]
  splits <- prior_splits_per_tree("standard", 1e-8, 1, 1, X = X, p_move = 0.3,
                                  m = 40, N_post = 40000L)
  expect_gt(splits, 1.19)
  expect_lt(splits, 1.21)
})

test_that("the change move without reversible jumps fits grow and prune", {
  skip_on_cran()
  # A binary outcome with the standard prior uses the tree moves without
  # reversible jumps. One covariate with six values, a flat likelihood and 40%
  # change moves. The sampler does not return the trees here, so the test uses
  # the share of accepted moves. It separates the four versions of the change
  # move. Thirty runs of this length of the C++ tree code outside R gave:
  #   0.582 to 0.585  with the minimum node size and the factor for a leaf
  #                   that can no longer split (2.2.0)
  #   0.597 to 0.600  with the minimum node size only
  #   0.627 to 0.630  with the factor only
  #   0.649 to 0.651  with neither (before 2.2.0)
  # With neither, the change move could leave a leaf with fewer than five
  # observations, which the grow move can never make.
  set.seed(24)
  n <- 30
  fit <- ShrinkageTrees:::probitHorseTrees_cpp(
    nSEXP = n, pSEXP = 1L, n_testSEXP = 1L,
    X_trainSEXP = as.numeric(rep(1:6, each = 5)),
    ySEXP = rbinom(n, 1, 0.5), X_testSEXP = 1,
    number_of_treesSEXP = 20L, N_postSEXP = 40000L, N_burnSEXP = 500L,
    delayed_proposalSEXP = 0L, powerSEXP = 2, baseSEXP = 0.95,
    p_growSEXP = 0.3, p_pruneSEXP = 0.3, omegaSEXP = 1,
    latent_thresholdSEXP = 0, param1SEXP = 1e-4, param2SEXP = 1,
    prior_typeSEXP = "standard", reversibleSEXP = FALSE,
    store_posterior_sampleSEXP = FALSE, verboseSEXP = FALSE
  )
  expect_gt(fit$acceptance_ratio, 0.577)
  expect_lt(fit$acceptance_ratio, 0.591)
})
