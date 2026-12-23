# Random numbers in multi-chain fits. Each chain has its own L'Ecuyer-CMRG
# stream, derived from the current seed. Up to 2.1.2, chains that ran in
# parallel ignored set.seed().

# Evaluate `code` after set.seed(seed), with the chains on `cores` cores
with_cores <- function(cores, seed, code) {
  local_mocked_bindings(.resolve_cores = function(n_chains) cores)
  set.seed(seed)
  code
}

# mclapply() cannot use more than one core on Windows
core_counts <- if (.Platform$OS.type == "windows") 1L else 1:2

# Stand-in for a fitting function, to test .run_chains() on its own
draw_three <- function(n_chains, verbose) c(runif(1), rnorm(2))


test_that("chains depend on the seed and not on the number of cores", {
  skip_if_not_installed("testthat", "3.1.7")

  run <- function() .run_chains(draw_three, list(), 3, verbose = FALSE)
  ref <- with_cores(1L, 1, run())

  for (cores in core_counts) {
    expect_identical(with_cores(cores, 1, run()), ref)
    expect_false(identical(with_cores(cores, 2, run()), ref))
    # A second run without a new seed gives other draws
    two <- with_cores(cores, 1, list(run(), run()))
    expect_identical(two[[1]], ref)
    expect_false(identical(two[[2]], ref))
  }

  # The chains differ from each other
  expect_false(anyDuplicated(ref) > 0)
})

test_that("the random number generator of the user is restored", {
  skip_if_not_installed("testthat", "3.1.7")
  old_kind <- RNGkind()
  # R warns when the old "Rounding" sampler is set again, which testthat may use
  on.exit(suppressWarnings(RNGkind(old_kind[1], old_kind[2], old_kind[3])))

  RNGkind("Wichmann-Hill", "Ahrens-Dieter")
  user_kind <- RNGkind()
  run_then_draw <- function() {
    .run_chains(draw_three, list(), 2, verbose = FALSE)
    runif(1)
  }

  after <- lapply(core_counts, function(cores) {
    u <- with_cores(cores, 1, run_then_draw())
    expect_identical(RNGkind(), user_kind)
    u
  })
  expect_length(unique(after), 1)

  # Also when a chain fails in this session
  expect_error(
    with_cores(1L, 1, .run_chains(function(n_chains, verbose) stop("no fit"),
                                  list(), 2, verbose = FALSE)),
    "no fit"
  )
  expect_identical(RNGkind(), user_kind)
})

test_that("a chain that fails on another core stops the fit", {
  skip_if_not_installed("testthat", "3.1.7")
  skip_on_os("windows")
  user_kind <- RNGkind()
  fail <- function(n_chains, verbose) stop("no fit")

  # mclapply() turns the error of a worker into a warning and a "try-error"
  # element. Up to 2.2.0 that element went on to the pooling step.
  expect_error(
    suppressWarnings(
      with_cores(2L, 1, .run_chains(fail, list(), 2, verbose = FALSE))
    ),
    "Chain 1, 2 failed: .*no fit"
  )
  expect_identical(RNGkind(), user_kind)

  # A worker that dies leaves NULL instead of a result. The check on the
  # process id keeps the test from ever stopping the session that runs it.
  parent <- Sys.getpid()
  die <- function(n_chains, verbose) {
    if (Sys.getpid() == parent) stop("the chain did not run in a worker")
    tools::pskill(Sys.getpid(), tools::SIGKILL)
  }
  expect_error(
    suppressWarnings(
      with_cores(2L, 1, .run_chains(die, list(), 2, verbose = FALSE))
    ),
    "Chain 1, 2 failed: the worker process stopped"
  )
  expect_identical(RNGkind(), user_kind)
})

test_that("multi-chain fits are reproducible on any number of cores", {
  skip_if_not_installed("testthat", "3.1.7")
  d <- refactor_data(501)

  fits <- list(
    single = function() ShrinkageTrees(
      y = d$time, status = d$status, X_train = d$X, X_test = d$X_test,
      outcome_type = "right-censored", prior_type = "horseshoe",
      number_of_trees = 5, N_post = 10, N_burn = 5, n_chains = 2,
      store_posterior_sample = TRUE, verbose = FALSE),
    causal = function() CausalShrinkageForest(
      y = d$y_causal, X_train_control = d$X, X_train_treat = d$X,
      treatment_indicator_train = d$trt, outcome_type = "continuous",
      prior_type_control = "horseshoe", prior_type_treat = "horseshoe",
      number_of_trees_control = 5, number_of_trees_treat = 5,
      N_post = 10, N_burn = 5, n_chains = 2,
      store_posterior_sample = TRUE, verbose = FALSE)
  )

  for (fit in fits) {
    ref <- with_cores(1L, 1, fit())
    # The two chains are not copies of each other
    expect_false(identical(ref$sigma[1:10], ref$sigma[11:20]))

    for (cores in core_counts) {
      # Two fits in a row: the first repeats the seed, the second does not
      two <- with_cores(cores, 1, list(fit(), fit()))
      expect_identical(two[[1]], ref)
      expect_false(identical(two[[2]]$sigma, ref$sigma))
    }
  }
})
