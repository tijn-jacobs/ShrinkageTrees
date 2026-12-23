# Printing of the variable importance by print() for summary() objects.
# Tiny fits: only the printed text is tested, not the values.

.named_x <- function(n = 30L, p = 6L) {
  set.seed(1)
  X <- matrix(runif(n * p), ncol = p)
  colnames(X) <- paste0("covariate_with_a_long_name_", seq_len(p))
  X
}

.tiny_fit <- function(prior_type = "horseshoe") {
  X <- .named_x()
  y <- X[, 1] + rnorm(nrow(X))
  ShrinkageTrees(y = y, X_train = X, outcome_type = "continuous",
                 number_of_trees = 5, prior_type = prior_type,
                 local_hp = 1 / sqrt(5),
                 global_hp = if (prior_type == "horseshoe") 1 / sqrt(5),
                 N_post = 10, N_burn = 5, verbose = FALSE)
}

.tiny_causal_fit <- function() {
  X <- .named_x()
  treatment <- rbinom(nrow(X), 1, 0.5)
  y <- X[, 1] + (0.5 - treatment) + rnorm(nrow(X))
  lh <- 1 / sqrt(5)
  CausalShrinkageForest(
    y = y, X_train_control = X, X_train_treat = X[, 1:3],
    treatment_indicator_train = treatment, outcome_type = "continuous",
    number_of_trees_control = 5, number_of_trees_treat = 5,
    prior_type_control = "horseshoe", prior_type_treat = "horseshoe",
    local_hp_control = lh, global_hp_control = lh,
    local_hp_treat = lh, global_hp_treat = lh,
    N_post = 10, N_burn = 5, verbose = FALSE)
}

test_that("print() of a summary hides the variable importance by default", {
  s <- summary(.tiny_fit())
  out <- capture.output(print(s))
  expect_false(any(grepl("Variable importance", out)))
  # The values stay in the summary object
  expect_length(s$variable_importance, 6L)

  out <- capture.output(print(s, variable_importance = TRUE, n_vi = 3))
  expect_true(any(grepl("Variable importance (share of splits), top 3 of 6",
                        out, fixed = TRUE)))
})

test_that("the variable importance uses the column names of the covariates", {
  s <- summary(.tiny_fit())
  expect_setequal(names(s$variable_importance), colnames(.named_x()))
  out <- capture.output(print(s, variable_importance = TRUE))
  expect_true(any(grepl("covariate_with_a_long_name_", out, fixed = TRUE)))
  expect_false(any(grepl("X1:", out, fixed = TRUE)))
})

test_that("without column names the covariates are called X1, X2, ...", {
  X <- unname(.named_x())
  fit <- ShrinkageTrees(y = X[, 1] + rnorm(nrow(X)), X_train = X,
                        outcome_type = "continuous", number_of_trees = 5,
                        prior_type = "horseshoe", local_hp = 1 / sqrt(5),
                        global_hp = 1 / sqrt(5), N_post = 10, N_burn = 5,
                        verbose = FALSE)
  expect_setequal(names(summary(fit)$variable_importance), paste0("X", 1:6))
})

test_that("the printed variable importance fits the console width", {
  s <- summary(.tiny_fit())
  old <- options(width = 60)
  on.exit(options(old))
  out <- capture.output(print(s, variable_importance = TRUE))
  block <- grep("^  covariate_with_a_long_name_", out, value = TRUE)
  expect_gt(length(block), 1L)          # six long names do not fit on one line
  expect_true(all(nchar(block) <= 60))
})

test_that("with the Dirichlet prior the values are inclusion probabilities", {
  s <- summary(.tiny_fit("dirichlet"))
  vi <- s$variable_importance
  expect_true(all(vi >= 0 & vi <= 1))
  out <- capture.output(print(s, variable_importance = TRUE))
  expect_true(any(grepl("(inclusion probability)", out, fixed = TRUE)))
  expect_false(any(grepl("share of splits", out, fixed = TRUE)))
})

test_that("causal summaries print the importance of both forests on request", {
  s <- summary(.tiny_causal_fit())
  expect_false(any(grepl("Variable importance", capture.output(print(s)))))

  out <- capture.output(print(s, variable_importance = TRUE, n_vi = 2))
  expect_true(any(grepl("control forest (share of splits), top 2 of 6", out,
                        fixed = TRUE)))
  expect_true(any(grepl("treatment forest (share of splits), top 2 of 3", out,
                        fixed = TRUE)))
  expect_setequal(names(s$variable_importance_treat), colnames(.named_x())[1:3])
})
