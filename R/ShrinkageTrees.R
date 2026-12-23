#' General Shrinkage Regression Trees (ShrinkageTrees)
#'
#' Fits a Bayesian Shrinkage Tree model with flexible global-local priors on the
#' step heights. This function generalizes \code{\link{HorseTrees}} by allowing
#' different global-local shrinkage priors on the step heights.
#' Supports continuous, binary, right-censored, and interval-censored outcomes.
#'
#' @param y Outcome vector. Numeric. Can represent continuous outcomes, binary
#' outcomes (0/1), or follow-up times for survival data. Set to \code{NULL}
#' when using \code{outcome_type = "interval-censored"}, as values are derived
#' from \code{left_time} and \code{right_time}.
#' @param status Optional censoring indicator vector (1 = event occurred,
#' 0 = censored). Required if \code{outcome_type = "right-censored"}.
#' For interval-censored outcomes, this is derived automatically from
#' \code{left_time} and \code{right_time}.
#' @param X_train Covariate matrix for training. Each row corresponds to an
#' observation, and each column to a covariate.
#' @param X_test Optional covariate matrix for test data. If NULL, defaults to
#' the mean of the training covariates.
#' @param left_time Optional numeric vector of left (lower) time boundaries.
#' Required when \code{outcome_type = "interval-censored"}. Exact events
#' have \code{left_time == right_time}; right-censored observations have
#' \code{right_time = Inf}; interval-censored observations have finite
#' \code{left_time < right_time}.
#' @param right_time Optional numeric vector of right (upper) time boundaries.
#' Required when \code{outcome_type = "interval-censored"}. Use \code{Inf}
#' for right-censored observations.
#' @param outcome_type Type of outcome. One of \code{"continuous"},
#' \code{"binary"}, \code{"right-censored"}, or \code{"interval-censored"}.
#' @param timescale Indicates the scale of follow-up times. Options are
#' \code{"time"} (nonnegative follow-up times, will be log-transformed
#' internally) or \code{"log"} (already log-transformed). Used when
#' \code{outcome_type} is \code{"right-censored"} or
#' \code{"interval-censored"}. This only describes the input: all results are on
#' the log-time scale.
#' @param number_of_trees Number of trees in the ensemble. Default is 200.
#' @param prior_type Type of prior on the step heights. Options include
#' `"horseshoe"`, `"half-cauchy"`, `"standard"` and `"dirichlet"`. The Dirichlet
#' prior is not available for binary outcomes.
#' @param local_hp Local hyperparameter controlling shrinkage on individual
#' step heights. Required for `prior_type = "standard"`.
#'
#' For `prior_type = "standard"` and `"dirichlet"` this is the prior standard
#' deviation of a step height in the unit of the outcome (log time for survival
#' outcomes, the probit scale for binary outcomes).
#'
#' For `prior_type = "horseshoe"` this may be left `NULL`, in which case it
#' defaults to `k / sqrt(number_of_trees)` with `k = 1.0`. We recommend
#' values of `k` between 0.5 and 1.5: smaller values shrink more. `k` is also
#' a natural target for cross-validation.
#' See the "Choosing k" section of the package vignette.
#' @param global_hp Global hyperparameter controlling overall shrinkage.
#' Ignored for `prior_type = "half-cauchy"` or `"standard"`.
#'
#' For `prior_type = "horseshoe"` this may be left `NULL`, in which case it
#' takes the same default as `local_hp`. Only their product identifies the
#' prior, so setting the two equal loses nothing.
#'
#' \strong{Changed in version 2.1.0.} Both arguments previously had to be
#' supplied for horseshoe priors, and the value used throughout the
#' documentation was `0.1 / sqrt(number_of_trees)`. That value was calibrated
#' against a defect which made `global_hp` inert (see `NEWS.md`); with the
#' defect corrected it shrinks far too aggressively.
#' @param power Power parameter for the tree structure prior. Default is 2.0.
#' @param base Base parameter for the tree structure prior. Default is 0.95.
#' @param p_grow Probability of proposing a grow move. Default is 0.4.
#' @param p_prune Probability of proposing a prune move. Default is 0.4.
#' @param a_dirichlet First shape parameter of the Beta prior used in the
#' Dirichlet-Sparse splitting rule. Together with `b_dirichlet`, it
#' controls the expected sparsity level. Only when `prior_type = "dirichlet"`.
#' @param b_dirichlet Second shape parameter of the Beta prior for the
#' sparsity level. Larger values shrink splitting probabilities more strongly
#' toward uniform sparsity. Only when `prior_type = "dirichlet"`.
#' @param rho_dirichlet Sparsity hyperparameter. If left NULL, it defaults to
#' the number of covariates. Only when `prior_type = "dirichlet"`.
#' @param nu Degrees of freedom for the error distribution prior. Default is 3.
#' @param q Quantile hyperparameter for the error variance prior. Default is 0.90.
#' @param sigma Optional known value for error standard deviation. If NULL,
#' estimated from data.
#' @param N_post Number of posterior samples to store. Default is 1000.
#' @param N_burn Number of burn-in iterations. Default is 1000.
#' @param delayed_proposal Number of delayed iterations before proposal. Only
#' for reversible updates. Default is 5.
#' @param store_posterior_sample Logical; whether to store posterior samples for
#' each iteration. Default is TRUE.
#' @param n_chains Number of independent MCMC chains to run. Default is
#'   \code{1} (standard single-chain behaviour). When \code{n_chains > 1} the
#'   chains are run in parallel via \code{parallel::mclapply} and their
#'   posterior samples are pooled into a single \code{ShrinkageTrees} object,
#'   so all existing \code{print}, \code{summary}, and \code{predict} methods
#'   work without modification. On Windows, \code{mclapply} falls back to
#'   sequential execution. Each chain has its own random number stream, derived
#'   from the current seed, so \code{set.seed()} makes the fit reproducible for
#'   any number of cores.
#' @param verbose Logical; whether to print verbose output. Default is TRUE.
#'
#' @return An S3 object of class "ShrinkageTrees" containing the following elements:
#' \describe{
#'   \item{train_predictions}{Vector of posterior mean predictions on the
#'   training data. For binary outcomes these are on the probit scale;
#'   see \code{train_probabilities} for the probabilities.}
#'   \item{test_predictions}{Vector of posterior mean predictions on the test
#'   data (or on mean covariate vector if `X_test` not provided).}
#'   \item{sigma}{Vector of posterior samples of the error standard deviation,
#'   on the scale of the outcome (log time for survival outcomes).}
#'   \item{acceptance_ratio}{Average acceptance ratio across trees during
#'   sampling.}
#'   \item{train_predictions_sample}{Matrix of posterior samples of training
#'   predictions (iterations in rows, observations in columns). Present only if
#'   `store_posterior_sample = TRUE`.}
#'   \item{test_predictions_sample}{Matrix of posterior samples of test
#'   predictions. Present only if `store_posterior_sample = TRUE`.}
#'   \item{train_probabilities}{Vector of posterior mean probabilities on the
#'   training data (only for `outcome_type = "binary"`).}
#'   \item{test_probabilities}{Vector of posterior mean probabilities on the
#'   test data (only for `outcome_type = "binary"`).}
#'   \item{train_probabilities_sample}{Matrix of posterior samples of training
#'   probabilities (only for `outcome_type = "binary"` and if
#'   `store_posterior_sample = TRUE`).}
#'   \item{test_probabilities_sample}{Matrix of posterior samples of test
#'   probabilities (only for `outcome_type = "binary"` and if
#'   `store_posterior_sample = TRUE`).}
#' }
#'
#' @details
#' This function is a flexible generalization of \code{HorseTrees}. 
#' Instead of using a single Horseshoe prior, it allows specifying different
#' global–local shrinkage configurations for the tree step heights. Further
#' methodological details on the Horseshoe Forest framework can be found in 
#' Jacobs, van Wieringen & van der Pas (2026).
#'
#' The \code{horseshoe} prior is the fully Bayesian global-local shrinkage
#' prior, where both the global and local shrinkage parameters are assigned
#' half-Cauchy distributions with scale hyperparameters \code{global_hp} and
#' \code{local_hp}, respectively. The global shrinkage parameter is defined
#' separately for each tree, allowing adaptive regularization per tree.
#'
#' The \code{half-cauchy} prior considers only local shrinkage and does not
#' include a global shrinkage component. It places a half-Cauchy prior on each
#' local shrinkage parameter with scale hyperparameter \code{local_hp}.
#' 
#' The \code{standard} prior (Chipman, George & McCulloch, 2010) corresponds to
#' the classical BART specification, where step heights are given a normal 
#' prior with variance scaled by the number of trees. This prior does not
#' introduce a global shrinkage parameter and does not use global–local 
#' structure.
#'
#' The \code{dirichlet} prior implements the Dirichlet–Sparse splitting rule of 
#' Linero (2018), in which splitting probabilities follow a Dirichlet prior 
#' whose concentration is controlled by a Beta sparsity parameter 
#' (\code{a_dirichlet}, \code{b_dirichlet}) and an expected sparsity level 
#' \code{rho_dirichlet}. 
#'
#' For survival outcomes, the outcome is centred and scaled with a censored
#' normal fit. This fit uses \code{survival::survreg()} if the \pkg{survival}
#' package is installed, and \code{stats::optim()} otherwise. The two agree to
#' about six digits. A fit is therefore not identical draw by draw on machines
#' with and without \pkg{survival}.
#'
#' @references
#' Jacobs, T., van Wieringen, W. N., & van der Pas, S. L. (2026).
#' *Horseshoe Forests for High-Dimensional Causal Survival Analysis.*
#' Bayesian Analysis, advance publication, 1-30.
#' https://doi.org/10.1214/26-BA1603
#'
#' Chipman, H. A., George, E. I., & McCulloch, R. E. (2010).
#' *BART: Bayesian additive regression trees.* Annals of Applied Statistics.
#'
#' Linero, A. R. (2018). *Bayesian regression trees for high-dimensional 
#' prediction and variable selection.* Journal of the American Statistical 
#' Association.
#' 
#' @examples
#' # Example: Continuous outcome with ShrinkageTrees, two priors
#' n <- 50
#' p <- 3
#' X <- matrix(runif(n * p), ncol = p)
#' X_test <- matrix(runif(n * p), ncol = p)
#' y <- X[, 1] + rnorm(n)
#'
#' # Fit ShrinkageTrees with standard horseshoe prior
#' fit_horseshoe <- ShrinkageTrees(y = y,
#'                                 X_train = X,
#'                                 X_test = X_test,
#'                                 outcome_type = "continuous",
#'                                 number_of_trees = 5,
#'                                 prior_type = "horseshoe",
#'                                 local_hp = 1.0 / sqrt(5),
#'                                 global_hp = 1.0 / sqrt(5),
#'                                 N_post = 10,
#'                                 N_burn = 5,
#'                                 store_posterior_sample = TRUE,
#'                                 verbose = FALSE)
#'
#' # Fit ShrinkageTrees with half-Cauchy prior
#' fit_halfcauchy <- ShrinkageTrees(y = y,
#'                                  X_train = X,
#'                                  X_test = X_test,
#'                                  outcome_type = "continuous",
#'                                  number_of_trees = 5,
#'                                  prior_type = "half-cauchy",
#'                                  local_hp = 1 / sqrt(5),
#'                                  N_post = 10,
#'                                  N_burn = 5,
#'                                  store_posterior_sample = TRUE,
#'                                  verbose = FALSE)
#'
#' # Posterior mean predictions
#' pred_horseshoe <- colMeans(fit_horseshoe$train_predictions_sample)
#' pred_halfcauchy <- colMeans(fit_halfcauchy$train_predictions_sample)
#'
#' # Posteriors of the mean (global average prediction)
#' post_mean_horseshoe <- rowMeans(fit_horseshoe$train_predictions_sample)
#' post_mean_halfcauchy <- rowMeans(fit_halfcauchy$train_predictions_sample)
#'
#' # Posterior mean prediction averages
#' mean_pred_horseshoe <- mean(post_mean_horseshoe)
#' mean_pred_halfcauchy <- mean(post_mean_halfcauchy)
#'
#' # Example: Interval-censored survival outcome
#' n <- 50; p <- 3
#' X_ic <- matrix(rnorm(n * p), ncol = p)
#' true_t <- rexp(n, rate = exp(-X_ic[, 1]))
#' left_t  <- true_t * runif(n, 0.5, 1)
#' right_t <- true_t * runif(n, 1, 1.5)
#' exact <- sample(n, 15)
#' left_t[exact] <- true_t[exact]; right_t[exact] <- true_t[exact]
#' rc <- sample(setdiff(seq_len(n), exact), 10); right_t[rc] <- Inf
#'
#' fit_ic <- ShrinkageTrees(left_time = left_t, right_time = right_t,
#'                          X_train = X_ic,
#'                          outcome_type = "interval-censored",
#'                          prior_type = "horseshoe",
#'                          local_hp = 1.0 / sqrt(5),
#'                          global_hp = 1.0 / sqrt(5),
#'                          number_of_trees = 5,
#'                          N_post = 10, N_burn = 5,
#'                          verbose = FALSE)
#'
#' @seealso
#' Model family: \code{\link{HorseTrees}} (horseshoe prior),
#' \code{\link{CausalHorseForest}} (causal inference),
#' \code{\link{CausalShrinkageForest}} (causal, flexible prior).
#'
#' Survival wrappers: \code{\link{SurvivalBART}}, \code{\link{SurvivalDART}}.
#'
#' S3 methods: \code{\link{print.ShrinkageTrees}},
#' \code{\link{summary.ShrinkageTrees}},
#' \code{\link{predict.ShrinkageTrees}},
#' \code{\link{plot.ShrinkageTrees}}.
#'
#' @importFrom Rcpp evalCpp
#' @useDynLib ShrinkageTrees, .registration = TRUE
#' @importFrom stats sd qchisq qnorm pnorm runif
#' @importFrom parallel mclapply detectCores
#' @export
ShrinkageTrees <- function(y = NULL,
                           status = NULL,
                           X_train,
                           X_test = NULL,
                           left_time = NULL,
                           right_time = NULL,
                           outcome_type = "continuous",
                           timescale = "time",
                           number_of_trees = 200,
                           prior_type = "horseshoe",
                           local_hp = NULL,
                           global_hp = NULL,
                           a_dirichlet = 0.5,
                           b_dirichlet = 1.0,
                           rho_dirichlet = NULL,
                           power = 2.0,
                           base = 0.95,
                           p_grow = 0.4,
                           p_prune = 0.4,
                           nu = 3,
                           q = 0.90,
                           sigma = NULL,
                           N_post = 1000,
                           N_burn = 1000,
                           delayed_proposal = 5,
                           store_posterior_sample = TRUE,
                           n_chains = 1,
                           verbose = TRUE) {

  # Checked before the chains are started, so that a wrong value stops here
  timescale <- match.arg(timescale, c("time", "log"))
  .check_sampler_settings(N_post, N_burn, number_of_trees, p_grow, p_prune)
  .check_sigma(sigma)

  # ── Multi-chain dispatch ──────────────────────────────────────────────────
  if (n_chains > 1) {
    # All evaluated arguments, passed on to the per-chain calls
    chain_args <- mget(names(formals(ShrinkageTrees)), envir = environment())
    chains     <- .run_chains(ShrinkageTrees, chain_args, n_chains, verbose)

    combined      <- .combine_chains(chains)
    combined$call <- match.call()
    return(combined)
  }

  # Check outcome_type value
  allowed_types <- c("continuous", "binary", "right-censored", "interval-censored")
  if (!outcome_type %in% allowed_types) {
    stop("Invalid outcome_type. Please choose 'continuous', 'binary',
         'right-censored', or 'interval-censored'.")
  }

  # Check that y is provided for non-interval-censored types
  if (is.null(y) && outcome_type != "interval-censored") {
    stop("'y' is required when outcome_type is not 'interval-censored'.")
  }

  # The checks below assume complete numeric input
  .check_outcome(y, status, left_time, right_time, outcome_type)

  # Check interval-censored arguments
  if (outcome_type == "interval-censored") {
    if (is.null(left_time) || is.null(right_time))
      stop("outcome_type = 'interval-censored' requires 'left_time' and 'right_time'.")
    if (length(left_time) != length(right_time))
      stop("'left_time' and 'right_time' must have the same length.")
    if (any(left_time > right_time))
      stop("All 'left_time' values must be <= corresponding 'right_time' values.")
    if (timescale == "time" && any(left_time <= 0))
      stop("left_time contains non-positive values, but timescale = 'time' requires strictly positive times.")
  }

  # Check prior_type value
  if (prior_type == "horseshoe_fw") stop(.horseshoe_fw_removed("prior_type"))

  allowed_prior <- c("horseshoe", "half-cauchy", "standard", "dirichlet")
  if (!prior_type %in% allowed_prior) {
    stop("Invalid prior_type. Choose 'horseshoe', 'half-cauchy', 'standard' or 'dirichlet'.")
  }
  if (outcome_type == "binary" && prior_type == "dirichlet") {
    stop("prior_type = 'dirichlet' is not available for outcome_type = 'binary'. ",
         "Choose 'horseshoe', 'half-cauchy' or 'standard'.")
  }

  # Prior-specific checks
  #
  # For the horseshoe, unsupplied scales fall back to the default
  # k / sqrt(number_of_trees) with k = HORSESHOE_K_SINGLE, so users need not
  # supply them. Either argument may still be given on its own.
  if (prior_type == "horseshoe") {
    default_hp <- HORSESHOE_K_SINGLE / sqrt(number_of_trees)
    if (is.null(local_hp))  local_hp  <- default_hp
    if (is.null(global_hp)) global_hp <- default_hp
  }

  if (prior_type == "half-cauchy") {
    if (is.null(local_hp)) {
      stop("For prior_type = 'half-cauchy', you must provide local_hp.")
    }
    if (!is.null(global_hp)) {
      warning("global_hp is ignored for 'half-cauchy'.")
    }
    global_hp <- 1
    prior_type <- "halfcauchy"
  }

  # Default reversible flag
  reversible_flag <- TRUE

  # 'standard' BART prior: local-only shrinkage, no RJ moves
  if (prior_type %in% c("standard", "dirichlet")) {
    if (is.null(local_hp)) {
      stop("For prior_type = 'standard', you must provide local_hp.")
    }
    if (!is.null(global_hp)) {
      warning("global_hp is ignored for 'standard' or 'dirichlet' prior.")
    }

    global_hp <- 1          # placeholder (ignored by C++)
    reversible_flag <- FALSE

    if (delayed_proposal > 0) {
      delayed_proposal <- 0
    }
  }

  # The reversible jump moves draw the step heights of a proposed tree in these
  # iterations; without any, the proposal would ignore the data.
  if (reversible_flag && delayed_proposal < 1)
    stop("delayed_proposal must be at least 1 for the 'horseshoe' and ",
         "'half-cauchy' priors.")

  # Check consistency with status argument
  if (outcome_type == "right-censored" && is.null(status)) {
    stop("You specified outcome_type = 'right-censored', but did not provide a
         'status' vector.")
  }
  if (!is.null(status) && !is.null(y) && length(status) != length(y)) {
    stop("The length of 'status' must match the length of 'y'.")
  }

  if (!outcome_type %in% c("right-censored", "interval-censored") && !is.null(status)) {
    warning("You provided a 'status' vector, but outcome_type is not
            'right-censored' or 'interval-censored'. The 'status' vector will be ignored.")
  }

  # Check binary data consistency
  if (outcome_type == "binary" && !all(y %in% c(0, 1))) {
    stop("For outcome_type = 'binary', y must contain only 0 and 1.")
  }
  if (outcome_type == "binary" && length(unique(y)) < 2) {
    stop("For outcome_type = 'binary', y must contain both 0 and 1.")
  }
  if (outcome_type != "binary" && !is.null(y) && all(y %in% c(0, 1))) {
    warning("The outcome y contains only 0 and 1, but outcome_type is not set to
            'binary'. Consider setting outcome_type = 'binary'.")
  }

  # Check survival data and timescale
  if (outcome_type == "right-censored" && timescale == "time" && any(y <= 0)) {
    stop("Outcome contains non-positive values, but timescale = 'time' for survival
         data requires strictly positive times.")
  }

  # Coerce to matrix so nrow/ncol are always defined (e.g. a single covariate
  # passed as a plain vector)
  if (!is.matrix(X_train)) X_train <- as.matrix(X_train)
  if (!is.null(X_test) && !is.matrix(X_test)) X_test <- as.matrix(X_test)
  .check_covariates(X_train, "X_train")
  .check_covariates(X_test,  "X_test")

  # Retrieve dimensions of training data
  n_train <- nrow(X_train)
  p_features <- ncol(X_train)

  # Check if dimensions covariates match with outcome
  if (outcome_type == "interval-censored") {
    if (length(left_time) != n_train)
      stop("The length of 'left_time' must match the number of rows in X_train.")
  } else {
    if (length(y) != n_train)
      stop("The length of outcome vector y must match the number of rows in X_train.")
  }

  # Check if dimensions match with test data. Without test data the sampler
  # still predicts one row (the column means of X_train), so record whether
  # the user gave X_test before it is replaced.
  test_provided <- !is.null(X_test)
  if (test_provided) {
    n_test <- nrow(X_test)
    if (ncol(X_test) != p_features) {
      stop("The number of covariates in X_test must match X_train.")
    }
    X_test <- as.numeric(t(X_test))
  } else {
    n_test <- 1
    X_test <- as.numeric(colMeans(X_train))
  }

  # Force data types to be numeric and plain arrays
  N_post <- as.integer(N_post)[1]
  N_burn <- as.integer(N_burn)[1]
  power <- as.numeric(power)[1]
  base <- as.numeric(base)[1]
  p_grow <- as.numeric(p_grow)[1]
  p_prune <- as.numeric(p_prune)[1]
  X_train_mat <- X_train                 # preserve matrix for predict() / vi plots
  X_train <- as.numeric(t(X_train))

  # Default rho to number of features
  if (is.null(rho_dirichlet)) {
    rho_dirichlet <- p_features
  }
  dirichlet <- prior_type == "dirichlet"
  survival  <- outcome_type %in% c("right-censored", "interval-censored")

  # Only set for interval-censored outcomes
  left_time_raw  <- NULL
  right_time_raw <- NULL
  ic_indicator   <- NULL

  if (outcome_type == "binary") {

    y <- as.numeric(y)
    y_train_raw      <- y
    latent_threshold <- qnorm(mean(y))
    sigma_hat        <- 1
    sigma_known      <- TRUE
    y_mean           <- 0
    lambda           <- 0   # unused for probit

    fit <- probitHorseTrees_cpp(
      nSEXP = n_train,
      pSEXP = p_features,
      n_testSEXP = n_test,
      X_trainSEXP = X_train,
      ySEXP = y,
      X_testSEXP = X_test,
      number_of_treesSEXP = number_of_trees,
      N_postSEXP = N_post,
      N_burnSEXP = N_burn,
      delayed_proposalSEXP = delayed_proposal,
      powerSEXP = power,
      baseSEXP = base,
      p_growSEXP = p_grow,
      p_pruneSEXP = p_prune,
      omegaSEXP = 1,
      latent_thresholdSEXP = latent_threshold,
      param1SEXP = local_hp,
      param2SEXP = global_hp,
      prior_typeSEXP = prior_type,
      reversibleSEXP = reversible_flag,
      store_posterior_sampleSEXP = store_posterior_sample,
      verboseSEXP = verbose
    )

    # The sampler fits P(y = 1) = pnorm(f + latent_threshold). It returns f and
    # the posterior means of the probabilities. Add the offset to f, as y_mean is
    # added for the other outcomes.
    fit$train_predictions <- fit$train_predictions + latent_threshold
    fit$test_predictions  <- fit$test_predictions  + latent_threshold

    if (store_posterior_sample) {
      fit$train_predictions_sample <- fit$train_predictions_sample + latent_threshold
      fit$test_predictions_sample  <- fit$test_predictions_sample  + latent_threshold

      fit$train_probabilities_sample <- pnorm(fit$train_predictions_sample)
      fit$test_probabilities_sample <- pnorm(fit$test_predictions_sample)
    }

  } else {

    # ── Outcome-specific preparation ────────────────────────────────────────
    # Each branch sets: y and y_train_raw (on the modelling scale), status,
    # the centring mean y_mean, and the data-based scale estimate sigma_data.
    if (outcome_type == "right-censored") {

      # Plain numeric vector of log times
      y <- .to_log_time(as.numeric(y), timescale)

      # Save y before centering/standardizing (for predict())
      y_train_raw <- y

      # Obtain estimated mean and standard deviation using censored_info()
      cens_inf   <- censored_info(y, status)
      y_mean     <- cens_inf$mu
      sigma_data <- cens_inf$sd

    } else if (outcome_type == "interval-censored") {

      # Take logs first: the starting value of an interval-censored time is the
      # midpoint of its bounds, and that must not depend on timescale
      left_time  <- .to_log_time(as.numeric(left_time),  timescale)
      right_time <- .to_log_time(as.numeric(right_time), timescale)

      # Derive status, interval-censoring indicator and initial y for MCMC
      ic           <- .interval_censoring(left_time, right_time)
      status       <- ic$status
      ic_indicator <- ic$ic_indicator
      y            <- ic$y

      # Estimate mu and sd. This must see the ORIGINAL bounds: right_time is
      # still Inf for the right-censored subjects, and Surv(type = "interval2")
      # reads a right bound equal to the left bound as an exact event.
      cens_inf <- censored_info(y, status, left_time = left_time,
                                right_time = right_time)

      # For right-censored obs (right_time == Inf): C++ expects finite boundary
      right_time[!is.finite(right_time)] <- left_time[!is.finite(right_time)]

      # Save before centering/standardizing (for predict())
      y_train_raw <- y
      left_time_raw <- left_time
      right_time_raw <- right_time

      y_mean     <- cens_inf$mu
      sigma_data <- cens_inf$sd

    } else {

      # Force outcome to plain numeric vector
      y <- as.numeric(y)

      # Save y before centering/standardizing (for predict())
      y_train_raw <- y

      # Create dummy status vector (not used for continuous)
      status <- rep(1, n_train)

      y_mean     <- mean(y)
      sigma_data <- sd(y)
    }

    # ── Shared from here on ─────────────────────────────────────────────────
    # Determine sigma (scale parameter) and whether it is known
    if (is.null(sigma)) {
      .check_scale(sigma_data)
      sigma_hat <- sigma_data
      sigma_known <- FALSE
    } else {
      sigma_hat <- sigma
      sigma_known <- TRUE
    }

    # The step height SD of the conjugate normal prior is given on the outcome
    # scale; the sampler works on the standardized scale.
    if (prior_type %in% c("standard", "dirichlet")) local_hp <- local_hp / sigma_hat

    # Compute lambda parameter for error distribution prior. The sampler works
    # on the outcome divided by sigma_hat, so on that scale the prior puts
    # probability q on an error SD below 1.
    qchi <- qchisq(1.0 - q, nu)
    lambda <- qchi / nu

    # Center and standardize the outcome
    y <- (y - y_mean) / sigma_hat

    # Censoring bounds on the standardized scale. Without interval censoring
    # the right bound is a copy of y: the sampler overwrites y in place when
    # it augments censored observations.
    if (outcome_type == "interval-censored") {
      left_time_cpp    <- (left_time - y_mean) / sigma_hat
      right_time_cpp   <- (right_time - y_mean) / sigma_hat
      ic_indicator_cpp <- ic_indicator
    } else {
      left_time_cpp    <- numeric(n_train)
      right_time_cpp   <- y + 0
      ic_indicator_cpp <- numeric(n_train)
    }

    fit <- HorseTrees_cpp(
      nSEXP = n_train,
      pSEXP = p_features,
      n_testSEXP = n_test,
      X_trainSEXP = X_train,
      ySEXP = y,
      status_indicatorSEXP = status,
      is_survivalSEXP = survival,
      observed_left_timeSEXP = left_time_cpp,
      observed_right_timeSEXP = right_time_cpp,
      interval_censoring_indicatorSEXP = ic_indicator_cpp,
      X_testSEXP = X_test,
      number_of_treesSEXP = number_of_trees,
      N_postSEXP = N_post,
      N_burnSEXP = N_burn,
      delayed_proposalSEXP = delayed_proposal,
      powerSEXP = power,
      baseSEXP = base,
      p_growSEXP = p_grow,
      p_pruneSEXP = p_prune,
      nuSEXP = nu,
      lambdaSEXP = lambda,
      dirichlet_boolSEXP = dirichlet,
      a_dirichletSEXP = a_dirichlet,
      b_dirichletSEXP = b_dirichlet,
      rho_dirichletSEXP = rho_dirichlet,
      sigmaSEXP = 1,   # sigma_hat on the standardized scale
      sigma_knownSEXP = sigma_known,
      omegaSEXP = 1,
      param1SEXP = local_hp,
      param2SEXP = global_hp,
      prior_typeSEXP = prior_type,
      reversibleSEXP = reversible_flag,
      store_posterior_sampleSEXP = store_posterior_sample,
      verboseSEXP = verbose
    )

    # Back to the scale of the outcome: log time for survival outcomes,
    # whatever the timescale of the input
    back_transform <- function(x) x * sigma_hat + y_mean

    fit$train_predictions <- back_transform(fit$train_predictions)
    fit$test_predictions  <- back_transform(fit$test_predictions)
    if (store_posterior_sample) {
      fit$train_predictions_sample <- back_transform(fit$train_predictions_sample)
      fit$test_predictions_sample  <- back_transform(fit$test_predictions_sample)
    }
  }

  # Remove burn-in of sigma and put it on the scale of the outcome. Select the
  # kept draws: a negative index would drop every draw when N_burn = 0.
  if (!sigma_known) {
    fit$sigma <- fit$sigma[N_burn + seq_len(N_post)] * sigma_hat
  } else if (outcome_type != "binary") {
    fit$sigma <- sigma_hat   # the value the user gave
  }

  obj <- NewShrinkageTrees(
    fit              = fit,
    call             = match.call(),
    outcome_type     = outcome_type,
    timescale        = timescale,
    prior_type_user  = prior_type,
    prior_type_cpp   = prior_type,
    dirichlet        = dirichlet,
    n_train          = n_train,
    p_features       = p_features,
    n_test           = n_test,
    test_provided    = test_provided,
    number_of_trees  = number_of_trees,
    N_post           = N_post,
    N_burn           = N_burn,
    store_posterior_sample = store_posterior_sample,
    sigma_hat        = sigma_hat,
    sigma_known      = sigma_known,
    y_mean           = y_mean,
    y_train          = y_train_raw,
    X_train          = X_train_mat,
    status_train     = if (survival) status else NULL,
    left_time_train  = left_time_raw,
    right_time_train = right_time_raw,
    ic_indicator_train = ic_indicator,
    power            = power,
    base             = base,
    p_grow           = p_grow,
    p_prune          = p_prune,
    delayed_proposal = delayed_proposal,
    reversible       = reversible_flag,
    param1           = local_hp,
    param2           = global_hp,
    omega            = 1,
    a_dirichlet      = a_dirichlet,
    b_dirichlet      = b_dirichlet,
    rho_dirichlet    = rho_dirichlet,
    nu               = nu,
    lambda           = lambda,
    latent_threshold = if (outcome_type == "binary") latent_threshold else NULL
  )

  return(obj)
}
