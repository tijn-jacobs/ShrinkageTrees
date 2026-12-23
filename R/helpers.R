#' Resolve the number of worker cores for multi-chain MCMC
#'
#' Returns a safe core count that never exceeds CRAN's two-core policy
#' when running under `R CMD check`, honours the `OMP_THREAD_LIMIT`
#' environment variable, and falls back to sequential execution on Windows
#' (where `mclapply` cannot fork).
#'
#' @param n_chains Requested number of chains.
#' @return Integer number of cores to use.
#' @keywords internal
#' @noRd
.resolve_cores <- function(n_chains) {
  if (.Platform$OS.type == "windows") return(1L)
  cap <- if (nzchar(Sys.getenv("_R_CHECK_LIMIT_CORES_"))) 2L else Inf
  tl <- suppressWarnings(as.integer(Sys.getenv("OMP_THREAD_LIMIT", "")))
  if (!is.na(tl) && tl > 0) cap <- min(cap, tl)
  detected <- tryCatch(parallel::detectCores(logical = FALSE),
                       error = function(e) 1L)
  if (is.na(detected) || detected < 1L) detected <- 1L
  as.integer(max(1L, min(n_chains, detected, cap)))
}


#' Put survival times on the log scale
#'
#' `timescale` only describes the input. The models, and everything the package
#' returns, are on the log-time scale.
#'
#' @param x Numeric vector of times, on the scale given by `timescale`.
#' @param timescale `"time"` or `"log"`.
#' @return The log times.
#' @noRd
.to_log_time <- function(x, timescale) {
  if (timescale == "time") log(x) else x
}


#' Derive status, censoring indicator and starting values from interval bounds
#'
#' Shared by the fitting functions and the survival wrappers, so that the
#' encoding of interval-censored data is defined in one place.
#'
#' @param left_time,right_time Numeric vectors of interval bounds. An exact
#'   event has `left_time == right_time`; a right-censored observation has
#'   `right_time = Inf`.
#'
#' @return A list with elements:
#'   \item{status}{1 for an exact event, 0 otherwise.}
#'   \item{ic_indicator}{1 for a finite interval with `left < right`, 0
#'     otherwise.}
#'   \item{y}{Starting value for the latent event time: the event time, the
#'     interval midpoint, or the censoring time.}
#' @noRd
.interval_censoring <- function(left_time, right_time) {
  status <- as.integer(left_time == right_time)
  ic_indicator <- as.integer(left_time < right_time & is.finite(right_time))
  y <- ifelse(status == 1, left_time,
              ifelse(ic_indicator == 1, (left_time + right_time) / 2,
                     left_time))
  list(status = status, ic_indicator = ic_indicator, y = y)
}


#' Check a covariate matrix before it goes to the sampler
#'
#' The sampler has no rule for missing covariates, and a forest without
#' covariates cannot split.
#'
#' @param X A matrix, or `NULL` (then nothing is checked).
#' @param name Name of the argument, for the error message.
#' @return `NULL`, invisibly. Called for its errors.
#' @noRd
.check_covariates <- function(X, name) {
  if (is.null(X)) return(invisible(NULL))
  if (nrow(X) < 1L)
    stop(name, " must have at least one row.", call. = FALSE)
  if (ncol(X) < 1L)
    stop(name, " must have at least one column.", call. = FALSE)
  # as.matrix() turns a data frame with a factor or character column into a
  # character matrix, which as.numeric() would silently fill with NA
  if (!is.numeric(X) && !is.logical(X))
    stop(name, " must be numeric. Convert factor and character columns to ",
         "numeric columns first.", call. = FALSE)
  if (anyNA(X))
    stop(name, " contains missing values (NA/NaN), which are not supported.",
         call. = FALSE)
  if (any(is.infinite(X)))
    stop(name, " contains infinite values, which are not supported.",
         call. = FALSE)
  invisible(NULL)
}


#' Check the outcome before it is used
#'
#' The other checks and the sampler assume complete numeric input. Missing
#' values otherwise give an unclear error or reach the sampler.
#'
#' @param y,status,left_time,right_time The arguments of the fitting function.
#' @param outcome_type The outcome type. `status` is only checked for
#'   `"right-censored"`, and the bounds only for `"interval-censored"`.
#' @param y_name Name of the outcome argument, for the error message.
#' @return `NULL`, invisibly. Called for its errors.
#' @noRd
.check_outcome <- function(y = NULL, status = NULL, left_time = NULL,
                           right_time = NULL, outcome_type, y_name = "y") {
  check <- function(x, name, finite = TRUE) {
    if (is.null(x)) return(invisible(NULL))
    if (!is.numeric(x) && !is.logical(x))
      stop("'", name, "' must be numeric.", call. = FALSE)
    if (anyNA(x))
      stop("'", name, "' contains missing values (NA/NaN), which are not ",
           "supported.", call. = FALSE)
    if (finite && any(is.infinite(x)))
      stop("'", name, "' contains infinite values, which are not supported.",
           call. = FALSE)
    invisible(NULL)
  }

  if (outcome_type == "interval-censored") {
    check(left_time, "left_time")
    # An open right bound is Inf
    check(right_time, "right_time", finite = FALSE)
    if (!is.null(right_time) && any(right_time == -Inf))
      stop("'right_time' contains -Inf. Use Inf for a right-censored ",
           "observation.", call. = FALSE)
  } else {
    check(y, y_name)
    if (outcome_type == "right-censored") {
      check(status, "status")
      if (!is.null(status) && !all(status %in% c(0, 1)))
        stop("'status' must contain only 0 (censored) and 1 (event).",
             call. = FALSE)
    }
  }
  invisible(NULL)
}


#' Check the settings of the sampler
#'
#' The acceptance ratios of the tree moves use `p_grow` and `p_prune` as given.
#' If they sum to more than 1 the sampler proposes prune moves with another
#' probability than the ratios assume.
#'
#' @param N_post,N_burn Numbers of kept and burn-in iterations.
#' @param number_of_trees Number of trees; one value per forest.
#' @param p_grow,p_prune Probabilities of a grow and of a prune move.
#' @return `NULL`, invisibly. Called for its errors.
#' @noRd
.check_sampler_settings <- function(N_post, N_burn, number_of_trees,
                                    p_grow, p_prune) {
  one <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x)

  if (!one(N_post) || N_post < 1)
    stop("N_post must be a single number of at least 1.", call. = FALSE)
  if (!one(N_burn) || N_burn < 0)
    stop("N_burn must be a single number of at least 0.", call. = FALSE)
  if (!is.numeric(number_of_trees) || anyNA(number_of_trees) ||
      any(number_of_trees < 1))
    stop("The number of trees must be at least 1.", call. = FALSE)
  if (!one(p_grow) || !one(p_prune) || p_grow <= 0 || p_prune <= 0 ||
      p_grow + p_prune > 1 + 1e-8)
    stop("p_grow and p_prune must be positive and sum to at most 1.",
         call. = FALSE)
  invisible(NULL)
}


#' Check a fixed error standard deviation
#'
#' A vector would be recycled over the observations when the outcome is
#' standardized, and zero or a negative value gives a fit without meaning.
#'
#' @param sigma The `sigma` argument; `NULL` or a single positive number.
#' @return `NULL`, invisibly. Called for its errors.
#' @noRd
.check_sigma <- function(sigma) {
  if (is.null(sigma)) return(invisible(NULL))
  if (!is.numeric(sigma) || length(sigma) != 1L || !is.finite(sigma) ||
      sigma <= 0)
    stop("'sigma' must be NULL or a single positive number.", call. = FALSE)
  invisible(NULL)
}


#' Check the estimated scale of the outcome
#'
#' The outcome is divided by this estimate. It is `NA` for one observation and
#' 0 for a constant outcome; the sampler then stops with a message about sigma
#' that does not name the cause.
#'
#' @param sigma_data The standard deviation estimated from the outcome.
#' @return `NULL`, invisibly. Called for its errors.
#' @noRd
.check_scale <- function(sigma_data) {
  if (!is.finite(sigma_data) || sigma_data <= 0)
    stop("The standard deviation of the outcome could not be estimated ",
         "(estimate: ", format(sigma_data), "). An outcome that does not ",
         "vary causes this. Give 'sigma' to fit with a fixed error standard ",
         "deviation.", call. = FALSE)
  invisible(NULL)
}


#' Check a credible level
#' @param level The level; a single number strictly between 0 and 1.
#' @return `NULL`, invisibly. Called for its errors.
#' @noRd
.check_level <- function(level) {
  if (!is.numeric(level) || length(level) != 1L || is.na(level) ||
      level <= 0 || level >= 1)
    stop("'level' must be a single number between 0 and 1.", call. = FALSE)
  invisible(NULL)
}


#' Names of the covariates, for labels
#'
#' `cbind(propensity, X)` gives blank names to the columns of an `X` without
#' column names. Blank and missing names become `X<j>`, and repeated names are
#' made unique, so the names can be used as labels and as factor levels.
#'
#' @param nms Column names, or `NULL`.
#' @param p Number of columns.
#' @return A character vector of `p` unique, non-empty names.
#' @noRd
.clean_names <- function(nms, p) {
  if (is.null(nms) || length(nms) != p) nms <- rep("", p)
  nms   <- as.character(nms)
  blank <- is.na(nms) | !nzchar(nms)
  nms[blank] <- paste0("X", which(blank))
  make.unique(nms)
}


#' Compute mean estimate for censored data
#'
#' Estimates the mean and standard deviation for right-censored or
#' interval-censored survival data by the maximum likelihood fit of a normal
#' distribution. Uses `survival::survreg()` if available. If `survival` is
#' missing, or `survreg()` fails or does not converge, the same likelihood is
#' maximised in base R by `.censored_normal_fit()`.
#'
#' @param y Numeric vector of (log-transformed) survival times.
#' @param status Numeric vector; event indicator (1 = event, 0 = censored).
#' @param left_time Optional numeric vector of left boundaries (for interval censoring).
#' @param right_time Optional numeric vector of right boundaries (for interval censoring).
#'   Pass the true bounds: `Inf` for a right-censored row. Equal bounds mark an
#'   exact event, so do not collapse `Inf` onto `left_time` first.
#'
#' @return A list with elements:
#'   \item{mu}{Estimated mean of survival times.}
#'   \item{sd}{Estimated standard deviation of survival times.}
#'
#' @noRd
censored_info <- function(y, status, left_time = NULL, right_time = NULL) {

  # Bounds per row. Equal bounds mark an event, an infinite bound an open end.
  interval <- !is.null(left_time) && !is.null(right_time)
  lo <- if (interval) left_time  else y
  hi <- if (interval) right_time else ifelse(status == 1, y, Inf)

  if (requireNamespace("survival", quietly = TRUE)) {
    surv_obj <- if (interval) {
      # Surv(type = "interval2") reads NA as an open end.
      survival::Surv(ifelse(is.finite(lo), lo, NA_real_),
                     ifelse(is.finite(hi), hi, NA_real_), type = "interval2")
    } else {
      survival::Surv(y, status)
    }

    # survreg() reports non-convergence as a warning
    fit <- tryCatch(survival::survreg(surv_obj ~ 1, dist = "gaussian"),
                    error = function(e) NULL, warning = function(w) NULL)
    if (!is.null(fit)) {
      return(list(mu = as.numeric(fit$coefficients[1]),
                  sd = as.numeric(fit$scale)))
    }
  }

  .censored_normal_fit(lo, hi)
}


#' Maximum likelihood fit of a normal distribution to censored data
#'
#' The model of `survival::survreg(Surv(...) ~ 1, dist = "gaussian")`, on the
#' parameters mean and log standard deviation, solved in base R.
#'
#' @param lo,hi Bounds per row. Equal bounds mark an event, an infinite bound
#'   an open end.
#'
#' @return A list with elements `mu` and `sd`.
#'
#' @importFrom stats dnorm optim pnorm sd
#' @noRd
.censored_normal_fit <- function(lo, hi) {

  keep  <- !is.na(lo) & !is.na(hi)
  lo    <- lo[keep]
  hi    <- hi[keep]
  event <- lo == hi

  # Starting values: events, interval midpoints and the bound of open rows
  closed <- is.finite(lo) & is.finite(hi)
  z  <- ifelse(closed, (lo + hi) / 2, ifelse(is.finite(lo), lo, hi))
  z  <- z[is.finite(z)]
  mu <- mean(z)
  s  <- sd(z)
  if (!is.finite(s) || s <= 0) s <- 1

  # Open rows alone cannot locate the distribution
  if (!any(closed)) return(list(mu = mu, sd = s))

  neg_loglik <- function(par) {
    m  <- par[1]
    sg <- exp(par[2])
    a  <- (lo[!event] - m) / sg
    b  <- (hi[!event] - m) / sg
    # Work in the lower tail, which keeps precision far above m
    flip  <- a > 0
    lower <- ifelse(flip, -b, a)
    upper <- ifelse(flip, -a, b)
    lp_up <- pnorm(upper, log.p = TRUE)
    lp_lo <- pnorm(lower, log.p = TRUE)
    -sum(dnorm(lo[event], m, sg, log = TRUE)) -
      sum(lp_up + log1p(-pmin(exp(lp_lo - lp_up), 1 - 1e-16)))
  }
  fit <- optim(c(mu, log(s)), neg_loglik, method = "BFGS",
               control = list(maxit = 500, reltol = 1e-10))
  if (!all(is.finite(fit$par))) return(list(mu = mu, sd = s))

  list(mu = fit$par[1], sd = exp(fit$par[2]))
}


#' Random number streams for independent chains
#'
#' Draws one seed from the current random number generator and derives one
#' L'Ecuyer-CMRG stream per chain from it. The generator of the user is left as
#' it was after that single draw, so a later call gives other streams.
#'
#' @param n_chains Number of chains.
#' @return A list of `.Random.seed` values, one per chain.
#' @noRd
.chain_streams <- function(n_chains) {
  seed <- sample.int(.Machine$integer.max, 1L)

  # .Random.seed also encodes the RNG kind, so this restores both
  user_state <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
  on.exit(assign(".Random.seed", user_state, envir = globalenv()))

  set.seed(seed, kind = "L'Ecuyer-CMRG", normal.kind = "Inversion",
           sample.kind = "Rejection")
  streams <- vector("list", n_chains)
  streams[[1]] <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
  for (i in seq_len(n_chains)[-1])
    streams[[i]] <- parallel::nextRNGStream(streams[[i - 1]])
  streams
}


#' Run several independent chains of a fitting function
#'
#' Each chain starts from its own random number stream, so the result depends
#' on the current seed but not on the number of cores.
#'
#' @param fun The fitting function to call once per chain.
#' @param args Named list of evaluated arguments for `fun`. `n_chains` and
#'   `verbose` are overridden so each call runs a single silent chain.
#' @param n_chains Number of chains.
#' @param verbose Whether to print a one-line progress message.
#'
#' @return A list of fitted objects, one per chain.
#' @noRd
.run_chains <- function(fun, args, n_chains, verbose) {
  args$n_chains <- 1
  args$verbose  <- FALSE

  n_cores <- .resolve_cores(n_chains)
  if (verbose)
    message("Running ", n_chains, " chains (", n_cores, " cores) ...")

  # On one core the chains run in this session, so put the generator of the
  # user back afterwards, also after an error
  streams    <- .chain_streams(n_chains)
  user_state <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
  on.exit(assign(".Random.seed", user_state, envir = globalenv()))

  res <- parallel::mclapply(
    seq_len(n_chains),
    function(i) {
      assign(".Random.seed", streams[[i]], envir = globalenv())
      do.call(fun, args)
    },
    mc.cores    = n_cores,
    mc.set.seed = FALSE   # the streams above replace the seeds of mclapply()
  )

  # On more than one core mclapply() returns the error of a chain as a
  # "try-error" element, and NULL for a worker that was killed. Stop with the
  # first message, as a fit on one core does.
  failed <- vapply(res, function(r) is.null(r) || inherits(r, "try-error"),
                   logical(1))
  if (any(failed)) {
    first <- res[[which(failed)[1]]]
    why   <- if (is.null(first)) {
      "the worker process stopped without a result (out of memory?)"
    } else {
      cond <- attr(first, "condition")
      if (inherits(cond, "condition")) conditionMessage(cond)
      else trimws(as.character(first))
    }
    stop("Chain ", paste(which(failed), collapse = ", "), " failed: ", why,
         call. = FALSE)
  }
  res
}

# Row-bind (matrices) or concatenate (vectors) one field across chains.
# Both return NULL when no chain has the field.
.pool_matrix <- function(chains, field) {
  mats <- lapply(chains, `[[`, field)
  if (all(vapply(mats, is.null, logical(1)))) return(NULL)
  do.call(rbind, mats)
}
.pool_vector <- function(chains, field) {
  vecs <- lapply(chains, `[[`, field)
  if (all(vapply(vecs, is.null, logical(1)))) return(NULL)
  unlist(vecs)
}

# Internal helper: pool a list of ShrinkageTrees objects (one per chain) into
# a single ShrinkageTrees object with concatenated/averaged posteriors.
.combine_chains <- function(chains) {
  n_chains <- length(chains)
  out      <- chains[[1]]   # use first chain as structural template

  pool_matrix <- function(field) .pool_matrix(chains, field)
  pool_vector <- function(field) .pool_vector(chains, field)

  # ── Posterior sample matrices (rows = MCMC iterations) ───────────────────
  out$train_predictions_sample <- pool_matrix("train_predictions_sample")
  out$test_predictions_sample  <- pool_matrix("test_predictions_sample")

  # ── Posterior means: recompute from pooled samples when available ─────────
  if (!is.null(out$train_predictions_sample)) {
    out$train_predictions <- colMeans(out$train_predictions_sample)
    out$test_predictions  <- colMeans(out$test_predictions_sample)
  } else {
    # store_posterior_sample = FALSE: average the per-chain posterior means
    out$train_predictions <- Reduce("+", lapply(chains, `[[`, "train_predictions")) / n_chains
    out$test_predictions  <- Reduce("+", lapply(chains, `[[`, "test_predictions"))  / n_chains
  }

  # ── Sigma posterior samples ───────────────────────────────────────────────
  out$sigma <- pool_vector("sigma")

  # ── Acceptance ratios (callers always use mean(); we concatenate) ─────────
  out$acceptance_ratio <- pool_vector("acceptance_ratio")

  # ── Binary outcome: pool probability samples ──────────────────────────────
  out$train_probabilities_sample <- pool_matrix("train_probabilities_sample")
  out$test_probabilities_sample  <- pool_matrix("test_probabilities_sample")
  if (!is.null(out$train_probabilities_sample)) {
    out$train_probabilities <- colMeans(out$train_probabilities_sample)
    out$test_probabilities  <- colMeans(out$test_probabilities_sample)
  } else if (!is.null(chains[[1]]$train_probabilities)) {
    out$train_probabilities <- Reduce("+", lapply(chains, `[[`, "train_probabilities")) / n_chains
    out$test_probabilities  <- Reduce("+", lapply(chains, `[[`, "test_probabilities"))  / n_chains
  }

  # ── Variable importance: rbind iteration matrices so vi helpers still work ─
  out$split_probs        <- pool_matrix("split_probs")
  out$alpha_dirichlet    <- pool_vector("alpha_dirichlet")
  out$store_split_counts <- pool_matrix("store_split_counts")

  # ── Chain-level diagnostics ───────────────────────────────────────────────
  out$chains <- list(
    n_chains         = n_chains,
    acceptance_ratios = vapply(chains, function(ch) mean(ch$acceptance_ratio), numeric(1))
  )

  # Record n_chains in mcmc slot (N_post stays per-chain for predict())
  out$mcmc$n_chains <- n_chains

  out
}

# Internal helper: pool a list of CausalShrinkageForest objects (one per chain)
# into a single object with concatenated/averaged posteriors.
.combine_causal_chains <- function(chains) {
  n_chains <- length(chains)
  out      <- chains[[1]]

  pool_matrix <- function(field) .pool_matrix(chains, field)
  pool_vector <- function(field) .pool_vector(chains, field)
  avg <- function(field) Reduce("+", lapply(chains, `[[`, field)) / n_chains

  # ── Posterior sample matrices ─────────────────────────────────────────────
  out$train_predictions_sample_control <- pool_matrix("train_predictions_sample_control")
  out$test_predictions_sample_control  <- pool_matrix("test_predictions_sample_control")
  out$train_predictions_sample_treat   <- pool_matrix("train_predictions_sample_treat")
  out$test_predictions_sample_treat    <- pool_matrix("test_predictions_sample_treat")

  # ── Posterior means ───────────────────────────────────────────────────────
  if (!is.null(out$train_predictions_sample_control)) {
    out$train_predictions_control <- colMeans(out$train_predictions_sample_control)
    out$test_predictions_control  <- colMeans(out$test_predictions_sample_control)
    out$train_predictions_treat   <- colMeans(out$train_predictions_sample_treat)
    out$test_predictions_treat    <- colMeans(out$test_predictions_sample_treat)
  } else {
    out$train_predictions_control <- avg("train_predictions_control")
    out$test_predictions_control  <- avg("test_predictions_control")
    out$train_predictions_treat   <- avg("train_predictions_treat")
    out$test_predictions_treat    <- avg("test_predictions_treat")
  }
  # Draws of the total are not stored, so average the per-chain means
  out$train_predictions <- avg("train_predictions")
  out$test_predictions  <- avg("test_predictions")

  # ── Sigma ─────────────────────────────────────────────────────────────────
  out$sigma <- pool_vector("sigma")

  # ── Treatment codes (invariant coding only) ───────────────────────────────
  out$b0 <- pool_vector("b0")
  out$b1 <- pool_vector("b1")

  # ── Step-height SD ("standard-halfcauchy" priors only) ────────────────────
  out$global_parameters_control <- pool_vector("global_parameters_control")
  out$global_parameters_treat   <- pool_vector("global_parameters_treat")

  # ── Acceptance ratios ─────────────────────────────────────────────────────
  out$acceptance_ratio_control <- pool_vector("acceptance_ratio_control")
  out$acceptance_ratio_treat   <- pool_vector("acceptance_ratio_treat")

  # ── Variable importance ───────────────────────────────────────────────────
  out$split_probs_control        <- pool_matrix("split_probs_control")
  out$split_counts_control       <- pool_matrix("split_counts_control")
  out$split_probs_treat          <- pool_matrix("split_probs_treat")
  out$split_counts_treat         <- pool_matrix("split_counts_treat")
  out$alpha_dirichlet_control    <- pool_vector("alpha_dirichlet_control")
  out$alpha_dirichlet_treat      <- pool_vector("alpha_dirichlet_treat")

  # ── Chain-level diagnostics ───────────────────────────────────────────────
  out$chains <- list(
    n_chains                  = n_chains,
    acceptance_ratios_control = vapply(chains,
      function(ch) mean(ch$acceptance_ratio_control), numeric(1)),
    acceptance_ratios_treat   = vapply(chains,
      function(ch) mean(ch$acceptance_ratio_treat),   numeric(1))
  )

  out$mcmc$n_chains <- n_chains
  out
}

#' Posterior ATE samples from a CATE draw matrix
#'
#' @param tau_samples S x n matrix of posterior CATE draws.
#' @param bayesian_bootstrap If \code{TRUE}, reweight columns at each iteration
#'   with Dirichlet(1, ..., 1) weights, giving posterior draws of the
#'   population ATE. If \code{FALSE}, use equal 1/n weights (mixed ATE,
#'   conditional on the observed covariates).
#' @return Length-S numeric vector of posterior ATE draws.
#' @importFrom stats rexp
#' @noRd
.ate_samples <- function(tau_samples, bayesian_bootstrap = TRUE) {
  if (!bayesian_bootstrap) return(rowMeans(tau_samples))
  S <- nrow(tau_samples)
  n <- ncol(tau_samples)
  W <- matrix(rexp(S * n), nrow = S, ncol = n)
  W <- W / rowSums(W)
  rowSums(W * tau_samples)
}


# Error message for the removed forest-wide horseshoe prior ------------------
#
# The forest-wide update was never run by the sampler, so "horseshoe_fw" fitted
# the same model as "half-cauchy" with the same local scale. The option was
# removed in 2.1.1; this message points users to the equivalent call.
.horseshoe_fw_removed <- function(arg) {
  local_arg <- sub("prior_type", "local_hp", arg, fixed = TRUE)
  paste0(arg, " = 'horseshoe_fw' is no longer supported. ",
         "Use ", arg, " = 'half-cauchy' with the same ", local_arg,
         "; it fits the same model.")
}


# Default horseshoe scale, single-forest models ------------------------------
#
# Used by HorseTrees() and ShrinkageTrees(). The local and global scales are
# both set to k / sqrt(number_of_trees).
#
# Chosen by a sensitivity analysis for k (version 2.2.0): over 40 prediction
# scenarios k = 1 gave a mean coverage of 0.94 with an RMSE close to the lowest.
# The recommended range is 0.5 to 1.5.
#
# Keep in sync with the `k` default in the HorseTrees() signature; the
# regression test in tests/testthat/test-horseshoe-defaults.R asserts this.
HORSESHOE_K_SINGLE <- 1.0

# Default horseshoe scale, causal models -------------------------------------
#
# Used by CausalHorseForest() and CausalShrinkageForest(), applied to both
# forests using each forest's own tree count.
#
# Equal to HORSESHOE_K_SINGLE since version 2.2.0 (it was 1.5). In the same
# sensitivity analysis k = 1 passed in 17 of 18 causal scenarios and k = 1.5 in
# 3: with 1.5 the intervals were too wide and the effects less accurate.
#
# Keep in sync with the `k` default in the CausalHorseForest() signature.
HORSESHOE_K_CAUSAL <- 1.0
