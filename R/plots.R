# -- Internal helpers ----------------------------------------------------------

.check_ggplot2 <- function() {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop(
      "Package 'ggplot2' is needed for plotting. ",
      "Install it with: install.packages('ggplot2')",
      call. = FALSE
    )
  }
}

# Reshape a concatenated posterior vector into a long data.frame
# with columns: iteration, chain, value.
.to_draws_df <- function(vec, par_name, N_post, n_chains) {
  mat <- matrix(vec, nrow = N_post, ncol = n_chains)
  data.frame(
    iteration = rep(seq_len(N_post), n_chains),
    chain     = factor(rep(seq_len(n_chains), each = N_post)),
    value     = as.vector(mat)
  )
}

# Extract feature names from a matrix, falling back to X1, X2, ... for missing
# and blank names (see .clean_names())
.feature_names <- function(mat) .clean_names(colnames(mat), ncol(mat))

# The trace and density plots show the posterior draws of sigma
.check_sigma_draws <- function(x) {
  if (identical(x$outcome_type, "binary"))
    stop("A binary outcome has no sigma, so there is no trace or density ",
         "plot.", call. = FALSE)
  if (isTRUE(x$preprocess$sigma_known))
    stop("sigma was fixed by the user, so there are no posterior draws to ",
         "plot.", call. = FALSE)
  invisible(NULL)
}

# Build a top-n variable importance plot from a split_probs matrix.
.vi_intervals <- function(sp, X_mat, n_vi, title, ...) {
  colnames(sp) <- .feature_names(X_mat)
  means <- colMeans(sp)
  top <- order(means, decreasing = TRUE)[seq_len(min(n_vi, ncol(sp)))]
  sp_top <- sp[, top, drop = FALSE]

  # Compute summary statistics for each variable
  vi_df <- data.frame(
    variable = factor(colnames(sp_top), levels = rev(colnames(sp_top))),
    mean     = colMeans(sp_top),
    lo50     = apply(sp_top, 2, quantile, 0.25),
    hi50     = apply(sp_top, 2, quantile, 0.75),
    lo95     = apply(sp_top, 2, quantile, 0.025),
    hi95     = apply(sp_top, 2, quantile, 0.975)
  )

  ggplot2::ggplot(vi_df, ggplot2::aes(x = .data$mean, y = .data$variable)) +
    ggplot2::geom_linerange(
      ggplot2::aes(xmin = .data$lo95, xmax = .data$hi95),
      colour = "grey70", linewidth = 0.5
    ) +
    ggplot2::geom_linerange(
      ggplot2::aes(xmin = .data$lo50, xmax = .data$hi50),
      colour = "steelblue", linewidth = 1.5
    ) +
    ggplot2::geom_point(size = 2, colour = "steelblue") +
    ggplot2::labs(x = "Inclusion probability", y = NULL, title = title) +
    ggplot2::theme_bw()
}

# Traceplot: line plot of MCMC draws over iterations, coloured by chain.
.trace_plot <- function(vec, par_name, N_post, n_chains, ...) {
  df <- .to_draws_df(vec, par_name, N_post, n_chains)
  ggplot2::ggplot(df, ggplot2::aes(
    x = .data$iteration, y = .data$value, colour = .data$chain
  )) +
    ggplot2::geom_line(alpha = 0.45, linewidth = 0.3) +
    ggplot2::labs(x = "Iteration", y = par_name, colour = "Chain") +
    ggplot2::theme_bw()
}

# Overlaid density plot of MCMC draws, one curve per chain.
.density_plot <- function(vec, par_name, N_post, n_chains, ...) {
  df <- .to_draws_df(vec, par_name, N_post, n_chains)
  ggplot2::ggplot(df, ggplot2::aes(
    x = .data$value, colour = .data$chain, fill = .data$chain
  )) +
    ggplot2::geom_density(alpha = 0.15) +
    ggplot2::labs(x = par_name, y = "Density", colour = "Chain",
                  fill = "Chain") +
    ggplot2::theme_bw()
}

# Posterior density with shaded credible region.
.area_plot <- function(draws, par_name, prob = 0.95, ...) {
  ci <- quantile(draws, probs = c((1 - prob) / 2, 1 - (1 - prob) / 2))
  df <- data.frame(value = draws)
  ci_pct <- paste0(round(prob * 100), "%")

  ggplot2::ggplot(df, ggplot2::aes(x = .data$value)) +
    ggplot2::geom_density(fill = "steelblue", alpha = 0.3, colour = "steelblue") +
    ggplot2::geom_vline(xintercept = median(draws), colour = "steelblue",
                        linewidth = 0.8) +
    ggplot2::geom_vline(xintercept = ci, colour = "steelblue",
                        linetype = "dashed", linewidth = 0.5) +
    ggplot2::labs(x = par_name, y = "Density",
                  subtitle = paste0(ci_pct, " credible interval")) +
    ggplot2::theme_bw()
}


# -- Survival curve helper -----------------------------------------------------

# Compute posterior survival curves for specified observations or population avg.
# Returns a data.frame with columns: time, surv_mean, surv_lower, surv_upper, obs_id
.survival_curves <- function(x, obs, t_grid, level) {

  .check_level(level)

  if (!x$outcome_type %in% c("right-censored", "interval-censored"))
    stop("Survival curve plot requires a survival outcome type.", call. = FALSE)

  alpha     <- (1 - level) / 2
  has_samples <- isTRUE(x$mcmc$store_posterior_sample) &&
                 !is.null(x$train_predictions_sample)

  # Posterior sigma on the log-time scale, one value per draw. A fixed sigma is
  # stored once per chain, so repeat the value the user gave.
  if (isTRUE(x$preprocess$sigma_known)) {
    n_draws <- if (has_samples) {
      nrow(x$train_predictions_sample)
    } else {
      x$mcmc$N_post * (if (is.null(x$mcmc$n_chains)) 1 else x$mcmc$n_chains)
    }
    sigma_log <- rep(x$preprocess$sigma_hat, n_draws)
  } else {
    sigma_log <- x$sigma
  }
  N_post <- length(sigma_log)

  # Predictions and y_train are stored on the log-time scale
  if (has_samples) mu_matrix <- x$train_predictions_sample  # N_post x n_train
  mu_mean <- x$train_predictions                            # n_train vector

  # Auto-generate time grid on original time scale
  if (is.null(t_grid)) {
    orig_times <- exp(x$data$y_train)  # original-scale times
    t_lo  <- max(min(orig_times) * 0.5, 1e-6)
    t_hi  <- max(orig_times) * 1.2
    t_grid <- seq(t_lo, t_hi, length.out = 200)
  }
  log_t <- log(t_grid)  # length n_t
  n_t   <- length(t_grid)

  # -- Population average (obs = NULL) -----------------------------------------
  if (is.null(obs)) {
    n_train <- length(mu_mean)
    S_sum   <- matrix(0, N_post, n_t)

    if (has_samples) {
      for (i in seq_len(n_train)) {
        z <- (rep(1, N_post) %o% log_t - mu_matrix[, i]) / sigma_log
        S_sum <- S_sum + (1 - pnorm(z))
      }
    } else {
      for (i in seq_len(n_train)) {
        z <- (rep(1, N_post) %o% log_t - mu_mean[i]) / sigma_log
        S_sum <- S_sum + (1 - pnorm(z))
      }
    }
    S_avg <- S_sum / n_train

    df <- data.frame(
      time       = t_grid,
      surv_mean  = colMeans(S_avg),
      surv_lower = cummin(apply(S_avg, 2, quantile, alpha)),
      surv_upper = cummin(apply(S_avg, 2, quantile, 1 - alpha)),
      obs_id     = factor("Average")
    )
    return(df)
  }

  # -- Individual observations -------------------------------------------------
  if (any(obs < 1) || any(obs > length(mu_mean)))
    stop("obs indices must be between 1 and ", length(mu_mean), ".", call. = FALSE)

  dfs <- vector("list", length(obs))
  for (k in seq_along(obs)) {
    i <- obs[k]
    if (has_samples) {
      mu_i <- mu_matrix[, i]  # N_post vector
    } else {
      mu_i <- rep(mu_mean[i], N_post)
    }
    z <- (rep(1, N_post) %o% log_t - mu_i) / sigma_log  # N_post x n_t
    S <- 1 - pnorm(z)

    dfs[[k]] <- data.frame(
      time       = t_grid,
      surv_mean  = colMeans(S),
      surv_lower = cummin(apply(S, 2, quantile, alpha)),
      surv_upper = cummin(apply(S, 2, quantile, 1 - alpha)),
      obs_id     = factor(paste0("Obs ", i))
    )
  }
  do.call(rbind, dfs)
}


# Compute posterior predictive survival curves for a ShrinkageTreesPrediction.
# predictions_sample: N_post x n matrix, sigma: N_post vector, both on the
# log-time scale.
.survival_curves_pred <- function(x, obs, t_grid, level) {

  .check_level(level)

  if (!x$outcome_type %in% c("right-censored", "interval-censored"))
    stop("Survival curve plot requires a survival outcome type.", call. = FALSE)
  if (is.null(x$predictions_sample) || is.null(x$sigma))
    stop("Survival curve plot requires posterior samples. ",
         "These are stored automatically when predict() is called on a ",
         "survival model.", call. = FALSE)

  alpha     <- (1 - level) / 2
  sigma_log <- x$sigma          # already on log-time scale
  N_post    <- length(sigma_log)

  # Log-scale mu matrix (N_post x n)
  mu_matrix <- x$predictions_sample

  n_obs <- ncol(mu_matrix)

  # Auto-generate time grid on original time scale
  if (is.null(t_grid)) {
    orig_preds <- exp(x$mean)
    t_lo  <- max(min(orig_preds) * 0.2, 1e-6)
    t_hi  <- max(orig_preds) * 3
    t_grid <- seq(t_lo, t_hi, length.out = 200)
  }
  log_t <- log(t_grid)
  n_t   <- length(t_grid)

  # -- Population average (obs = NULL) -----------------------------------------
  if (is.null(obs)) {
    S_sum <- matrix(0, N_post, n_t)
    for (i in seq_len(n_obs)) {
      z <- (rep(1, N_post) %o% log_t - mu_matrix[, i]) / sigma_log
      S_sum <- S_sum + (1 - pnorm(z))
    }
    S_avg <- S_sum / n_obs

    df <- data.frame(
      time       = t_grid,
      surv_mean  = colMeans(S_avg),
      surv_lower = cummin(apply(S_avg, 2, quantile, alpha)),
      surv_upper = cummin(apply(S_avg, 2, quantile, 1 - alpha)),
      obs_id     = factor("Average")
    )
    return(df)
  }

  # -- Individual observations -------------------------------------------------
  if (any(obs < 1) || any(obs > n_obs))
    stop("obs indices must be between 1 and ", n_obs, ".", call. = FALSE)

  dfs <- vector("list", length(obs))
  for (k in seq_along(obs)) {
    i <- obs[k]
    mu_i <- mu_matrix[, i]
    z <- (rep(1, N_post) %o% log_t - mu_i) / sigma_log
    S <- 1 - pnorm(z)

    dfs[[k]] <- data.frame(
      time       = t_grid,
      surv_mean  = colMeans(S),
      surv_lower = cummin(apply(S, 2, quantile, alpha)),
      surv_upper = cummin(apply(S, 2, quantile, 1 - alpha)),
      obs_id     = factor(paste0("Obs ", i))
    )
  }
  do.call(rbind, dfs)
}


# Shared ggplot2 builder for survival curve data.frames.
# df: data.frame from .survival_curves() or .survival_curves_pred()
# km_data: optional data.frame(time, surv) for KM overlay
.plot_survival_curves <- function(df, obs, level, km_data = NULL,
                                  title_prefix = "Posterior") {
  ci_pct   <- paste0(round(level * 100), "%")
  n_curves <- nlevels(df$obs_id)

  if (n_curves == 1L) {
    p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$time, y = .data$surv_mean)) +
      ggplot2::geom_ribbon(
        ggplot2::aes(ymin = .data$surv_lower, ymax = .data$surv_upper),
        fill = "steelblue", alpha = 0.3
      ) +
      ggplot2::geom_line(colour = "steelblue", linewidth = 0.8)
  } else {
    p <- ggplot2::ggplot(df, ggplot2::aes(
      x = .data$time, y = .data$surv_mean, colour = .data$obs_id,
      fill = .data$obs_id
    )) +
      ggplot2::geom_ribbon(
        ggplot2::aes(ymin = .data$surv_lower, ymax = .data$surv_upper),
        alpha = 0.15, colour = NA
      ) +
      ggplot2::geom_line(linewidth = 0.7)
  }

  title <- if (is.null(obs)) {
    paste0(title_prefix, " population-averaged survival curve")
  } else {
    paste0(title_prefix, " survival curve", if (n_curves > 1) "s" else "")
  }

  if (!is.null(km_data)) {
    p <- p +
      ggplot2::geom_step(
        data = km_data,
        ggplot2::aes(x = .data$time, y = .data$surv),
        colour = "black", linetype = "dashed", linewidth = 0.5,
        inherit.aes = FALSE
      )
  }

  p +
    ggplot2::labs(
      x        = "Time",
      y        = "Survival probability",
      title    = title,
      subtitle = paste0(ci_pct, " credible band"),
      colour   = NULL,
      fill     = NULL
    ) +
    ggplot2::ylim(0, 1) +
    ggplot2::theme_minimal()
}


# -- plot.ShrinkageTrees -------------------------------------------------------

#' Plot diagnostics for a ShrinkageTrees model
#'
#' Visualises posterior draws using \pkg{ggplot2}.
#' Requires the suggested package \pkg{ggplot2}.
#'
#' @param x A \code{ShrinkageTrees} object.
#' @param type Character; one of:
#'   \describe{
#'     \item{\code{"trace"}}{Sigma traceplot across MCMC iterations (one line
#'       per chain). Useful for assessing chain mixing.}
#'     \item{\code{"density"}}{Overlaid posterior density of sigma, one curve
#'       per chain.}
#'     \item{\code{"vi"}}{Posterior credible intervals for variable inclusion
#'       probabilities (top \code{n_vi} predictors). Only available for
#'       Dirichlet prior models.}
#'     \item{\code{"survival"}}{Posterior survival curves
#'     \eqn{S(t | x_i) = 1 - \Phi((\log t - \mu_i) / \sigma)} with pointwise
#'     credible bands, derived from the AFT log-normal model. Only available
#'     for survival outcome types (\code{"right-censored"} or
#'     \code{"interval-censored"}).
#'     \strong{Population-averaged curve} (default, \code{obs = NULL}):
#'     computes \eqn{\bar{S}(t) = n^{-1} \sum_i S(t | x_i)} at each MCMC
#'     iteration. The credible band reflects posterior uncertainty in both
#'     \eqn{\mu_i} and \eqn{\sigma} when \code{store_posterior_sample = TRUE},
#'     or sigma-only uncertainty otherwise.
#'     \strong{Individual curves} (\code{obs = c(1, 5, ...)}):
#'     one curve per selected training observation with its own credible band.
#'     Set \code{km = TRUE} to overlay the Kaplan--Meier estimate as a
#'     non-parametric reference (population-averaged plot only). For
#'     interval-censored outcomes this is the Turnbull estimate.}
#'   }
#' @param n_vi Integer; number of top variables to display when
#'   \code{type = "vi"}. Default \code{10}.
#' @param obs Integer vector of training-set observation indices for
#'   individual survival curves, or \code{NULL} (default) for the
#'   population-averaged curve. Indices must be between 1 and the number
#'   of training observations. Used only when \code{type = "survival"}.
#' @param t_grid Optional numeric vector of time points (on the original
#'   time scale) at which to evaluate the survival function. If \code{NULL}
#'   (default), a grid of 200 equally spaced points is generated from the
#'   range of observed training times. Used only when
#'   \code{type = "survival"}.
#' @param level Width of the pointwise credible band for
#'   \code{type = "survival"}. Default \code{0.95} (a 95 percent credible
#'   interval at each time point).
#' @param km Logical; if \code{TRUE} and \code{type = "survival"}
#'   with \code{obs = NULL}, overlay the Kaplan--Meier curve (dashed black
#'   step function) as a non-parametric reference. Default \code{FALSE}.
#'   Requires the \pkg{survival} package. Ignored with a message when
#'   \code{obs} is not \code{NULL}.
#' @param ... Additional arguments (currently unused).
#' @return A \pkg{ggplot2} object.
#'
#' @examples
#' \donttest{
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   set.seed(1)
#'   n <- 50; p <- 5
#'   X <- matrix(rnorm(n * p), ncol = p)
#'   y <- X[, 1] + rnorm(n)
#'
#'   # Fit a small continuous model
#'   fit <- ShrinkageTrees(
#'     y = y, X_train = X,
#'     prior_type = "horseshoe",
#'     local_hp = 0.1, global_hp = 0.1,
#'     number_of_trees = 5,
#'     N_post = 50, N_burn = 25,
#'     verbose = FALSE
#'   )
#'
#'   # Sigma traceplot -- check chain mixing
#'   plot(fit, type = "trace")
#'
#'   # Overlaid posterior densities of sigma per chain
#'   plot(fit, type = "density")
#' }
#' }
#' @export
plot.ShrinkageTrees <- function(x,
                                type = c("trace", "density", "vi", "survival"),
                                n_vi = 10,
                                obs = NULL,
                                t_grid = NULL,
                                level = 0.95,
                                km = FALSE,
                                ...) {
  type <- match.arg(type)
  .check_ggplot2()

  if (type == "survival") {
    df <- .survival_curves(x, obs = obs, t_grid = t_grid, level = level)

    # Build KM data if requested
    km_data <- NULL
    if (isTRUE(km) && !is.null(obs)) {
      message("km = TRUE is ignored for individual survival curves ",
              "(only available when obs = NULL).")
    }
    if (isTRUE(km) && is.null(obs)) {
      if (!requireNamespace("survival", quietly = TRUE)) {
        warning("Package 'survival' needed for KM overlay. Skipping.",
                call. = FALSE)
      } else {
        surv_obj <- if (x$outcome_type == "interval-censored") {
          # y_train holds interval midpoints here, so use the bounds. The right
          # bound of a right-censored row is stored as its left bound.
          right      <- x$data$right_time_train
          right_open <- x$data$status_train == 0 & x$data$ic_indicator_train == 0
          right[right_open] <- NA
          survival::Surv(exp(x$data$left_time_train), exp(right),
                         type = "interval2")
        } else {
          survival::Surv(exp(x$data$y_train), x$data$status_train)
        }
        km_fit  <- survival::survfit(surv_obj ~ 1)
        km_data <- data.frame(time = km_fit$time, surv = km_fit$surv)
      }
    }

    return(.plot_survival_curves(df, obs = obs, level = level,
                                 km_data = km_data))
  }

  n_ch   <- if (!is.null(x$mcmc$n_chains)) x$mcmc$n_chains else 1L
  N_post <- x$mcmc$N_post

  if (type == "trace") {
    .check_sigma_draws(x)
    .trace_plot(x$sigma, "sigma", N_post, n_ch, ...)

  } else if (type == "density") {
    .check_sigma_draws(x)
    .density_plot(x$sigma, "sigma", N_post, n_ch, ...)

  } else {
    sp <- x$split_probs
    if (is.null(sp))
      stop("Variable importance not available (split_probs is NULL).",
           call. = FALSE)
    .vi_intervals(sp, x$data$X_train, n_vi,
                  title = "Variable importance", ...)
  }
}


# -- plot.CausalShrinkageForest ------------------------------------------------

#' Plot diagnostics for a CausalShrinkageForest model
#'
#' Visualises posterior draws using \pkg{ggplot2}.
#' Requires the suggested package \pkg{ggplot2}.
#'
#' @param x A \code{CausalShrinkageForest} object.
#' @param type Character; one of:
#'   \describe{
#'     \item{\code{"trace"}}{Sigma traceplot (chain mixing).}
#'     \item{\code{"density"}}{Overlaid posterior density of sigma per chain.}
#'     \item{\code{"ate"}}{Posterior density of the average treatment effect
#'       (ATE) with 95 percent credible region. Requires
#'       \code{store_posterior_sample = TRUE}.}
#'     \item{\code{"cate"}}{Point estimates and 95 percent credible intervals
#'       for the CATE of each training observation, sorted by posterior mean.
#'       Requires \code{store_posterior_sample = TRUE}.}
#'     \item{\code{"vi"}}{Posterior credible intervals for variable inclusion
#'       probabilities (Dirichlet prior only). Controlled by \code{forest}.}
#'   }
#' @param forest For \code{type = "vi"}: which forest to display.
#'   One of \code{"both"} (default), \code{"control"}, or \code{"treat"}.
#'   When \code{"both"}, a named list of two \pkg{ggplot2} objects is returned.
#' @param n_vi Integer; number of top variables for \code{type = "vi"}.
#'   Default \code{10}.
#' @param bayesian_bootstrap Logical; only used when \code{type = "ate"}. If
#'   \code{TRUE} (default), the ATE posterior is computed by reweighting each
#'   iteration's CATE vector with Dirichlet(1, ..., 1) weights, giving the
#'   population ATE (PATE). If \code{FALSE}, equal \eqn{1/n} weights are used,
#'   giving the mixed ATE (MATE).
#' @param ... Additional arguments (currently unused).
#' @return A \pkg{ggplot2} object, or (for \code{type = "vi"} with
#'   \code{forest = "both"}) a named list with elements \code{control} and
#'   \code{treat}.
#'
#' @examples
#' \donttest{
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   set.seed(1)
#'   n <- 60; p <- 5
#'   X <- matrix(rnorm(n * p), ncol = p)
#'   w <- rbinom(n, 1, 0.5)
#'   y <- X[, 1] + w * 1.5 * (X[, 2] > 0) + rnorm(n, sd = 0.5)
#'
#'   fit <- CausalShrinkageForest(
#'     y = y,
#'     X_train_control = X, X_train_treat = X,
#'     treatment_indicator_train = w,
#'     prior_type_control = "horseshoe", prior_type_treat = "horseshoe",
#'     local_hp_control = 0.1, global_hp_control = 0.1,
#'     local_hp_treat  = 0.1, global_hp_treat  = 0.1,
#'     number_of_trees_control = 5, number_of_trees_treat = 5,
#'     N_post = 50, N_burn = 25,
#'     store_posterior_sample = TRUE,
#'     verbose = FALSE
#'   )
#'
#'   plot(fit, type = "trace")
#'   plot(fit, type = "ate")
#'   plot(fit, type = "cate")
#' }
#' }
#' @export
plot.CausalShrinkageForest <- function(x,
                                       type   = c("trace", "density",
                                                  "ate", "cate", "vi"),
                                       forest = c("both", "control", "treat"),
                                       n_vi   = 10,
                                       bayesian_bootstrap = TRUE,
                                       ...) {
  type   <- match.arg(type)
  forest <- match.arg(forest)
  .check_ggplot2()

  n_ch   <- if (!is.null(x$mcmc$n_chains)) x$mcmc$n_chains else 1L
  N_post <- x$mcmc$N_post

  # -- Sigma trace / density --------------------------------------------------
  if (type == "trace") {
    .check_sigma_draws(x)
    return(.trace_plot(x$sigma, "sigma", N_post, n_ch, ...))
  }

  if (type == "density") {
    .check_sigma_draws(x)
    return(.density_plot(x$sigma, "sigma", N_post, n_ch, ...))
  }

  # -- ATE posterior ----------------------------------------------------------
  if (type == "ate") {
    st <- x$train_predictions_sample_treat
    if (is.null(st))
      stop("ATE plot requires store_posterior_sample = TRUE.", call. = FALSE)

    ate_draws <- .ate_samples(st, bayesian_bootstrap = bayesian_bootstrap)
    label <- if (bayesian_bootstrap) "PATE" else "MATE"
    return(.area_plot(ate_draws, label, prob = 0.95, ...))
  }

  # -- CATE distribution ------------------------------------------------------
  if (type == "cate") {
    st <- x$train_predictions_sample_treat
    if (is.null(st))
      stop("CATE plot requires store_posterior_sample = TRUE.", call. = FALSE)

    cate_draws <- st
    cate_mean  <- colMeans(cate_draws)
    cate_lo    <- apply(cate_draws, 2, quantile, 0.025)
    cate_hi    <- apply(cate_draws, 2, quantile, 0.975)

    ord <- order(cate_mean)
    df  <- data.frame(
      obs  = seq_along(cate_mean),
      cate = cate_mean[ord],
      lo   = cate_lo[ord],
      hi   = cate_hi[ord]
    )

    return(
      ggplot2::ggplot(df, ggplot2::aes(x = .data$cate, y = .data$obs)) +
        ggplot2::geom_vline(xintercept = 0, linetype = "dashed",
                            colour = "grey50") +
        ggplot2::geom_linerange(
          ggplot2::aes(xmin = .data$lo, xmax = .data$hi),
          colour = "grey70", alpha = 0.35
        ) +
        ggplot2::geom_point(size = 0.8, alpha = 0.6) +
        ggplot2::labs(
          x     = "CATE",
          y     = "Observations (sorted)"
        ) +
        ggplot2::theme_bw()
    )
  }

  # -- Variable importance ----------------------------------------------------
  if (forest %in% c("control", "both")) {
    sp_c <- x$split_probs_control
    if (is.null(sp_c))
      stop("Control variable importance not available.", call. = FALSE)
    p_control <- .vi_intervals(sp_c, x$data$X_train_control, n_vi,
                               title = "Variable importance - control forest",
                               ...)
  }
  if (forest %in% c("treat", "both")) {
    sp_t <- x$split_probs_treat
    if (is.null(sp_t))
      stop("Treatment variable importance not available.", call. = FALSE)
    p_treat <- .vi_intervals(sp_t, x$data$X_train_treat, n_vi,
                             title = "Variable importance - treatment forest",
                             ...)
  }

  if (forest == "control") return(p_control)
  if (forest == "treat")   return(p_treat)
  list(control = p_control, treat = p_treat)
}


# -- plot.ShrinkageTreesPrediction ---------------------------------------------

#' Plot posterior predictive survival curves
#'
#' Plots posterior predictive survival curves for new observations from
#' a \code{ShrinkageTreesPrediction} object. Only available for survival
#' outcome types (\code{"right-censored"} or \code{"interval-censored"}).
#'
#' @param x A \code{ShrinkageTreesPrediction} object returned by
#'   \code{\link{predict.ShrinkageTrees}} for a survival model.
#' @param type Character; currently only \code{"survival"} is supported.
#' @param obs Integer vector of predicted-observation indices for individual
#'   survival curves, or \code{NULL} (default) for the population-averaged
#'   curve across all predicted observations.
#' @param t_grid Optional numeric vector of time points (on the original
#'   time scale) at which to evaluate the survival function. If \code{NULL}
#'   (default), a grid of 200 equally spaced points is generated
#'   automatically.
#' @param level Width of the pointwise credible band. Default \code{0.95}.
#' @param ... Additional arguments (currently unused).
#' @return A \pkg{ggplot2} object.
#'
#' @examples
#' \donttest{
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   set.seed(1)
#'   n <- 40; p <- 3
#'   X <- matrix(rnorm(n * p), ncol = p)
#'   X_test <- matrix(rnorm(10 * p), ncol = p)
#'   time <- rexp(n, rate = exp(0.5 * X[, 1]))
#'   status <- rbinom(n, 1, 0.7)
#'
#'   fit_surv <- SurvivalBART(
#'     time = time, status = status, X_train = X,
#'     number_of_trees = 5, N_post = 50, N_burn = 25,
#'     store_posterior_sample = TRUE, verbose = FALSE
#'   )
#'
#'   pred <- predict(fit_surv, newdata = X_test)
#'   plot(pred, type = "survival")
#' }
#' }
#' @seealso \code{\link{predict.ShrinkageTrees}},
#'   \code{\link{plot.ShrinkageTrees}}
#' @export
plot.ShrinkageTreesPrediction <- function(x,
                                          type = "survival",
                                          obs = NULL,
                                          t_grid = NULL,
                                          level = 0.95,
                                          ...) {
  type <- match.arg(type, choices = "survival")
  .check_ggplot2()

  df <- .survival_curves_pred(x, obs = obs, t_grid = t_grid, level = level)
  .plot_survival_curves(df, obs = obs, level = level,
                        title_prefix = "Posterior predictive")
}

