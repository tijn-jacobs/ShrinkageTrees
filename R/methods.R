#' Posterior predictive inference for a ShrinkageTrees model
#'
#' Re-runs the MCMC sampler on new covariate data using the stored training
#' data and hyperparameters, returning posterior mean predictions and credible
#' interval bounds.
#'
#' @param object A fitted \code{ShrinkageTrees} model object.
#' @param newdata A matrix (or object coercible to one) of new covariates with
#'   the same number of columns as the training data.
#' @param level Credible interval width. Default \code{0.95}.
#' @param ... Currently unused.
#' @return A \code{ShrinkageTreesPrediction} object with elements:
#'   \describe{
#'     \item{mean}{Posterior mean predictions (length \code{nrow(newdata)}).
#'       For survival outcomes these, and the interval bounds, are on the
#'       log-time scale.}
#'     \item{lower}{Lower credible interval bound.}
#'     \item{upper}{Upper credible interval bound.}
#'     \item{n}{Number of test observations.}
#'     \item{level}{Credible level used.}
#'     \item{outcome_type}{Outcome type inherited from the fitted model.}
#'     \item{timescale}{Scale of the survival times the model was fitted to. It
#'       describes the input and does not affect the predictions.}
#'     \item{predictions_sample}{(Survival only) \code{N_post} x \code{n}
#'       matrix of posterior draws of the predictions on the log-time scale.}
#'     \item{sigma}{(Survival only) Posterior draws of sigma on the log-time
#'       scale (length \code{N_post}). A fixed \code{sigma} is repeated
#'       once per draw.}
#'   }
#' @seealso \code{\link{HorseTrees}}, \code{\link{ShrinkageTrees}},
#'   \code{\link{print.ShrinkageTreesPrediction}},
#'   \code{\link{summary.ShrinkageTreesPrediction}},
#'   \code{\link{plot.ShrinkageTreesPrediction}}
#' @export
predict.ShrinkageTrees <- function(object, newdata, level = 0.95, ...) {

  .check_level(level)
  if (!is.matrix(newdata)) newdata <- as.matrix(newdata)
  .check_covariates(newdata, "newdata")
  if (ncol(newdata) != object$data_info$p_features)
    stop("newdata has ", ncol(newdata), " columns but the model expects ",
         object$data_info$p_features, ".")

  n_new   <- nrow(newdata)
  X_new   <- as.numeric(t(newdata))
  # The C++ layer reads designs as a flat row-major buffer. data$X_train is
  # kept as a matrix for the variable-importance plots, so flatten it here;
  # passing the matrix lets R coerce it column-major and transposes the
  # training data inside the sampler whenever n != p.
  X_train_flat <- as.numeric(t(object$data$X_train))
  n_train <- object$data_info$n_train
  p       <- object$data_info$p_features
  pre     <- object$preprocess
  args    <- object$args
  alpha   <- (1 - level) / 2

  if (object$outcome_type == "binary") {

    fit <- probitHorseTrees_cpp(
      nSEXP                    = n_train,
      pSEXP                    = p,
      n_testSEXP               = n_new,
      X_trainSEXP              = X_train_flat,
      ySEXP                    = object$data$y_train,
      X_testSEXP               = X_new,
      number_of_treesSEXP      = object$mcmc$number_of_trees,
      N_postSEXP               = object$mcmc$N_post,
      N_burnSEXP               = object$mcmc$N_burn,
      delayed_proposalSEXP     = args$delayed_proposal,
      powerSEXP                = args$power,
      baseSEXP                 = args$base,
      p_growSEXP               = args$p_grow,
      p_pruneSEXP              = args$p_prune,
      omegaSEXP                = args$omega,
      latent_thresholdSEXP     = pre$latent_threshold,
      param1SEXP               = args$param1,
      param2SEXP               = args$param2,
      prior_typeSEXP           = object$prior$prior_type_cpp,
      reversibleSEXP           = args$reversible,
      store_posterior_sampleSEXP = TRUE,
      verboseSEXP              = FALSE
    )

    # The sampler returns f; P(y = 1) = pnorm(f + offset), as in the fit
    sample_prob <- pnorm(fit$test_predictions_sample + pre$latent_threshold)

    out <- list(
      mean         = fit$test_probabilities,
      lower        = apply(sample_prob, 2, quantile, alpha),
      upper        = apply(sample_prob, 2, quantile, 1 - alpha),
      n            = n_new,
      level        = level,
      outcome_type = object$outcome_type,
      timescale    = object$timescale
    )
    class(out) <- "ShrinkageTreesPrediction"
    return(out)

  } else {

    y_std    <- (object$data$y_train - pre$y_mean) / pre$sigma_hat
    survival <- object$outcome_type %in% c("right-censored", "interval-censored")
    status   <- if (survival) object$data$status_train else rep(1L, n_train)

    # Reconstruct interval-censored boundaries if applicable
    if (object$outcome_type == "interval-censored") {
      left_std  <- (object$data$left_time_train  - pre$y_mean) / pre$sigma_hat
      right_std <- (object$data$right_time_train - pre$y_mean) / pre$sigma_hat
      ic_ind    <- object$data$ic_indicator_train
    } else {
      left_std  <- numeric(n_train)
      right_std <- y_std + 0
      ic_ind    <- numeric(n_train)
    }

    fit <- HorseTrees_cpp(
      nSEXP                    = n_train,
      pSEXP                    = p,
      n_testSEXP               = n_new,
      X_trainSEXP              = X_train_flat,
      ySEXP                    = y_std,
      status_indicatorSEXP     = status,
      is_survivalSEXP          = survival,
      observed_left_timeSEXP   = left_std,
      observed_right_timeSEXP  = right_std,
      interval_censoring_indicatorSEXP = ic_ind,
      X_testSEXP               = X_new,
      number_of_treesSEXP      = object$mcmc$number_of_trees,
      N_postSEXP               = object$mcmc$N_post,
      N_burnSEXP               = object$mcmc$N_burn,
      delayed_proposalSEXP     = args$delayed_proposal,
      powerSEXP                = args$power,
      baseSEXP                 = args$base,
      p_growSEXP               = args$p_grow,
      p_pruneSEXP              = args$p_prune,
      nuSEXP                   = args$nu,
      lambdaSEXP               = args$lambda,
      dirichlet_boolSEXP       = isTRUE(object$prior$dirichlet),
      a_dirichletSEXP          = args$a_dirichlet,
      b_dirichletSEXP          = args$b_dirichlet,
      rho_dirichletSEXP        = args$rho_dirichlet,
      sigmaSEXP                = 1,   # sigma_hat on the standardized scale
      sigma_knownSEXP          = pre$sigma_known,
      omegaSEXP                = args$omega,
      param1SEXP               = args$param1,
      param2SEXP               = args$param2,
      prior_typeSEXP           = object$prior$prior_type_cpp,
      reversibleSEXP           = args$reversible,
      store_posterior_sampleSEXP = TRUE,
      verboseSEXP              = FALSE
    )

    # De-standardize. Survival predictions stay on the log-time scale.
    mean_pred   <- fit$test_predictions        * pre$sigma_hat + pre$y_mean
    sample_pred <- fit$test_predictions_sample * pre$sigma_hat + pre$y_mean

    out <- list(
      mean         = mean_pred,
      lower        = apply(sample_pred, 2, quantile, alpha),
      upper        = apply(sample_pred, 2, quantile, 1 - alpha),
      n            = n_new,
      level        = level,
      outcome_type = object$outcome_type,
      timescale    = object$timescale
    )

    # Store posterior samples for survival curve plotting
    if (survival) {
      out$predictions_sample <- sample_pred   # N_post x n_new
      # One sigma per row of predictions_sample, on the log-time scale. A
      # sampled sigma is on the standardized scale and includes burn-in; a
      # fixed sigma was given on the log-time scale and is stored once.
      out$sigma <- if (isTRUE(pre$sigma_known)) {
        rep(pre$sigma_hat, nrow(sample_pred))
      } else {
        fit$sigma[object$mcmc$N_burn + seq_len(object$mcmc$N_post)] *
          pre$sigma_hat
      }
    }

    class(out) <- "ShrinkageTreesPrediction"
    out
  }
}

#' Print a ShrinkageTreesPrediction object
#'
#' Displays a formatted table of posterior mean predictions and credible
#' interval bounds for the first \code{n_head} observations.
#'
#' @param x A \code{ShrinkageTreesPrediction} object.
#' @param n_head Number of observations to display. Default \code{6}.
#' @param digits Number of decimal places. Default \code{3}.
#' @param ... Currently unused.
#' @return Invisibly returns \code{x}.
#' @seealso \code{\link{predict.ShrinkageTrees}},
#'   \code{\link{summary.ShrinkageTreesPrediction}}
#' @export
print.ShrinkageTreesPrediction <- function(x, n_head = 6, digits = 3, ...) {

  ci_pct <- paste0(round(x$level * 100), "%")
  scale_label <- switch(
    x$outcome_type,
    "binary"            = "probability",
    "right-censored"    = ,
    "interval-censored" = "log survival time",
    "fitted value"
  )

  cat("\n")
  cat("ShrinkageTrees predictions\n")
  cat("--------------------------\n")
  lbl <- function(s) sprintf("%-22s", s)
  cat(lbl("Observations:"),      x$n,         "\n", sep = "")
  cat(lbl("Credible interval:"), ci_pct,      "\n", sep = "")
  cat(lbl("Scale:"),             scale_label, "\n", sep = "")

  n_show <- min(n_head, x$n)
  cat("\n")
  cat(sprintf("  %5s  %8s  %8s  %8s\n", "", "mean", "lower", "upper"))
  cat(sprintf("  %5s  %8s  %8s  %8s\n", "", strrep("-", 8), strrep("-", 8), strrep("-", 8)))
  for (i in seq_len(n_show)) {
    cat(sprintf("  [%3d]  %8.*f  %8.*f  %8.*f\n",
                i, digits, x$mean[i], digits, x$lower[i], digits, x$upper[i]))
  }
  if (x$n > n_head)
    cat("  ... (", x$n - n_head, " more)\n", sep = "")

  cat("\n")
  invisible(x)
}

#' Summarise a ShrinkageTreesPrediction object
#'
#' Returns distributional summaries (min, Q1, median, max) of the posterior
#' mean predictions and credible interval bounds across all observations.
#'
#' @param object A \code{ShrinkageTreesPrediction} object.
#' @param ... Currently unused.
#' @return A \code{summary.ShrinkageTreesPrediction} object.
#' @seealso \code{\link{predict.ShrinkageTrees}},
#'   \code{\link{print.summary.ShrinkageTreesPrediction}}
#' @export
summary.ShrinkageTreesPrediction <- function(object, ...) {
  out <- list(
    n            = object$n,
    level        = object$level,
    outcome_type = object$outcome_type,
    timescale    = object$timescale,
    mean         = quantile(object$mean,  c(0, 0.25, 0.5, 1)),
    lower        = quantile(object$lower, c(0, 0.25, 0.5, 1)),
    upper        = quantile(object$upper, c(0, 0.25, 0.5, 1))
  )
  class(out) <- "summary.ShrinkageTreesPrediction"
  out
}

#' Print a ShrinkageTreesPrediction summary
#'
#' Displays distributional summaries (min, Q1, median, max) of the posterior
#' mean predictions and credible interval bounds.
#'
#' @param x A \code{summary.ShrinkageTreesPrediction} object.
#' @param digits Number of decimal places. Default \code{3}.
#' @param ... Currently unused.
#' @return Invisibly returns \code{x}.
#' @seealso \code{\link{summary.ShrinkageTreesPrediction}}
#' @export
print.summary.ShrinkageTreesPrediction <- function(x, digits = 3, ...) {

  ci_pct <- paste0(round(x$level * 100), "%")

  cat("\n")
  cat("ShrinkageTrees prediction summary\n")
  cat("----------------------------------\n")
  lbl <- function(s) sprintf("%-22s", s)
  cat(lbl("Observations:"),      x$n,    "\n", sep = "")
  cat(lbl("Credible interval:"), ci_pct, "\n", sep = "")

  cat("\n")
  cat(sprintf("  %-8s  %8s  %8s  %8s\n", "", "mean", "lower", "upper"))
  cat(sprintf("  %-8s  %8s  %8s  %8s\n", "", strrep("-", 8), strrep("-", 8), strrep("-", 8)))
  nms <- c("Min.", "Q1", "Median", "Max.")
  for (i in seq_along(nms)) {
    cat(sprintf("  %-8s  %8.*f  %8.*f  %8.*f\n",
                nms[i], digits, x$mean[i], digits, x$lower[i], digits, x$upper[i]))
  }

  cat("\n")
  invisible(x)
}

#' Print a ShrinkageTrees model
#'
#' Displays a concise summary of a fitted \code{ShrinkageTrees} model,
#' including outcome type, prior, MCMC settings, acceptance ratio, and
#' posterior mean sigma.
#'
#' @param x A fitted \code{ShrinkageTrees} model object.
#' @param ... Currently unused.
#' @return Invisibly returns \code{x}.
#' @seealso \code{\link{summary.ShrinkageTrees}}, \code{\link{HorseTrees}},
#'   \code{\link{ShrinkageTrees}}
#' @export
print.ShrinkageTrees <- function(x, ...) {
  cat("\n")
  cat("ShrinkageTrees model\n")
  cat("---------------------\n")

  lbl <- function(s) sprintf("%-22s", s)

  cat(lbl("Outcome type:"), .outcome_label(x$outcome_type), "\n", sep = "")
  cat(lbl("Prior:"), x$prior$prior_type_user, "\n", sep = "")
  cat(lbl("Number of trees:"), x$mcmc$number_of_trees, "\n", sep = "")
  cat(lbl("Training size (n):"), x$data_info$n_train, "\n", sep = "")
  cat(lbl("Number of features:"), x$data_info$p_features, "\n", sep = "")
  n_ch <- x$mcmc$n_chains
  if (!is.null(n_ch) && n_ch > 1) {
    cat(lbl("Chains:"),          n_ch,         "\n", sep = "")
    cat(lbl("Draws per chain:"), x$mcmc$N_post,
        " (burn-in ", x$mcmc$N_burn, ")\n", sep = "")
  } else {
    cat(lbl("Posterior draws:"), x$mcmc$N_post,
        " (burn-in ", x$mcmc$N_burn, ")\n", sep = "")
  }

  if (!is.null(x$chains)) {
    cat(lbl("Acceptance ratio:"),
        paste(round(x$chains$acceptance_ratios, 3), collapse = ", "),
        " (per chain)\n", sep = "")
  } else if (!is.null(x$acceptance_ratio)) {
    cat(lbl("Acceptance ratio:"), round(mean(x$acceptance_ratio), 3), "\n",
        sep = "")
  }

  if (!x$preprocess$sigma_known && !is.null(x$sigma))
    cat(lbl("Posterior mean sigma:"), round(mean(x$sigma), 3), "\n", sep = "")

  cat("\n")
  invisible(x)
}

# -- summary ------------------------------------------------------------------

# Results for survival outcomes are on the log-time scale, whatever the
# timescale of the input.
.outcome_label <- function(outcome_type) {
  switch(
    outcome_type,
    "continuous"        = "Continuous",
    "binary"            = "Binary (probit)",
    "right-censored"    = "Right-censored (AFT, log-time scale)",
    "interval-censored" = "Interval-censored (AFT, log-time scale)",
    outcome_type
  )
}

.sigma_summary <- function(sigma) {
  c(
    mean  = mean(sigma),
    sd    = sd(sigma),
    lower = unname(quantile(sigma, 0.025)),
    upper = unname(quantile(sigma, 0.975))
  )
}

.pred_summary <- function(preds) {
  c(mean = mean(preds), sd = sd(preds),
    min  = min(preds),  max = max(preds))
}

# Blank names, as cbind(propensity, X) gives for an X without column names,
# become X<j> (see .clean_names())
.vi_labels <- function(labels, mat) {
  if (length(labels) != ncol(mat)) labels <- colnames(mat)
  .clean_names(labels, ncol(mat))
}

# Variable importance: per covariate the average share of the splits that use
# it. `labels` are the column names of the covariates. The attribute "measure"
# says what the values are, for print().
.vi_from_counts <- function(counts, labels = NULL) {
  totals <- rowSums(counts)
  shares <- counts / totals
  # A draw in which the forest has no split at all uses no variable: its share
  # is 0 for every variable (0 / 0 would give NaN and drop the variable).
  shares[totals == 0, ] <- 0
  vi <- colMeans(shares)
  names(vi) <- .vi_labels(labels, counts)
  vi <- sort(vi, decreasing = TRUE)
  attr(vi, "measure") <- "share of splits"
  vi
}

# With the Dirichlet prior: the posterior inclusion probability of each
# covariate, the share of draws in which it is used in at least one split
# (Linero, 2018). These do not sum to 1, unlike the split probabilities.
.vi_inclusion <- function(counts, labels = NULL) {
  vi <- colMeans(counts > 0)
  names(vi) <- .vi_labels(labels, counts)
  vi <- sort(vi, decreasing = TRUE)
  attr(vi, "measure") <- "inclusion probability"
  vi
}

# Print the top n_vi values of a variable importance vector, wrapped to the
# width of the console
.print_vi <- function(vi, n_vi, title) {
  if (is.null(vi)) return(invisible(NULL))
  measure <- attr(vi, "measure")
  cat("\n", title, if (!is.null(measure)) paste0(" (", measure, ")"), sep = "")
  if (length(vi) > n_vi) cat(", top ", n_vi, " of ", length(vi), sep = "")
  cat(":\n")
  vi      <- head(vi, n_vi)
  entries <- paste0(names(vi), ": ", formatC(unname(vi), format = "f", digits = 3))
  width   <- getOption("width", 80L)
  line    <- ""
  for (entry in entries) {
    longer <- if (nzchar(line)) paste0(line, "   ", entry) else paste0("  ", entry)
    if (nzchar(line) && nchar(longer) > width) {
      cat(line, "\n", sep = "")
      line <- paste0("  ", entry)
    } else {
      line <- longer
    }
  }
  cat(line, "\n", sep = "")
  invisible(NULL)
}

#' Summarise a ShrinkageTrees model
#'
#' Returns an inspectable list with posterior sigma summaries, prediction
#' summaries, variable importance, and MCMC diagnostics.
#'
#' @param object A fitted \code{ShrinkageTrees} model object.
#' @param ... Currently unused.
#' @return A \code{summary.ShrinkageTrees} object with elements:
#'   \describe{
#'     \item{call}{The original model call.}
#'     \item{outcome_type}{Outcome type (\code{"continuous"}, \code{"binary"},
#'       \code{"right-censored"}, or \code{"interval-censored"}).}
#'     \item{timescale}{Scale of the survival times the model was fitted to
#'       (\code{"time"} or \code{"log"}). It does not affect the summaries,
#'       which are on the log-time scale.}
#'     \item{prior}{Prior specification.}
#'     \item{mcmc}{MCMC settings (trees, draws, burn-in).}
#'     \item{data_info}{Training and test data dimensions.}
#'     \item{sigma}{Named vector with posterior mean, SD, and 95 percent
#'       credible interval of sigma (continuous and survival outcomes only).}
#'     \item{predictions}{List with \code{train} (and optionally \code{test})
#'       prediction summaries (mean, SD, range).}
#'     \item{variable_importance}{Named vector, sorted decreasingly (if
#'       available): per covariate the average share of the splits that use it,
#'       or with the Dirichlet prior the posterior inclusion probability (the
#'       share of draws in which the covariate is used in at least one split).
#'       The names are the column names of \code{X_train}.}
#'     \item{acceptance_ratio}{MCMC acceptance ratio vector.}
#'     \item{diagnostics}{(When \pkg{coda} is installed and a chain has more
#'       than one draw) A list with
#'       \code{ess} (effective sample size) and, for multi-chain fits,
#'       \code{rhat} (Gelman--Rubin \eqn{\hat{R}}).}
#'   }
#' @seealso \code{\link{print.summary.ShrinkageTrees}},
#'   \code{\link{as.mcmc.list.ShrinkageTrees}},
#'   \code{\link{HorseTrees}}, \code{\link{ShrinkageTrees}}
#' @export
summary.ShrinkageTrees <- function(object, ...) {

  out <- list(
    call         = object$call,
    outcome_type = object$outcome_type,
    timescale    = object$timescale,
    prior        = object$prior,
    mcmc         = object$mcmc,
    data_info    = object$data_info
  )

  if (!object$preprocess$sigma_known && !is.null(object$sigma))
    out$sigma <- .sigma_summary(object$sigma)

  out$predictions <- list(
    train = .pred_summary(object$train_predictions),
    test  = if (isTRUE(object$data_info$test_provided))
              .pred_summary(object$test_predictions)
  )

  labels <- colnames(object$data$X_train)
  counts <- object$store_split_counts
  if (!is.null(counts))
    out$variable_importance <- if (isTRUE(object$prior$dirichlet))
      .vi_inclusion(counts, labels) else .vi_from_counts(counts, labels)

  out$acceptance_ratio <- object$acceptance_ratio
  if (!is.null(object$chains))
    out$chains <- object$chains

  out$diagnostics <- .mcmc_diagnostics(object)

  class(out) <- "summary.ShrinkageTrees"
  out
}

#' Print a ShrinkageTrees model summary
#'
#' Displays a detailed summary of a \code{ShrinkageTrees} model, including
#' model specification, posterior sigma, prediction summaries, optionally the
#' variable importance, and MCMC diagnostics.
#'
#' @param x A \code{summary.ShrinkageTrees} object.
#' @param n_vi Maximum number of variables to show when
#'   \code{variable_importance = TRUE}. Default \code{10}.
#' @param variable_importance Whether to print the variable importance.
#'   Default \code{FALSE}. The values are always in
#'   \code{x$variable_importance}.
#' @param ... Currently unused.
#' @return Invisibly returns \code{x}.
#' @seealso \code{\link{summary.ShrinkageTrees}}
#' @export
print.summary.ShrinkageTrees <- function(x, n_vi = 10, variable_importance = FALSE,
                                         ...) {

  cat("\n")
  cat("ShrinkageTrees model summary\n")
  cat("============================\n")
  cat("Call: "); print(x$call)
  cat("\n")
  cat("Outcome: ", .outcome_label(x$outcome_type),
      " | Prior: ", x$prior$prior_type_user,
      " | Trees: ", x$mcmc$number_of_trees, "\n", sep = "")
  n_ch <- x$mcmc$n_chains
  draws_str <- if (!is.null(n_ch) && n_ch > 1)
    paste0(x$mcmc$N_post, " x ", n_ch, " chains (burn-in ", x$mcmc$N_burn, ")")
  else
    paste0(x$mcmc$N_post, " (burn-in ", x$mcmc$N_burn, ")")
  cat("Data:    n = ", x$data_info$n_train,
      ", p = ", x$data_info$p_features,
      " | Draws: ", draws_str, "\n", sep = "")

  if (!is.null(x$sigma)) {
    cat("\nPosterior sigma:\n")
    cat("  Mean: ", round(x$sigma["mean"],  3),
        "  SD: ",   round(x$sigma["sd"],    3),
        "  95% CI: [", round(x$sigma["lower"], 3),
        ", ",          round(x$sigma["upper"], 3), "]\n", sep = "")
  }

  cat("\nPredictions (posterior mean):\n")
  fmt_pred <- function(p) {
    paste0("mean = ", round(p["mean"], 3),
           ", sd = ",  round(p["sd"],   3),
           ", range = [", round(p["min"], 3), ", ", round(p["max"], 3), "]")
  }
  cat("  Train: ", fmt_pred(x$predictions$train), "\n", sep = "")
  if (!is.null(x$predictions$test))
    cat("  Test:  ", fmt_pred(x$predictions$test), "\n", sep = "")

  if (isTRUE(variable_importance))
    .print_vi(x$variable_importance, n_vi, "Variable importance")

  if (!is.null(x$chains)) {
    cat("\nMCMC acceptance ratio (per chain): ",
        paste(round(x$chains$acceptance_ratios, 3), collapse = ", "), "\n",
        sep = "")
  } else if (!is.null(x$acceptance_ratio)) {
    cat("\nMCMC acceptance ratio: ", round(mean(x$acceptance_ratio), 3), "\n",
        sep = "")
  }

  if (!is.null(x$diagnostics)) {
    cat("\nConvergence diagnostics (coda):\n")
    if (!is.null(x$diagnostics$rhat))
      cat("  Gelman-Rubin R-hat: ",
          paste(names(x$diagnostics$rhat), round(x$diagnostics$rhat, 3),
                sep = " = ", collapse = ", "), "\n", sep = "")
    cat("  Effective sample size: ",
        paste(names(x$diagnostics$ess), round(x$diagnostics$ess, 0),
              sep = " = ", collapse = ", "), "\n", sep = "")
  }

  cat("\n")
  invisible(x)
}

#' Summarise a CausalShrinkageForest model
#'
#' Returns an inspectable list with treatment effect estimates, prognostic
#' function summaries, posterior sigma, variable importance for each forest,
#' and MCMC diagnostics.
#'
#' @param object A fitted \code{CausalShrinkageForest} model object.
#' @param bayesian_bootstrap Logical; if \code{TRUE} (default), the ATE
#'   posterior is computed by reweighting the per-iteration CATE vector with
#'   Dirichlet(1, ..., 1) weights (Bayesian bootstrap). This gives a draw from
#'   the posterior of the \emph{population} ATE (PATE), with a credible
#'   interval that accounts for uncertainty in the covariate distribution. If
#'   \code{FALSE}, equal \eqn{1/n} weights are used, giving the mixed ATE
#'   (MATE), which conditions on the observed covariates. Ignored when
#'   posterior samples are not stored.
#'
#'   The weights are random. With \code{TRUE} two calls give slightly
#'   different intervals, and the call advances the random number generator.
#'   Call \code{set.seed()} first for a reproducible summary.
#' @param ... Currently unused.
#' @return A \code{summary.CausalShrinkageForest} object with elements:
#'   \describe{
#'     \item{call}{The original model call.}
#'     \item{outcome_type}{Outcome type.}
#'     \item{timescale}{Scale of the survival times the model was fitted to. It
#'       does not affect the summaries, which are on the log-time scale.}
#'     \item{prior}{Prior specification for control and treatment forests.}
#'     \item{mcmc}{MCMC settings.}
#'     \item{data_info}{Training and test data dimensions.}
#'     \item{treatment_effect}{List with \code{ate} (posterior mean ATE),
#'       \code{cate_sd} (SD of individual CATEs), and optionally
#'       \code{ate_lower}, \code{ate_upper} (95 percent credible interval;
#'       requires \code{store_posterior_sample = TRUE}) and
#'       \code{bayesian_bootstrap} (the flag used to produce the CI).}
#'     \item{prognostic}{Summary of the prognostic function (mean, SD, range).}
#'     \item{sigma}{Named vector with posterior mean, SD, and 95 percent
#'       credible interval of sigma (if estimated).}
#'     \item{variable_importance_control}{Variable importance for the control
#'       forest (if available), as in \code{\link{summary.ShrinkageTrees}}.
#'       The names are the column names of \code{X_train_control}.}
#'     \item{variable_importance_treat}{The same for the treatment forest, with
#'       the column names of \code{X_train_treat}.}
#'     \item{acceptance_ratios}{List with acceptance ratios for each forest.}
#'   }
#' @seealso \code{\link{print.summary.CausalShrinkageForest}},
#'   \code{\link{CausalHorseForest}}, \code{\link{CausalShrinkageForest}}
#' @export
summary.CausalShrinkageForest <- function(object, bayesian_bootstrap = TRUE, ...) {


  out <- list(
    call         = object$call,
    outcome_type = object$outcome_type,
    timescale    = object$timescale,
    prior        = object$prior,
    mcmc         = object$mcmc,
    data_info    = object$data_info
  )

  tau <- object$train_predictions_treat
  te  <- list(ate = mean(tau), cate_sd = sd(tau))

  if (!is.null(object$train_predictions_sample_treat)) {
    ate_samples  <- .ate_samples(object$train_predictions_sample_treat,
                                 bayesian_bootstrap = bayesian_bootstrap)
    te$ate       <- mean(ate_samples)
    te$ate_lower <- unname(quantile(ate_samples, 0.025))
    te$ate_upper <- unname(quantile(ate_samples, 0.975))
    te$bayesian_bootstrap <- bayesian_bootstrap
  }
  out$treatment_effect <- te

  out$prognostic <- .pred_summary(object$train_predictions_control)

  if (!object$preprocess$sigma_known && !is.null(object$sigma))
    out$sigma <- .sigma_summary(object$sigma)

  labels_control <- colnames(object$data$X_train_control)
  labels_treat   <- colnames(object$data$X_train_treat)
  counts_control <- object$split_counts_control
  if (!is.null(counts_control))
    out$variable_importance_control <-
      if (isTRUE(object$prior$control$dirichlet))
        .vi_inclusion(counts_control, labels_control)
      else .vi_from_counts(counts_control, labels_control)

  counts_treat <- object$split_counts_treat
  if (!is.null(counts_treat))
    out$variable_importance_treat <-
      if (isTRUE(object$prior$treat$dirichlet))
        .vi_inclusion(counts_treat, labels_treat)
      else .vi_from_counts(counts_treat, labels_treat)

  out$acceptance_ratios <- list(
    control = object$acceptance_ratio_control,
    treat   = object$acceptance_ratio_treat
  )
  if (!is.null(object$chains))
    out$acceptance_ratios$per_chain <- object$chains

  class(out) <- "summary.CausalShrinkageForest"
  out
}

#' Print a CausalShrinkageForest model summary
#'
#' Displays a detailed summary of a \code{CausalShrinkageForest} model,
#' including model specification, treatment effect estimates, prognostic
#' function, posterior sigma, optionally the variable importance for each
#' forest, and MCMC diagnostics.
#'
#' @param x A \code{summary.CausalShrinkageForest} object.
#' @param n_vi Maximum number of variables to show per forest when
#'   \code{variable_importance = TRUE}. Default \code{10}.
#' @param variable_importance Whether to print the variable importance.
#'   Default \code{FALSE}. The values are always in
#'   \code{x$variable_importance_control} and \code{x$variable_importance_treat}.
#' @param ... Currently unused.
#' @return Invisibly returns \code{x}.
#' @seealso \code{\link{summary.CausalShrinkageForest}}
#' @export
print.summary.CausalShrinkageForest <- function(x, n_vi = 10,
                                                variable_importance = FALSE, ...) {
  
  cat("\n")
  cat("CausalShrinkageForest model summary\n")
  cat("=====================================\n")
  cat("Call: "); print(x$call)
  cat("\n")
  cat("Outcome: ", .outcome_label(x$outcome_type), "\n", sep = "")
  cat("Prior:   control = ", x$prior$control$prior_type_user,
      ", treatment = ", x$prior$treat$prior_type_user, "\n", sep = "")
  cat("Trees:   control = ", x$mcmc$number_of_trees_control,
      ", treatment = ", x$mcmc$number_of_trees_treat, "\n", sep = "")
  n_ch <- x$mcmc$n_chains
  draws_str <- if (!is.null(n_ch) && n_ch > 1)
    paste0(x$mcmc$N_post, " x ", n_ch, " chains (burn-in ", x$mcmc$N_burn, ")")
  else
    paste0(x$mcmc$N_post, " (burn-in ", x$mcmc$N_burn, ")")
  cat("Data:    n = ", x$data_info$n_train,
      ", p_control = ", x$data_info$p_control,
      ", p_treat = ", x$data_info$p_treat,
      " | Draws: ", draws_str, "\n", sep = "")

  cat("\nTreatment effect:\n")
  te <- x$treatment_effect
  if (!is.null(te$ate_lower)) {
    ate_label <- if (isTRUE(te$bayesian_bootstrap)) "PATE" else "MATE"
    ci_label  <- if (isTRUE(te$bayesian_bootstrap))
      "95% CI (Bayesian bootstrap)"
    else
      "95% CI"
    cat("  ", ate_label, ":    ", round(te$ate, 4),
        "  ", ci_label, ": [", round(te$ate_lower, 4), ", ",
                               round(te$ate_upper, 4), "]\n", sep = "")
  } else {
    cat("  ATE:     ", round(te$ate, 4),
        "  (no CI -- refit with store_posterior_sample = TRUE)\n", sep = "")
  }
  cat("  CATE SD: ", round(te$cate_sd, 4), "\n", sep = "")

  cat("\nPrognostic function (mu):\n")
  p <- x$prognostic
  cat("  Mean: ", round(p["mean"], 3),
      "  SD: ",   round(p["sd"],   3),
      "  Range: [", round(p["min"], 3), ", ", round(p["max"], 3), "]\n",
      sep = "")

  if (!is.null(x$sigma)) {
    cat("\nPosterior sigma:\n")
    cat("  Mean: ", round(x$sigma["mean"],  3),
        "  SD: ",   round(x$sigma["sd"],    3),
        "  95% CI: [", round(x$sigma["lower"], 3),
        ", ",          round(x$sigma["upper"], 3), "]\n", sep = "")
  }

  if (isTRUE(variable_importance)) {
    .print_vi(x$variable_importance_control, n_vi,
              "Variable importance - control forest")
    .print_vi(x$variable_importance_treat, n_vi,
              "Variable importance - treatment forest")
  }

  if (!is.null(x$acceptance_ratios$per_chain)) {
    pc <- x$acceptance_ratios$per_chain
    cat("\nMCMC acceptance ratios (per chain):\n")
    cat("  control:   ",
        paste(round(pc$acceptance_ratios_control, 3), collapse = ", "), "\n",
        sep = "")
    cat("  treatment: ",
        paste(round(pc$acceptance_ratios_treat,   3), collapse = ", "), "\n",
        sep = "")
  } else {
    cat("\nMCMC acceptance ratios:",
        " control = ", round(mean(x$acceptance_ratios$control), 3),
        ", treatment = ", round(mean(x$acceptance_ratios$treat), 3), "\n",
        sep = "")
  }

  cat("\n")
  invisible(x)
}

#' Print a CausalShrinkageForest model
#'
#' Displays a concise summary of a fitted \code{CausalShrinkageForest} model
#' with per-forest columns for priors, tree counts, feature counts, and MCMC
#' acceptance ratios.
#'
#' @param x A fitted \code{CausalShrinkageForest} model object.
#' @param ... Currently unused.
#' @return Invisibly returns \code{x}.
#' @seealso \code{\link{summary.CausalShrinkageForest}},
#'   \code{\link{CausalHorseForest}}, \code{\link{CausalShrinkageForest}}
#' @export
print.CausalShrinkageForest <- function(x, ...) {

  cat("\n")
  cat("CausalShrinkageForest model\n")
  cat("---------------------------\n")

  lbl <- function(s) sprintf("%-22s", s)

  # -- General info ----------------------------------------------------------
  cat(lbl("Outcome type:"), .outcome_label(x$outcome_type),
      "\n", sep = "")
  cat(lbl("Training size (n):"), x$data_info$n_train, "\n", sep = "")
  n_ch <- x$mcmc$n_chains
  if (!is.null(n_ch) && n_ch > 1) {
    cat(lbl("Chains:"),          n_ch,          "\n", sep = "")
    cat(lbl("Draws per chain:"), x$mcmc$N_post,
        " (burn-in ", x$mcmc$N_burn, ")\n", sep = "")
  } else {
    cat(lbl("Posterior draws:"), x$mcmc$N_post,
        " (burn-in ", x$mcmc$N_burn, ")\n", sep = "")
  }

  if (!x$preprocess$sigma_known && !is.null(x$sigma))
    cat(lbl("Posterior mean sigma:"), round(mean(x$sigma), 3), "\n", sep = "")

  # -- Per-forest info (side by side) ----------------------------------------
  col  <- function(s) sprintf("%-20s", s)
  hdr  <- function(s) sprintf("%-20s", s)

  cat("\n")
  cat(sprintf("%-22s", ""), hdr("Control"), hdr("Treatment"), "\n", sep = "")
  cat(sprintf("%-22s", ""), strrep("-", 19), " ", strrep("-", 19), "\n",
      sep = "")

  cat(lbl("Prior:"),
      col(x$prior$control$prior_type_user),
      col(x$prior$treat$prior_type_user), "\n", sep = "")
  cat(lbl("Number of trees:"),
      col(x$mcmc$number_of_trees_control),
      col(x$mcmc$number_of_trees_treat), "\n", sep = "")
  cat(lbl("Number of features:"),
      col(x$data_info$p_control),
      col(x$data_info$p_treat), "\n", sep = "")

  if (!is.null(x$chains)) {
    acc_c <- paste(round(x$chains$acceptance_ratios_control, 3), collapse = ", ")
    acc_t <- paste(round(x$chains$acceptance_ratios_treat,   3), collapse = ", ")
    cat(lbl("Acceptance ratio:"), col(acc_c), col(acc_t), "(per chain)\n",
        sep = "")
  } else if (!is.null(x$acceptance_ratio_control) ||
             !is.null(x$acceptance_ratio_treat)) {
    acc_c <- if (!is.null(x$acceptance_ratio_control))
               round(mean(x$acceptance_ratio_control), 3) else "-"
    acc_t <- if (!is.null(x$acceptance_ratio_treat))
               round(mean(x$acceptance_ratio_treat), 3) else "-"
    cat(lbl("Acceptance ratio:"), col(acc_c), col(acc_t), "\n", sep = "")
  }

  cat("\n")
  invisible(x)
}

# ── as.mcmc.list.ShrinkageTrees ───────────────────────────────────────────────

#' Convert MCMC output to a coda mcmc.list
#'
#' Converts the posterior draws stored in a \code{ShrinkageTrees} object into
#' a \code{\link[coda]{mcmc.list}} for use with the \pkg{coda} package's
#' convergence diagnostics (Gelman--Rubin \eqn{\hat{R}}, effective sample
#' size, Geweke test, etc.).
#'
#' @param x A fitted \code{ShrinkageTrees} object.
#' @param ... Currently unused.
#' @return A \code{\link[coda]{mcmc.list}} object.
#'   Each chain is an \code{\link[coda]{mcmc}} object whose columns include:
#'   \describe{
#'     \item{sigma}{Posterior draws of the residual standard deviation
#'       (continuous and survival outcomes only).}
#'   }
#' @details
#' Requires the suggested package \pkg{coda}.
#' For single-chain fits the returned object contains one chain.
#' @seealso \code{\link{summary.ShrinkageTrees}} which reports R-hat and ESS
#'   automatically when coda is available.
#' @examples
#' \donttest{
#' fit <- HorseTrees(y = rnorm(50), X_train = matrix(rnorm(250), 50, 5),
#'                   N_post = 200, N_burn = 100, n_chains = 2)
#' if (requireNamespace("coda", quietly = TRUE)) {
#'   mcmc_obj <- coda::as.mcmc.list(fit)
#'   coda::gelman.diag(mcmc_obj)
#'   coda::effectiveSize(mcmc_obj)
#' }
#' }
#' @exportS3Method coda::as.mcmc.list
as.mcmc.list.ShrinkageTrees <- function(x, ...) {

  if (!requireNamespace("coda", quietly = TRUE))
    stop("Package 'coda' is needed for as.mcmc.list(). ",
         "Install it with: install.packages('coda')", call. = FALSE)

  if (is.null(x$sigma) || isTRUE(x$preprocess$sigma_known))
    stop("as.mcmc.list() returns the posterior draws of sigma, but sigma was ",
         "fixed in this fit.", call. = FALSE)

  N_post   <- x$mcmc$N_post
  n_chains <- if (!is.null(x$mcmc$n_chains)) x$mcmc$n_chains else 1L

  # Build a matrix of parameters for each chain
  chain_list <- vector("list", n_chains)
  for (ch in seq_len(n_chains)) {
    idx <- ((ch - 1L) * N_post + 1L):(ch * N_post)
    params <- list()

    if (!is.null(x$sigma))
      params$sigma <- x$sigma[idx]

    mat <- do.call(cbind, params)
    if (!is.matrix(mat)) mat <- matrix(mat, ncol = 1, dimnames = list(NULL, names(params)))
    chain_list[[ch]] <- coda::mcmc(mat, start = 1, end = N_post, thin = 1)
  }

  coda::mcmc.list(chain_list)
}

# ── MCMC diagnostics helpers ─────────────────────────────────────────────────

# Compute Gelman-Rubin R-hat and bulk/tail ESS using coda, if available.
# Returns NULL when coda is not installed, sigma was fixed or a chain has one
# draw. The R-hat is NULL when only one chain was run.
.mcmc_diagnostics <- function(object) {
  if (!requireNamespace("coda", quietly = TRUE)) return(NULL)
  n_chains <- if (!is.null(object$mcmc$n_chains)) object$mcmc$n_chains else 1L
  if (is.null(object$sigma) || isTRUE(object$preprocess$sigma_known))
    return(NULL)
  # coda::effectiveSize() fits an autoregression, which fails on one draw
  if (object$mcmc$N_post < 2L) return(NULL)

  mcmc_obj <- as.mcmc.list.ShrinkageTrees(object)
  ess <- coda::effectiveSize(mcmc_obj)

  rhat <- if (n_chains >= 2L) {
    gr <- coda::gelman.diag(mcmc_obj, autoburnin = FALSE, multivariate = FALSE)
    gr$psrf[, "Point est."]
  }

  list(ess = ess, rhat = rhat)
}

# ── predict.CausalShrinkageForest ─────────────────────────────────────────────

#' Posterior predictive inference for a CausalShrinkageForest model
#'
#' Re-runs the MCMC sampler on new covariate data using the stored training
#' data and hyperparameters, returning posterior mean predictions and credible
#' interval bounds for three quantities: the \strong{prognostic function}
#' (control-forest prediction \eqn{\mu(X)}), the \strong{Conditional Average
#' Treatment Effect} (CATE, \eqn{\tau(X)}), and the \strong{total predicted
#' outcome} under treatment.
#'
#' @details
#' The causal forest decomposes the expected outcome as
#' \deqn{E[Y \mid X, W] = \mu(X) + b_W \, \tau(X),}
#' where \eqn{\mu(X)} is the prognostic function (control forest),
#' \eqn{\tau(X)} is the CATE (treatment forest), \eqn{W} is the treatment
#' indicator and \eqn{b_W} is its coding, with \eqn{b_1 - b_0 = 1}. The
#' expected outcome under treatment, returned as \code{total}, is therefore
#' \eqn{\mu(X) + b_1 \tau(X)}, and under control it is \code{total} minus
#' \code{cate}. The value of \eqn{b_1} is \eqn{1/2} for
#' \code{treatment_coding = "centered"}, 1 for \code{"binary"} and
#' \eqn{1 - \hat{e}(X)} for \code{"adaptive"}. For \code{"invariant"} it is
#' \eqn{b_1 / (b_1 - b_0)} in terms of the sampled \eqn{b_0} and \eqn{b_1}.
#' Only for \code{"binary"} is \eqn{\mu(X)} the expected outcome under control.
#'
#' All three components are on the scale of the outcome. \code{prognostic} and
#' \code{total} include the intercept; \code{cate} is the additive treatment
#' effect.
#'
#' For \strong{survival} outcomes this is the log-time scale, also when the model
#' was fitted with \code{timescale = "time"}. There, \eqn{\exp(\tau(X))} is the
#' factor by which treatment multiplies the survival time; a value greater than
#' 1 means treatment prolongs survival. To report on the time scale,
#' exponentiate the draws in \code{cate_samples} first and summarise them
#' afterwards: the exponential of a posterior mean is not the posterior mean of
#' the exponential.
#'
#' @param object A fitted \code{CausalShrinkageForest} model object.
#' @param newdata_control A matrix of new covariates for the control forest,
#'   with the same number of columns as \code{X_train_control} at fit time.
#' @param newdata_treat A matrix of new covariates for the treatment forest,
#'   with the same number of columns as \code{X_train_treat} at fit time.
#'   Must have the same number of rows as \code{newdata_control}.
#' @param level Credible interval width. Default \code{0.95}.
#' @param bayesian_bootstrap Logical; if \code{TRUE} (default), the ATE over
#'   \code{newdata} is computed by reweighting each iteration's CATE vector
#'   with Dirichlet(1, ..., 1) weights (population ATE, PATE). If \code{FALSE},
#'   equal \eqn{1/n} weights are used (mixed ATE, MATE).
#' @param propensity Optional numeric vector with the propensity scores of the
#'   new observations. Only used for models fitted with
#'   \code{treatment_coding = "adaptive"}, where \code{total} depends on it.
#' @param ... Currently unused.
#' @return A \code{CausalShrinkageForestPrediction} object with elements:
#'   \describe{
#'     \item{prognostic}{List with \code{mean}, \code{lower}, \code{upper}:
#'       posterior summaries of the prognostic function
#'       \eqn{\mu(X_{\text{new}})}.}
#'     \item{cate}{List with \code{mean}, \code{lower}, \code{upper}:
#'       posterior summaries of the CATE \eqn{\tau(X_{\text{new}})}.}
#'     \item{total}{List with \code{mean}, \code{lower}, \code{upper}:
#'       posterior summaries of the expected outcome under treatment.
#'       \code{NULL}, with a warning, for adaptive coding without
#'       \code{propensity}.}
#'     \item{ate}{List with \code{mean}, \code{lower}, \code{upper}: posterior
#'       summary of the average treatment effect over \code{newdata}.}
#'     \item{cate_samples}{\eqn{S \times n_{\text{new}}} matrix of posterior
#'       CATE draws on the scale reported in \code{cate}.}
#'     \item{bayesian_bootstrap}{Flag indicating whether the reported ATE CI
#'       used Dirichlet reweighting.}
#'     \item{n}{Number of test observations.}
#'     \item{level}{Credible level used.}
#'     \item{outcome_type}{Outcome type inherited from the fitted model.}
#'     \item{timescale}{Scale of the survival times the model was fitted to. It
#'       describes the input and does not affect the predictions.}
#'   }
#' @seealso \code{\link{CausalHorseForest}}, \code{\link{CausalShrinkageForest}},
#'   \code{\link{print.CausalShrinkageForestPrediction}},
#'   \code{\link{summary.CausalShrinkageForestPrediction}}
#' @export
predict.CausalShrinkageForest <- function(object, newdata_control, newdata_treat,
                                          level = 0.95,
                                          bayesian_bootstrap = TRUE,
                                          propensity = NULL, ...) {

  .check_level(level)
  if (!is.matrix(newdata_control)) newdata_control <- as.matrix(newdata_control)
  if (!is.matrix(newdata_treat))   newdata_treat   <- as.matrix(newdata_treat)
  .check_covariates(newdata_control, "newdata_control")
  .check_covariates(newdata_treat,   "newdata_treat")

  p_control <- object$data_info$p_control
  p_treat   <- object$data_info$p_treat

  if (ncol(newdata_control) != p_control)
    stop("newdata_control has ", ncol(newdata_control),
         " columns but the model expects ", p_control, ".")
  if (ncol(newdata_treat) != p_treat)
    stop("newdata_treat has ", ncol(newdata_treat),
         " columns but the model expects ", p_treat, ".")

  n_new <- nrow(newdata_control)
  if (nrow(newdata_treat) != n_new)
    stop("newdata_control and newdata_treat must have the same number of rows.")

  n_train  <- object$data_info$n_train
  pre      <- object$preprocess
  args     <- object$args
  survival <- object$outcome_type %in% c("right-censored", "interval-censored")

  # Standardised training response. Survival times are stored as log times.
  y      <- (as.numeric(object$data$y_train) - pre$y_mean) / pre$sigma_hat
  status <- object$data$status_train
  if (!survival) status <- rep(1L, n_train)

  # Format matrices for C++ (row-major: each observation is a contiguous block)
  X_train_control <- as.numeric(t(object$data$X_train_control))
  X_train_treat   <- as.numeric(t(object$data$X_train_treat))
  X_test_control  <- as.numeric(t(newdata_control))
  X_test_treat    <- as.numeric(t(newdata_treat))
  trt_train       <- as.integer(object$data$treatment_indicator_train)
  trt_test        <- as.integer(rep(1L, n_new))  # placeholder; not used in predictions

  # Treatment coding and propensity for C++
  tc <- if (!is.null(object$treatment_coding)) object$treatment_coding else "centered"
  prop_train_cpp <- if (!is.null(object$data$propensity_train)) {
    as.numeric(object$data$propensity_train)
  } else {
    numeric(n_train)
  }
  if (!is.null(propensity) && length(propensity) != n_new)
    stop("Length of 'propensity' must match the number of new observations.")
  if (tc == "adaptive" && is.null(propensity))
    warning("The model uses treatment_coding = 'adaptive'. Supply 'propensity' ",
            "for the new observations to get 'total'.", call. = FALSE)
  prop_test_cpp <- if (is.null(propensity)) rep(0.5, n_new) else
    as.numeric(propensity)

  alpha <- (1 - level) / 2

  # Reconstruct interval-censored boundaries if applicable
  if (object$outcome_type == "interval-censored") {
    left_std_c  <- (object$data$left_time_train  - pre$y_mean) / pre$sigma_hat
    right_std_c <- (object$data$right_time_train - pre$y_mean) / pre$sigma_hat
    ic_ind_c    <- object$data$ic_indicator_train
  } else {
    left_std_c  <- numeric(n_train)
    right_std_c <- y + 0
    ic_ind_c    <- numeric(n_train)
  }

  fit <- CausalHorseForest_cpp(
    nSEXP                              = n_train,
    p_treatSEXP                        = p_treat,
    p_controlSEXP                      = p_control,
    X_train_treatSEXP                  = X_train_treat,
    X_train_controlSEXP                = X_train_control,
    ySEXP                              = y,
    status_indicatorSEXP               = status,
    is_survivalSEXP                    = survival,
    observed_left_timeSEXP             = left_std_c,
    observed_right_timeSEXP            = right_std_c,
    interval_censoring_indicatorSEXP   = ic_ind_c,
    treatment_indicatorSEXP            = trt_train,
    n_testSEXP                         = n_new,
    X_test_controlSEXP                 = X_test_control,
    X_test_treatSEXP                   = X_test_treat,
    treatment_indicator_testSEXP       = trt_test,
    no_trees_treatSEXP                 = object$mcmc$number_of_trees_treat,
    power_treatSEXP                    = args$treat$power,
    base_treatSEXP                     = args$treat$base,
    p_grow_treatSEXP                   = args$p_grow,
    p_prune_treatSEXP                  = args$p_prune,
    omega_treatSEXP                    = args$treat$omega,
    prior_type_treatSEXP               = object$prior$treat$prior_type_cpp,
    param1_treatSEXP                   = args$treat$param1,
    param2_treatSEXP                   = args$treat$param2,
    reversible_treatSEXP               = args$treat$reversible,
    dirichlet_bool_treatSEXP           = isTRUE(object$prior$treat$dirichlet),
    a_dirichlet_treatSEXP              = args$treat$a_dirichlet,
    b_dirichlet_treatSEXP              = args$treat$b_dirichlet,
    rho_dirichlet_treatSEXP            = args$treat$rho_dirichlet,
    no_trees_controlSEXP               = object$mcmc$number_of_trees_control,
    power_controlSEXP                  = args$control$power,
    base_controlSEXP                   = args$control$base,
    p_grow_controlSEXP                 = args$p_grow,
    p_prune_controlSEXP                = args$p_prune,
    omega_controlSEXP                  = args$control$omega,
    prior_type_controlSEXP             = object$prior$control$prior_type_cpp,
    param1_controlSEXP                 = args$control$param1,
    param2_controlSEXP                 = args$control$param2,
    reversible_controlSEXP             = args$control$reversible,
    dirichlet_bool_controlSEXP         = isTRUE(object$prior$control$dirichlet),
    a_dirichlet_controlSEXP            = args$control$a_dirichlet,
    b_dirichlet_controlSEXP            = args$control$b_dirichlet,
    rho_dirichlet_controlSEXP          = args$control$rho_dirichlet,
    sigma_knownSEXP                    = pre$sigma_known,
    sigmaSEXP                          = 1,   # sigma_hat on the standardized scale
    lambdaSEXP                         = args$lambda,
    nuSEXP                             = args$nu,
    N_postSEXP                         = object$mcmc$N_post,
    N_burnSEXP                         = object$mcmc$N_burn,
    delayed_proposalSEXP               = args$delayed_proposal,
    store_posterior_sample_controlSEXP = TRUE,
    store_posterior_sample_treatSEXP   = TRUE,
    verboseSEXP                        = FALSE,
    treatment_codingSEXP               = tc,
    propensity_trainSEXP               = prop_train_cpp,
    propensity_testSEXP                = prop_test_cpp
  )

  control_std <- fit$test_predictions_sample_control  # N_post x n_new
  treat_std   <- fit$test_predictions_sample_treat    # N_post x n_new

  # C++ does not return draws of the total. Under treatment it is
  # mu + b_1 * tau. One value of b_1 per draw (invariant) or per new
  # observation (adaptive); invariant effects are stored as (b_1 - b_0) * tau.
  b_treated <- switch(
    tc,
    centered  = 0.5,
    binary    = 1,
    invariant = fit$b1 / (fit$b1 - fit$b0),
    adaptive  = if (!is.null(propensity))
      rep(1 - as.numeric(propensity), each = nrow(treat_std))
  )
  total_std <- if (!is.null(b_treated)) control_std + b_treated * treat_std

  sigma_hat <- pre$sigma_hat
  y_mean    <- pre$y_mean

  # De-standardise. Survival predictions stay on the log-time scale.
  prognostic_sample <- control_std * sigma_hat + y_mean
  cate_sample       <- treat_std   * sigma_hat               # no intercept shift
  total_sample      <- if (!is.null(total_std)) total_std * sigma_hat + y_mean

  ci <- function(mat) list(
    mean  = colMeans(mat),
    lower = apply(mat, 2, quantile, alpha),
    upper = apply(mat, 2, quantile, 1 - alpha)
  )

  # Posterior ATE draws over newdata
  ate_draws   <- .ate_samples(cate_sample,
                              bayesian_bootstrap = bayesian_bootstrap)
  ate_summary <- list(
    mean  = mean(ate_draws),
    lower = unname(quantile(ate_draws, alpha)),
    upper = unname(quantile(ate_draws, 1 - alpha))
  )

  out <- list(
    prognostic         = ci(prognostic_sample),
    cate               = ci(cate_sample),
    total              = if (!is.null(total_sample)) ci(total_sample),
    ate                = ate_summary,
    cate_samples       = cate_sample,
    bayesian_bootstrap = bayesian_bootstrap,
    n                  = n_new,
    level              = level,
    outcome_type       = object$outcome_type,
    timescale          = object$timescale
  )
  class(out) <- "CausalShrinkageForestPrediction"
  out
}

# ── print / summary for CausalShrinkageForestPrediction ───────────────────────

#' Print a CausalShrinkageForestPrediction object
#'
#' Displays a formatted table of posterior mean predictions and credible
#' interval bounds for the first \code{n_head} observations, with separate
#' sections for the prognostic function \eqn{\mu(X)}, the CATE \eqn{\tau(X)},
#' and the expected outcome under treatment.
#'
#' @param x A \code{CausalShrinkageForestPrediction} object.
#' @param n_head Number of observations to display per section. Default \code{6}.
#' @param digits Number of decimal places. Default \code{3}.
#' @param ... Currently unused.
#' @return Invisibly returns \code{x}.
#' @seealso \code{\link{predict.CausalShrinkageForest}},
#'   \code{\link{summary.CausalShrinkageForestPrediction}}
#' @export
print.CausalShrinkageForestPrediction <- function(x, n_head = 6, digits = 3, ...) {

  ci_pct <- paste0(round(x$level * 100), "%")

  cat("\n")
  cat("CausalShrinkageForest predictions\n")
  cat("----------------------------------\n")
  lbl <- function(s) sprintf("%-22s", s)
  cat(lbl("Observations:"),      x$n,            "\n", sep = "")
  cat(lbl("Credible interval:"), ci_pct,         "\n", sep = "")
  cat(lbl("Outcome type:"),      .outcome_label(x$outcome_type), "\n", sep = "")

  if (!is.null(x$ate)) {
    ate_label <- if (isTRUE(x$bayesian_bootstrap)) "PATE" else "MATE"
    ci_suffix <- if (isTRUE(x$bayesian_bootstrap))
      " (Bayesian bootstrap)"
    else
      ""
    cat("\n", ate_label, ": ", round(x$ate$mean, digits),
        "  ", ci_pct, " CI", ci_suffix,
        ": [", round(x$ate$lower, digits), ", ",
               round(x$ate$upper, digits), "]\n", sep = "")
  }

  n_show <- min(n_head, x$n)
  hdr    <- sprintf("  %5s  %8s  %8s  %8s\n", "", "mean", "lower", "upper")
  sep    <- sprintf("  %5s  %8s  %8s  %8s\n", "",
                    strrep("-", 8), strrep("-", 8), strrep("-", 8))
  row_fn <- function(i, lst)
    sprintf("  [%3d]  %8.*f  %8.*f  %8.*f\n",
            i, digits, lst$mean[i], digits, lst$lower[i], digits, lst$upper[i])

  print_block <- function(lst, label) {
    if (is.null(lst)) return(invisible(NULL))
    cat("\n", label, ":\n", sep = "")
    cat(hdr); cat(sep)
    for (i in seq_len(n_show)) cat(row_fn(i, lst))
    if (x$n > n_head) cat("  ... (", x$n - n_head, " more)\n", sep = "")
  }

  print_block(x$prognostic, "Prognostic (mu)")
  print_block(x$cate,       "CATE (tau)")
  print_block(x$total,      "Total (outcome under treatment)")

  cat("\n")
  invisible(x)
}

#' Summarise a CausalShrinkageForestPrediction object
#'
#' Returns distributional summaries (min, Q1, median, max) of the posterior
#' mean predictions and credible interval bounds across all test observations,
#' separately for the prognostic function, CATE, and total outcome.
#'
#' @param object A \code{CausalShrinkageForestPrediction} object.
#' @param ... Currently unused.
#' @return A \code{summary.CausalShrinkageForestPrediction} object.
#' @seealso \code{\link{predict.CausalShrinkageForest}},
#'   \code{\link{print.summary.CausalShrinkageForestPrediction}}
#' @export
summary.CausalShrinkageForestPrediction <- function(object, ...) {
  summ_pred <- function(lst) if (!is.null(lst)) list(
    mean  = quantile(lst$mean,  c(0, 0.25, 0.5, 1)),
    lower = quantile(lst$lower, c(0, 0.25, 0.5, 1)),
    upper = quantile(lst$upper, c(0, 0.25, 0.5, 1))
  )
  out <- list(
    n            = object$n,
    level        = object$level,
    outcome_type = object$outcome_type,
    timescale    = object$timescale,
    prognostic   = summ_pred(object$prognostic),
    cate         = summ_pred(object$cate),
    total        = summ_pred(object$total)
  )
  class(out) <- "summary.CausalShrinkageForestPrediction"
  out
}

#' Print a CausalShrinkageForestPrediction summary
#'
#' Displays distributional summaries (min, Q1, median, max) of the posterior
#' mean predictions and credible interval bounds, separately for the prognostic
#' function, CATE, and total outcome.
#'
#' @param x A \code{summary.CausalShrinkageForestPrediction} object.
#' @param digits Number of decimal places. Default \code{3}.
#' @param ... Currently unused.
#' @return Invisibly returns \code{x}.
#' @seealso \code{\link{summary.CausalShrinkageForestPrediction}}
#' @export
print.summary.CausalShrinkageForestPrediction <- function(x, digits = 3, ...) {

  ci_pct <- paste0(round(x$level * 100), "%")

  cat("\n")
  cat("CausalShrinkageForest prediction summary\n")
  cat("-----------------------------------------\n")
  lbl <- function(s) sprintf("%-22s", s)
  cat(lbl("Observations:"),      x$n,    "\n", sep = "")
  cat(lbl("Credible interval:"), ci_pct, "\n", sep = "")
  cat(lbl("Outcome type:"), .outcome_label(x$outcome_type), "\n", sep = "")

  hdr <- sprintf("  %-8s  %8s  %8s  %8s\n", "", "mean", "lower", "upper")
  sep <- sprintf("  %-8s  %8s  %8s  %8s\n", "",
                 strrep("-", 8), strrep("-", 8), strrep("-", 8))

  print_block <- function(lst, label) {
    if (is.null(lst)) return(invisible(NULL))
    cat("\n", label, ":\n", sep = "")
    cat(hdr); cat(sep)
    nms <- c("Min.", "Q1", "Median", "Max.")
    for (i in seq_along(nms))
      cat(sprintf("  %-8s  %8.*f  %8.*f  %8.*f\n",
                  nms[i], digits, lst$mean[i],
                  digits, lst$lower[i], digits, lst$upper[i]))
  }

  print_block(x$prognostic, "Prognostic (mu)")
  print_block(x$cate,       "CATE (tau)")
  print_block(x$total,      "Total (outcome under treatment)")

  cat("\n")
  invisible(x)
}
