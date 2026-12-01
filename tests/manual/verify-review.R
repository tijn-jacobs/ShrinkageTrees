# Checks for the open items from the 2.1.1 documentation review.
# Run from the repo root:
#   sink("tests/manual/verify-review-output.txt", split = TRUE)
#   source("tests/manual/verify-review.R")
#   sink()
# Then send back tests/manual/verify-review-output.txt.

devtools::load_all(quiet = TRUE)
t_start <- Sys.time()


# 1. Binary outcomes: reported probabilities vs the latent offset ----------
# The sampler truncates at -qnorm(mean(y)), so P(y = 1) = pnorm(f + offset).
# If the bug is real, the reported mean is pulled towards 0.5.
cat("\n== 1. Binary probabilities ==\n")
set.seed(1)
n <- 400
X <- matrix(runif(n * 3), ncol = 3)
p_true <- pnorm(-1.2 + X[, 1])
y_bin <- rbinom(n, 1, p_true)
fit_bin <- HorseTrees(y = y_bin, X_train = X, outcome_type = "binary",
                      number_of_trees = 50, N_post = 500, N_burn = 500,
                      verbose = FALSE)
offset <- qnorm(mean(y_bin))
cat("mean(y)                          :", round(mean(y_bin), 3), "\n")
cat("mean true probability            :", round(mean(p_true), 3), "\n")
cat("mean reported train_probabilities:",
    round(mean(fit_bin$train_probabilities), 3), "\n")
cat("mean pnorm(f + offset)           :",
    round(mean(pnorm(fit_bin$train_predictions + offset)), 3), "\n")
cat("RMSE vs truth, reported / offset :",
    round(sqrt(mean((fit_bin$train_probabilities - p_true)^2)), 3), "/",
    round(sqrt(mean((pnorm(fit_bin$train_predictions + offset) - p_true)^2)), 3),
    "\n")


# 2. SurvivalBCF: does the treatment prior depend on the time unit? --------
# Same data in months and in days. Time ratios are unit-free, so both fits
# should give the same effect (true log time ratio = 0.5).
cat("\n== 2. SurvivalBCF time units ==\n")
set.seed(2)
n <- 300
X <- matrix(runif(n * 3), ncol = 3)
z <- rbinom(n, 1, 0.5)
log_t <- 1 + X[, 1] + 0.5 * z + rnorm(n, sd = 0.5)
log_c <- 2.5 + rnorm(n, sd = 0.5)
time_months <- exp(pmin(log_t, log_c))
status <- as.integer(log_t <= log_c)
cat("censoring rate:", round(1 - mean(status), 2), "\n")

for (unit in c("months", "days")) {
  scale <- if (unit == "months") 1 else 30.44
  set.seed(3)
  fit_sbcf <- SurvivalBCF(time = time_months * scale, status = status,
                          X_train = X, treatment = z,
                          N_post = 500, N_burn = 500, verbose = FALSE)
  cat(sprintf("%-6s  local_hp_treat = %.5f   mean log time ratio = %.3f\n",
              unit, fit_sbcf$args$treat$param1,
              mean(log(fit_sbcf$train_predictions_treat))))
}


# 3. Supplied sigma and the scale of fit$sigma ------------------------------
# Noise SD is 2. If a supplied sigma acts as sigma^2, the sigma = 2 fit
# shrinks harder and fits the truth worse than the sigma = NULL fit.
cat("\n== 3. Supplied sigma / scale of fit$sigma ==\n")
set.seed(4)
n <- 300
X <- matrix(runif(n * 3), ncol = 3)
f_true <- 4 * X[, 1]
y <- f_true + rnorm(n, sd = 2)
fit_est <- HorseTrees(y = y, X_train = X, number_of_trees = 50,
                      N_post = 500, N_burn = 500, verbose = FALSE)
fit_known <- HorseTrees(y = y, X_train = X, number_of_trees = 50, sigma = 2,
                        N_post = 500, N_burn = 500, verbose = FALSE)
cat("sigma_hat (estimated fit)        :",
    round(fit_est$preprocess$sigma_hat, 3), "\n")
cat("mean fit$sigma (estimated fit)   :", round(mean(fit_est$sigma), 3),
    " (truth 2)\n")
cat("  ... times sigma_hat            :",
    round(mean(fit_est$sigma) * fit_est$preprocess$sigma_hat, 3), "\n")
cat("RMSE of f, sigma = NULL / 2      :",
    round(sqrt(mean((fit_est$train_predictions - f_true)^2)), 3), "/",
    round(sqrt(mean((fit_known$train_predictions - f_true)^2)), 3), "\n")
cat("length(fit_known$sigma)          :", length(fit_known$sigma), "\n")

cat("\nprint() of the estimated fit (check the sigma line):\n")
print(fit_est)

cat("\nsummary() of the known-sigma fit:\n")
res <- try(summary(fit_known), silent = TRUE)
if (inherits(res, "try-error")) {
  cat("summary() FAILED:", conditionMessage(attr(res, "condition")), "\n")
} else {
  cat("summary() ran without error\n")
}


# 4. Vignette ---------------------------------------------------------------
cat("\n== 4. Vignette render ==\n")
out_dir <- file.path(tempdir(), "vignette-check")
res <- try(rmarkdown::render("vignettes/ShrinkageTrees.Rmd",
                             output_dir = out_dir, quiet = TRUE),
           silent = TRUE)
if (inherits(res, "try-error")) {
  cat("Vignette FAILED:", conditionMessage(attr(res, "condition")), "\n")
} else {
  cat("Vignette rendered:", res, "\n")
}

cat("\nTotal time:", format(round(Sys.time() - t_start, 1)), "\n")
