###############################################################################
# Worked example from the ShrinkageTrees R Journal paper, Sections 2 and 4.
#
# The analysis chunks of revisions/revision_v2/paper/ShrinkageTrees.Rmd,
# extracted verbatim and in the order the manuscript runs them, so the numbers
# here are the numbers reported there.
#
# One deviation: the two tables are rendered with knitr::kable() in the
# manuscript and printed as plain data frames here. The quantities are the
# same; only the formatting differs.
#
# Requires ShrinkageTrees >= 2.2.0, with the `ovarian` data of that version.
###############################################################################

library(ShrinkageTrees)
library(survival)
library(ggplot2)

stopifnot(utils::packageVersion("ShrinkageTrees") >= "2.2.0")

# ---- Data and design matrix ----------------------------------------------------

library(ShrinkageTrees)
data("ovarian")
data("ovarian_truth")
time   <- ovarian$OS_time / 30.44  # days to months
status <- ovarian$OS_event
X      <- as.matrix(ovarian[, setdiff(names(ovarian),
                                      c("OS_time", "OS_event"))])
fit    <- HorseTrees(y = time, status = status, X_train = X,
                     outcome_type = "right-censored", number_of_trees = 200,
                     verbose = FALSE)

treatment <- ovarian$treatment

# ---- Train / test split --------------------------------------------------------

set.seed(42)
test_idx  <- sample(seq_len(nrow(X)), size = round(0.3 * nrow(X)))
train_idx <- setdiff(seq_len(nrow(X)), test_idx)

# ---- Section 2  Standard BART baseline -----------------------------------------

fit_bart <- SurvivalBART(
  time            = time[train_idx],
  status          = status[train_idx],
  X_train         = X[train_idx, ],
  X_test          = X[test_idx, ],
  timescale       = "time",
  number_of_trees = 200,
  N_post          = 10000,
  N_burn          = 10000,
  n_chains        = 4,
  verbose         = FALSE
)

print(fit_bart)

library(survival)
c_bart_in <- concordance(Surv(time[train_idx], status[train_idx]) ~
                           fit_bart$train_predictions)$concordance

plot(fit_bart, type = "survival", km = TRUE)

# ---- Section 4.1  Horseshoe Forest ---------------------------------------------

fit_horse <- HorseTrees(
  y               = time[train_idx],
  status          = status[train_idx],
  X_train         = X[train_idx, ],
  X_test          = X[test_idx, ],
  outcome_type    = "right-censored",
  timescale       = "time",
  number_of_trees = 200,
  N_post          = 10000,
  N_burn          = 10000,
  n_chains        = 4,
  verbose         = FALSE
)

# ---- Section 4.1  Prediction metrics (Table 1) ---------------------------------

cidx <- function(p, i) concordance(Surv(time[i], status[i]) ~ p)$concordance
rmse <- function(a, b) sqrt(mean((a - b)^2))
covg <- function(s, b) {
  ci <- apply(s, 2, quantile, c(0.025, 0.975))
  mean(b >= ci[1, ] & b <= ci[2, ])
}
widt <- function(s) {
  ci <- apply(s, 2, quantile, c(0.025, 0.975))
  mean(ci[2, ] - ci[1, ])
}

f_true  <- ovarian_truth$f
train   <- list(`SurvivalBART()` = fit_bart$train_predictions,
                `HorseTrees()`   = fit_horse$train_predictions)
test    <- list(`SurvivalBART()` = fit_bart$test_predictions,
                `HorseTrees()`   = fit_horse$test_predictions)
train_s <- list(`SurvivalBART()` = fit_bart$train_predictions_sample,
                `HorseTrees()`   = fit_horse$train_predictions_sample)
test_s  <- list(`SurvivalBART()` = fit_bart$test_predictions_sample,
                `HorseTrees()`   = fit_horse$test_predictions_sample)

mt <- data.frame(
  Model = names(train),
  ci_in  = vapply(train, cidx, 0, i = train_idx),
  ci_out = vapply(test,  cidx, 0, i = test_idx),
  rm_in  = vapply(train, rmse, 0, b = f_true[train_idx]),
  rm_out = vapply(test,  rmse, 0, b = f_true[test_idx]),
  cv_in  = vapply(train_s, covg, 0, b = f_true[train_idx]),
  cv_out = vapply(test_s,  covg, 0, b = f_true[test_idx]),
  wd_in  = vapply(train_s, widt, 0),
  wd_out = vapply(test_s,  widt, 0),
  row.names = NULL
)

# Reference rows: a log-normal AFT model without covariates, which predicts
# the same value for every patient, and the true regression function
aft0 <- survreg(Surv(time[train_idx], status[train_idx]) ~ 1,
                dist = "lognormal")
const <- unname(coef(aft0))
mt <- rbind(mt, data.frame(
  Model = "Intercept-only AFT",
  ci_in = 0.5, ci_out = 0.5,
  rm_in  = rmse(const, f_true[train_idx]),
  rm_out = rmse(const, f_true[test_idx]),
  cv_in = NA, cv_out = NA, wd_in = NA, wd_out = NA
), data.frame(
  Model = "True f",
  ci_in  = cidx(f_true[train_idx], train_idx),
  ci_out = cidx(f_true[test_idx],  test_idx),
  rm_in = NA, rm_out = NA, cv_in = NA, cv_out = NA, wd_in = NA, wd_out = NA
))

mt

plot(fit_horse, type = "trace")
plot(fit_horse, type = "density")

# ---- Section 4.1  Posterior survival curve -------------------------------------

idx  <- sample(test_idx, 1)
pred <- predict(fit_horse, newdata = X[idx, , drop = FALSE])

plot(pred, type = "survival", obs = 1)

# ---- Section 4.2  Propensity scores --------------------------------------------

X_cov <- X[, setdiff(colnames(X), "treatment")]
ps_fit <- HorseTrees(
  y               = treatment,
  X_train         = X_cov,
  outcome_type    = "binary",
  number_of_trees = 200,
  N_post          = 10000,
  N_burn          = 10000,
  verbose         = FALSE
)
propensity <- ps_fit$train_predictions
X_control  <- cbind(propensity = propensity, X_cov)

# Estimated against true propensity scores
ps_est   <- ps_fit$train_probabilities
ps_true  <- ovarian_truth$propensity
ps_range <- sprintf("%.2f", range(ps_est))
ps_truth <- sprintf("%.2f", range(ps_true))
ps_cor   <- sprintf("%.2f", cor(ps_est, ps_true, method = "spearman"))
c(estimated = ps_range, true = ps_truth, rank_correlation = ps_cor)

# ---- Section 4.2  Covariates of the treatment forest ---------------------------

is_gene <- grepl("^ENSG", colnames(X_cov))
top     <- rank(-apply(X_cov[, is_gene], 2, var)) <= 50
X_treat <- cbind(X_cov[, !is_gene], X_cov[, is_gene][, top])

# ---- Section 4.2  Causal forest ------------------------------------------------

fit_causal <- CausalHorseForest(
  y                         = time,
  status                    = status,
  X_train_control           = X_control,
  X_train_treat             = X_treat,
  treatment_indicator_train = treatment,
  outcome_type              = "right-censored",
  timescale                 = "time",
  number_of_trees           = 200,
  N_post                    = 10000,
  N_burn                    = 10000,
  store_posterior_sample    = TRUE,
  n_chains                  = 4,
  verbose                   = FALSE
)
causal_summary <- summary(fit_causal)
print(causal_summary)

plot(fit_causal, type = "ate")
plot(fit_causal, type = "cate")

# ---- Section 4.2  Treatment effect against the truth (Table 2) -----------------

te   <- causal_summary$treatment_effect
cate <- fit_causal$train_predictions_treat
ci   <- apply(fit_causal$train_predictions_sample_treat, 2, quantile,
              c(0.025, 0.975))
tau_true <- ovarian_truth$tau

ate_true   <- mean(tau_true)
ate_cov    <- ate_true >= te$ate_lower && ate_true <= te$ate_upper
cate_rmse  <- sqrt(mean((cate - tau_true)^2))
cate_cov   <- mean(tau_true >= ci[1, ] & tau_true <= ci[2, ])
cate_width <- mean(ci[2, ] - ci[1, ])
# Reference: the estimated ATE as the effect of every patient
const_rmse <- sqrt(mean((mean(cate) - tau_true)^2))
cate_rank  <- cor(cate, tau_true, method = "spearman")

c(ATE = te$ate, lower = te$ate_lower, upper = te$ate_upper,
  true_ATE = ate_true, covered = ate_cov, rank_correlation = cate_rank)

data.frame(Model    = c("CausalHorseForest()", "Estimated ATE for every patient"),
           RMSE     = round(c(cate_rmse, const_rmse), 3),
           coverage = round(c(cate_cov, NA), 3),
           width    = round(c(cate_width, NA), 3))

# ---- Section 4.3  Posterior projection -----------------------------------------

# Project the CATE surface onto an additive model with selected covariates
modifiers <- c("age", "ENSG00000130600.19")
proj_tau  <- posterior_projection(fit_causal, target = "treatment",
                                  family = "additive",
                                  covariates = modifiers)
proj_tau                            # coefficient table, summary R^2

# The same projection of the true treatment effects, added as a dashed line
proj_true <- posterior_projection(t(ovarian_truth$tau), X = X_cov,
                                  family = "additive",
                                  covariates = modifiers)
plot(proj_tau, type = "effects") +
  ggplot2::geom_line(data = plot(proj_true, type = "effects")$data,
                     linetype = "dashed")
