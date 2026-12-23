################################################################################
# Semi-synthesise the ovarian dataset
#
# Rebuilds the shipped `ovarian` and `ovarian_truth`. The covariates are kept;
# the treatment, the survival times and the censoring are simulated from a known
# process, so that the true treatment effect is available.
#
# Run from the package root:
#   Rscript examples/semi-synthesise-ovarian.R           # diagnostics only
#   Rscript examples/semi-synthesise-ovarian.R --save    # overwrite data/*.rda
#
# The script reads the covariates from data/ovarian.rda. It uses only the
# covariates, so running it on its own output gives the same data.
#
# THE COVARIATES
#   Age, FIGO stage, tumor grade and the expression of 997 genes are real TCGA-OV
#   measurements. Year of diagnosis is NOT real: an earlier version of this script
#   simulated it, and the values are kept. That code was
#     round(2003 + runif(n, -10, 10) + 0.05 * (age - median(age)) + rnorm(n))
#   cut off at 1992 and 2013.
#
# THE DESIGN (version 2.2.0)
#   log T = mu(x) + A * tau(x) + sigma * W, W standard normal, T in months,
#   sigma = 0.50. age and year are standardised; step(x) is 0.5 above the
#   median of x and -0.5 otherwise.
#     propensity  plogis(-0.2 + 1.0 * year - 0.6 * age)
#     mu          3.8 + 0.22 * year - 0.15 * age + 0.50 * step(g1) - 0.35 * step(g2)
#     tau         -0.8 * step(g3), shifted so that its mean is -0.30
#     censoring   exponential, independent of everything else, 38% expected
#   Age and year of diagnosis are confounders; neither modifies the effect.
#
# Do not change the design, the order of the random draws or the seed: the paper
# uses exactly this dataset. The genes were chosen as in
# revisions/revision_v2/scripts/data-example/simulate-ovarian.R; that choice
# draws no random numbers, so naming the genes here gives the same data.
#
# The script fits no models. The worked analysis is in
# simulations/r-journal-paper/ovarian_analysis.R.
################################################################################

library(survival)

if (!file.exists("data/ovarian.rda"))
  stop("data/ovarian.rda not found. Run this script from the package root.")
source_data <- new.env()
load("data/ovarian.rda", envir = source_data)
covariates <- source_data$ovarian

# Genes in mu (g1, g2) and the effect modifier (g3)
g1 <- "ENSG00000270372.1"
g2 <- "ENSG00000211896.7"
g3 <- "ENSG00000130600.19"
stopifnot(c(g1, g2, g3) %in% names(covariates))

# ── 1. Simulate ───────────────────────────────────────────────────────────────
set.seed(2026, "Mersenne-Twister", "Inversion", "Rejection")
n     <- nrow(covariates)
sigma <- 0.50

z     <- function(x) as.numeric(scale(x))
step  <- function(x) ifelse(x > median(x), 0.5, -0.5)   # a difference of 1
age   <- z(covariates$age)
year  <- z(covariates$year_of_diagnosis)
genes <- as.matrix(covariates[, grep("^ENSG", names(covariates))])

# Treatment: confounded by year of diagnosis and age
propensity <- plogis(-0.2 + 1.0 * year - 0.6 * age)
treatment  <- rbinom(n, 1, propensity)

# Prognostic part: two clinical covariates and two genes
mu <- 3.8 + 0.22 * year - 0.15 * age +
  0.50 * step(genes[, g1]) - 0.35 * step(genes[, g2])

# Treatment effect: a step of 0.8 at the median of g3
effect <- -0.8 * step(genes[, g3])
tau    <- -0.30 + effect - mean(effect)

f     <- mu + treatment * tau
log_t <- f + sigma * rnorm(n)

# Non-informative exponential censoring, 38% in expectation
rate <- uniroot(function(r) mean(1 - exp(-r * exp(log_t))) - 0.38,
                c(1e-7, 1), tol = 1e-10)$root
censoring <- rexp(n, rate)

# ── 2. Assemble ───────────────────────────────────────────────────────────────
# Only these three columns change. OS_time is in days, as in the original data.
ovarian_synth <- covariates
ovarian_synth$treatment <- treatment
ovarian_synth$OS_event  <- as.integer(log_t <= log(censoring))
ovarian_synth$OS_time   <- pmax(1, round(pmin(exp(log_t), censoring) * 30.44))

ovarian_truth_synth <- data.frame(
  mu = mu, tau = tau, f = f, propensity = propensity,
  log_time = log_t, time = exp(log_t), censoring_time = censoring
)
attr(ovarian_truth_synth, "sigma")       <- sigma
attr(ovarian_truth_synth, "active_prog") <- c("year_of_diagnosis", "age", g1, g2)
attr(ovarian_truth_synth, "active_tau")  <- g3

# The non-gene columns must be exactly these seven
non_gene <- setdiff(names(ovarian_synth),
                    grep("^ENSG", names(ovarian_synth), value = TRUE))
stopifnot(
  identical(non_gene, c("OS_time", "OS_event", "treatment", "age",
                        "figo_stage", "tumor_grade", "year_of_diagnosis")),
  nrow(ovarian_truth_synth) == nrow(ovarian_synth),
  isTRUE(all.equal(ovarian_truth_synth$f,
                   ovarian_truth_synth$mu + ovarian_synth$treatment * ovarian_truth_synth$tau)),
  identical(ovarian_synth$OS_event,
            as.integer(ovarian_truth_synth$time <= ovarian_truth_synth$censoring_time))
)

# ── 3. Diagnostics ────────────────────────────────────────────────────────────
cat("=== Simulated ovarian data ===\n")
cat(sprintf("ovarian %d x %d, ovarian_truth %d x %d (%d genes)\n",
            nrow(ovarian_synth), ncol(ovarian_synth),
            nrow(ovarian_truth_synth), ncol(ovarian_truth_synth), ncol(genes)))
cat(sprintf("Carboplatin (1) / cisplatin (0): %d / %d\n",
            sum(treatment == 1), sum(treatment == 0)))
cat(sprintf("Events: %d (%.0f%%)\n", sum(ovarian_synth$OS_event),
            100 * mean(ovarian_synth$OS_event)))
cat(sprintf("sum(OS_time) = %.0f, median = %.0f days\n",
            sum(ovarian_synth$OS_time), median(ovarian_synth$OS_time)))
cat(sprintf("True ATE: %.2f; tau is %.3f for %d patients and %.3f for %d\n",
            mean(tau), min(tau), sum(tau == min(tau)), max(tau), sum(tau == max(tau))))
cat(sprintf("True propensities: %.2f to %.2f\n", min(propensity), max(propensity)))
# var(f) / (var(f) + sigma^2): the share of the variance of log T that f explains
cat(sprintf("Share of the variance of log T explained by f: %.0f%%\n",
            100 * var(f) / (var(f) + sigma^2)))

# Expected for seed 2026. A difference means that the random numbers changed.
stopifnot(dim(ovarian_synth) == c(357L, 1004L),
          sum(treatment) == 160L,
          sum(ovarian_synth$OS_event) == 225L,
          sum(ovarian_synth$OS_time) == 389631)

time_months <- ovarian_synth$OS_time / 30.44

# With Rscript the plots go to a temporary file, not to Rplots.pdf in the
# package root
if (!interactive()) {
  plot_file <- file.path(tempdir(), "ovarian-diagnostics.pdf")
  pdf(plot_file, width = 10, height = 8)
}
par(mfrow = c(2, 2))

# Kaplan-Meier curves; the first group (blue) is treatment 0
km <- survfit(Surv(time_months, ovarian_synth$OS_event) ~ treatment)
plot(km, col = c("blue", "red"), lwd = 2, xlab = "Time (months)",
     ylab = "Survival probability", main = "Kaplan-Meier by treatment")
legend("topright", c("Cisplatin (0)", "Carboplatin (1)"),
       col = c("blue", "red"), lwd = 2)

# Confounding: year of diagnosis by treatment
boxplot(covariates$year_of_diagnosis ~ treatment, col = c("lightblue", "pink"),
        names = c("Cisplatin (0)", "Carboplatin (1)"), ylab = "Year of diagnosis",
        main = "Year of diagnosis by treatment")

# The true propensity against year, coloured by age
plot(covariates$year_of_diagnosis, propensity, pch = 16, cex = 0.6,
     col = hcl.colors(10)[cut(covariates$age, 10)], xlab = "Year of diagnosis",
     ylab = "True propensity", main = "Propensity (colour: age)")

# The effect modifier
plot(genes[, g3], tau, pch = 16, cex = 0.6, col = adjustcolor("steelblue", 0.6),
     xlab = paste(g3, "(log2 TPM + 1)"), ylab = expression(tau(x)),
     main = "True treatment effect against g3")
abline(h = mean(tau), lty = 2)

par(mfrow = c(1, 1))
if (!interactive()) {
  invisible(dev.off())
  cat("\nPlots:", plot_file, "\n")
}

# ── 4. Compare with the reference copy ──────────────────────────────────────────
# The reference copy is not part of the package. Skipped if it is not there.
reference_file <- "revisions/revision_v2/scripts/data-example/results/final-data-seed-2026.rds"
same_as_reference <- function(x, x_truth) {
  ref <- readRDS(reference_file)
  ok  <- c(ovarian       = isTRUE(all.equal(x, ref$ovarian)),
           ovarian_truth = isTRUE(all.equal(x_truth, ref$ovarian_truth)))
  if (!all(ok)) {
    print(all.equal(x, ref$ovarian))
    print(all.equal(x_truth, ref$ovarian_truth))
  }
  all(ok)
}
has_reference <- file.exists(reference_file)
if (has_reference) {
  if (!same_as_reference(ovarian_synth, ovarian_truth_synth))
    stop("The data differ from the reference copy. Nothing was saved.")
  cat("\nSame as the reference copy.\n")
}

# ── 5. Save ───────────────────────────────────────────────────────────────────
# Guarded, because this overwrites the datasets shipped with the package. From an
# interactive session: save_data <- TRUE; source("examples/semi-synthesise-ovarian.R")
if (!exists("save_data"))
  save_data <- "--save" %in% commandArgs(trailingOnly = TRUE)

if (save_data) {
  ovarian       <- ovarian_synth
  ovarian_truth <- ovarian_truth_synth
  save(ovarian,       file = "data/ovarian.rda",       compress = "xz")
  save(ovarian_truth, file = "data/ovarian_truth.rda", compress = "xz")

  # Read the files back
  saved <- new.env()
  load("data/ovarian.rda", envir = saved)
  load("data/ovarian_truth.rda", envir = saved)
  stopifnot(identical(saved$ovarian, ovarian_synth),
            identical(saved$ovarian_truth, ovarian_truth_synth))
  if (has_reference && !same_as_reference(saved$ovarian, saved$ovarian_truth))
    stop("The saved data differ from the reference copy.")

  cat("\nSaved data/ovarian.rda and data/ovarian_truth.rda.\n")
  cat("Next: devtools::document(); devtools::install(); restart R.\n")
} else {
  cat("\nNothing saved. Run again with --save to overwrite data/*.rda.\n")
}
