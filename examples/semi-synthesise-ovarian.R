################################################################################
# Semi-synthesise the ovarian dataset
#
# Rebuilds `ovarian` and `ovarian_truth`. The covariates are kept; the
# treatment, the survival times and the censoring are simulated, so that the
# true treatment effect is known.
#
# Run from the package root:
#   Rscript examples/semi-synthesise-ovarian.R           # check only
#   Rscript examples/semi-synthesise-ovarian.R --save    # overwrite data/*.rda
#
# Age, FIGO stage, tumour grade and the expression of 997 genes are real TCGA-OV
# measurements. Year of diagnosis is simulated, by an earlier version of this
# script:
#   round(2003 + runif(n, -10, 10) + 0.05 * (age - median(age)) + rnorm(n)),
#   cut off at 1992 and 2013.
#
# Design: log T = mu(x) + A * tau(x) + sigma * W, with W standard normal, T in
# months and sigma = 0.5. Age and year are standardised; step(x) is 0.5 above
# the median of x and -0.5 otherwise.
#   propensity  plogis(-0.2 + 1.0 * year - 0.6 * age)
#   mu          3.8 + 0.22 * year - 0.15 * age + 0.50 * step(g1) - 0.35 * step(g2)
#   tau         -0.8 * step(g3), shifted so that its mean is -0.30
#   censoring   exponential, independent, 38% expected
# Age and year confound the treatment; neither modifies its effect.
################################################################################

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

# ── Simulate ──────────────────────────────────────────────────────────────────
set.seed(2026, "Mersenne-Twister", "Inversion", "Rejection")
n     <- nrow(covariates)
sigma <- 0.50

z     <- function(x) as.numeric(scale(x))
step  <- function(x) ifelse(x > median(x), 0.5, -0.5)
age   <- z(covariates$age)
year  <- z(covariates$year_of_diagnosis)
genes <- as.matrix(covariates[, grep("^ENSG", names(covariates))])

propensity <- plogis(-0.2 + 1.0 * year - 0.6 * age)
treatment  <- rbinom(n, 1, propensity)

mu <- 3.8 + 0.22 * year - 0.15 * age +
  0.50 * step(genes[, g1]) - 0.35 * step(genes[, g2])

effect <- -0.8 * step(genes[, g3])
tau    <- -0.30 + effect - mean(effect)

f     <- mu + treatment * tau
log_t <- f + sigma * rnorm(n)

# Censoring rate that gives 38% censoring in expectation
rate <- uniroot(function(r) mean(1 - exp(-r * exp(log_t))) - 0.38,
                c(1e-7, 1), tol = 1e-10)$root
censoring <- rexp(n, rate)

# ── Assemble ──────────────────────────────────────────────────────────────────
# Only these three columns change. OS_time is in days.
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

# ── Check ─────────────────────────────────────────────────────────────────────
non_gene <- setdiff(names(ovarian_synth),
                    grep("^ENSG", names(ovarian_synth), value = TRUE))
stopifnot(
  identical(non_gene, c("OS_time", "OS_event", "treatment", "age",
                        "figo_stage", "tumor_grade", "year_of_diagnosis")),
  isTRUE(all.equal(ovarian_truth_synth$f,
                   ovarian_truth_synth$mu + treatment * ovarian_truth_synth$tau)),
  identical(ovarian_synth$OS_event,
            as.integer(ovarian_truth_synth$time <= ovarian_truth_synth$censoring_time)),
  # Expected values for seed 2026
  dim(ovarian_synth) == c(357L, 1004L),
  sum(treatment) == 160L,
  sum(ovarian_synth$OS_event) == 225L,
  sum(ovarian_synth$OS_time) == 389631
)

cat(sprintf("Treated: %d of %d\n", sum(treatment), n))
cat(sprintf("Events: %d (%.0f%%)\n", sum(ovarian_synth$OS_event),
            100 * mean(ovarian_synth$OS_event)))
cat(sprintf("True ATE: %.2f\n", mean(tau)))
cat(sprintf("True propensities: %.2f to %.2f\n", min(propensity), max(propensity)))
cat(sprintf("Variance of log T explained by f: %.0f%%\n",
            100 * var(f) / (var(f) + sigma^2)))

# ── Save ──────────────────────────────────────────────────────────────────────
# Overwrites the datasets of the package. Interactively:
#   save_data <- TRUE; source("examples/semi-synthesise-ovarian.R")
if (!exists("save_data"))
  save_data <- "--save" %in% commandArgs(trailingOnly = TRUE)

if (save_data) {
  ovarian       <- ovarian_synth
  ovarian_truth <- ovarian_truth_synth
  save(ovarian,       file = "data/ovarian.rda",       compress = "xz")
  save(ovarian_truth, file = "data/ovarian_truth.rda", compress = "xz")
  cat("Saved data/ovarian.rda and data/ovarian_truth.rda.\n")
} else {
  cat("Nothing saved. Run again with --save to overwrite data/*.rda.\n")
}
