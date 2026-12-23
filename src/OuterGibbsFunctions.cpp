#include "OuterGibbsFunctions.h"

// Draw from N(mean, sd^2) truncated to [lower, upper]; upper may be +Inf.
// Inverts the CDF on the log scale in the lower tail, so that the draw also
// stays within the bounds when these are far from the mean.
static double DrawTruncatedNormal(
  double mean,
  double sd,
  double lower,
  double upper,
  Random& random
) {

  double a = (lower - mean) / sd;
  double b = (upper - mean) / sd;

  // Mirror an interval above the mean to the lower tail
  const bool mirror = a > 0.0;
  if (mirror) {
    const double temporary = a;
    a = -b;
    b = -temporary;
  }

  // log(Phi(a) + U * (Phi(b) - Phi(a)))
  const double log_Fa = R::pnorm(a, 0.0, 1.0, 1, 1);
  const double log_Fb = R::pnorm(b, 0.0, 1.0, 1, 1);
  const double ratio  = std::exp(log_Fa - log_Fb);  // Phi(a) / Phi(b)
  const double U      = random.uniform();
  double z = R::qnorm(log_Fb + std::log(ratio + U * (1.0 - ratio)),
                      0.0, 1.0, 1, 1);

  if (mirror) z = -z;

  // Guard against rounding
  return std::min(std::max(mean + sd * z, lower), upper);
}

void AugmentCensoredObservations(
  bool is_survival,
  double* event_time, 
  const double* observed_left_time,
  const double* status_indicator,
  const double* observed_right_time,
  const double* interval_censoring_indicator, // 1 if interval censored, 
  const double* predicted_time,               // 0 if observed or right censored
  const double& sigma,
  const size_t& n, 
  Random& random
) {

  if (!is_survival) return;

  // Loop over all observations 
  for (size_t i = 0; i < n; i++) {

    if (status_indicator[i] != 0) continue;  // Observed event time

    if (interval_censoring_indicator[i] == 1) {

      // INTERVAL CENSORING: the event time lies in [L, R]
      event_time[i] = DrawTruncatedNormal(predicted_time[i], sigma,
                                          observed_left_time[i],
                                          observed_right_time[i], random);
    } else {

      // RIGHT CENSORING: the event time lies in [R, +inf)
      event_time[i] = DrawTruncatedNormal(predicted_time[i], sigma,
                                          observed_right_time[i],
                                          std::numeric_limits<double>::infinity(),
                                          random);
    }
  }
}

void UpdateSigma(
  bool sigma_known,
  double& sigma,
  Rcpp::NumericVector& store_sigma,
  const size_t i,
  const double* y,
  const size_t n,
  const double* prediction,
  const double nu,
  const double lambda,
  Random& random
) {

  if (sigma_known) return;

  double residual_sum2 = 0.0;
  double residual_temp;

  for (size_t k = 0; k < n; k++) {
    // residual_temp = (y[k] - prediction[k])/sigma;
    residual_temp = (y[k] - prediction[k])/1.0;
    residual_sum2 += residual_temp * residual_temp;
  }
  
  sigma = std::sqrt((nu * lambda + residual_sum2) / random.chi_square(n + nu));

  if (sigma >= 10) sigma = 10;

  store_sigma[i] = sigma;

  if (std::isnan(sigma) || std::isinf(sigma)) {
    Rcpp::stop("Sigma became invalid (NaN or Inf) during MCMC. Stopping execution.");
  }
}

void UpdateInvariantCoding(
  double& b0,
  double& b1,
  double* b_train,
  double* b_test,
  const double* y,
  const double* prediction_control,
  const double* prediction_treat,
  const int* treatment_indicator,
  const int* treatment_indicator_test,
  const size_t n,
  const size_t n_test,
  const double sigma,
  Random& random
) {

  double sigma2 = sigma * sigma;

  // Sufficient statistics for b1 (treated: z_i = 1) and b0 (control: z_i = 0)
  double sum_tau2_treated = 0.0, sum_tau_resid_treated = 0.0;
  double sum_tau2_control = 0.0, sum_tau_resid_control = 0.0;

  for (size_t k = 0; k < n; k++) {
    double tau_k  = prediction_treat[k];
    double resid_k = y[k] - prediction_control[k];
    if (treatment_indicator[k] == 1) {
      sum_tau2_treated    += tau_k * tau_k;
      sum_tau_resid_treated += tau_k * resid_k;
    } else {
      sum_tau2_control    += tau_k * tau_k;
      sum_tau_resid_control += tau_k * resid_k;
    }
  }

  // Posterior for b1: prior precision = 1/(1/2) = 2
  double prec1 = 2.0 + sum_tau2_treated / sigma2;
  double mean1 = (sum_tau_resid_treated / sigma2) / prec1;
  b1 = mean1 + random.normal() / std::sqrt(prec1);

  // Posterior for b0: prior precision = 1/(1/2) = 2
  double prec0 = 2.0 + sum_tau2_control / sigma2;
  double mean0 = (sum_tau_resid_control / sigma2) / prec0;
  b0 = mean0 + random.normal() / std::sqrt(prec0);

  // Recompute b_train and b_test from the new draws
  for (size_t k = 0; k < n; k++)
    b_train[k] = (treatment_indicator[k] == 1) ? b1 : b0;
  for (size_t k = 0; k < n_test; k++)
    b_test[k] = (treatment_indicator_test[k] == 1) ? b1 : b0;
}
