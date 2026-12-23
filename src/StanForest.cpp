#include "StanForest.h"


// Constructor: initialise all members; arrays are allocated lazily in SetData.
StanForest::StanForest(size_t num_trees_init)
  : num_trees(num_trees_init), trees(num_trees_init), prior_info(),
    p(0), n(0), x(nullptr), y(nullptr), cutpoints(),
    all_fit(nullptr), residuals(nullptr), tree_fit_temp(nullptr), data_info(),
    use_dart(false), dart_active(false), use_augmentation(false),
    fixed_theta(false), dart_a(0.0), dart_b(0.0), dart_rho(0.0),
    dart_theta(1.0) {}

// Destructor: release heap-allocated arrays.
StanForest::~StanForest()
{
  if (all_fit)       delete[] all_fit;
  if (residuals)     delete[] residuals;
  if (tree_fit_temp) delete[] tree_fit_temp;
}

// Set the feature matrix and working-response, build cutpoints, and allocate
// working arrays.  nc == uniform cut count per variable (scalar overload).
void StanForest::SetData(size_t p, size_t n, double* x, double* y,
                         size_t num_cuts_per_var)
{
  int* nc = new int[p];
  for (size_t i = 0; i < p; ++i) nc[i] = static_cast<int>(num_cuts_per_var);
  this->SetData(p, n, x, y, nc);
  delete[] nc;
}

void StanForest::SetData(size_t p, size_t n, double* x, double* y, int* nc)
{
  this->p = p; this->n = n; this->x = x; this->y = y;
  if (cutpoints.empty()) MakeCutpoints(p, n, &x[0], cutpoints, nc);

  if (all_fit) delete[] all_fit;
  all_fit = new double[n];
  Predict(p, n, x, all_fit);

  if (residuals) delete[] residuals;
  residuals = new double[n];

  if (tree_fit_temp) delete[] tree_fit_temp;
  tree_fit_temp = new double[n];

  data_info.n         = n;
  data_info.p         = p;
  data_info.X         = &x[0];
  data_info.residuals = residuals;

  variable_split_counts.clear();
  split_probabilities.clear();
  for (size_t j = 0; j < p; j++) {
    variable_split_counts.push_back(0);
    split_probabilities.push_back(1.0 / static_cast<double>(p));
  }
}

// Compute the forest prediction for all n observations.
void StanForest::Predict(size_t p, size_t n, double* x, double* fp)
{
  double* temp = new double[n];

  for (size_t j = 0; j < n; j++) fp[j] = 0.0;
  for (size_t j = 0; j < num_trees; j++) {
    FitTree(trees[j], cutpoints, p, n, x, temp);
    for (size_t k = 0; k < n; k++) fp[k] += temp[k];
  }

  delete[] temp;
}

// Perform one full MCMC sweep: for each tree, update its structure and leaf
// parameters, then optionally update the DART split probabilities.
bool StanForest::Draw(double sigma, Random& random, bool* accept)
{
  for (size_t j = 0; j < num_trees; j++) {

    // Remove the current contribution of tree j from all_fit.
    FitTree(trees[j], cutpoints, p, n, x, tree_fit_temp);
    for (size_t k = 0; k < n; k++) {
      all_fit[k]  -= tree_fit_temp[k];
      residuals[k] = y[k] - all_fit[k];
    }

    // Propose a birth or death for tree j.
    accept[j] = BirthDeathStep(trees[j], cutpoints, data_info, prior_info,
                                sigma, variable_split_counts,
                                split_probabilities, use_augmentation, random);

    // Draw new leaf parameters for tree j.
    DrawAllLeafMeans(trees[j], cutpoints, data_info, prior_info, sigma, random);

    // Add the updated contribution of tree j back to all_fit.
    FitTree(trees[j], cutpoints, p, n, x, tree_fit_temp);
    for (size_t k = 0; k < n; k++) all_fit[k] += tree_fit_temp[k];
  }

  if (dart_active) {
    DrawSplitProbabilities(variable_split_counts, log_split_probabilities,
                           dart_theta, random);
    DrawSparsityParameter(fixed_theta, dart_theta, log_split_probabilities,
                          dart_a, dart_b, dart_rho, random);
    for (size_t j = 0; j < p; j++)
      split_probabilities[j] = std::exp(log_split_probabilities[j]);
  }

  return true;
}

void StanForest::Print()
{
  Rcpp::Rcout << "*****StanForest object:\n";
  Rcpp::Rcout << "num_trees: " << num_trees << std::endl;
  Rcpp::Rcout << "prior and mcmc info:\n";
  if (use_dart) {
    Rcpp::Rcout << "*****dart prior (On):\n";
    Rcpp::Rcout << "dart_a: "   << dart_a   << std::endl;
    Rcpp::Rcout << "dart_b: "   << dart_b   << std::endl;
    Rcpp::Rcout << "dart_rho: " << dart_rho << std::endl;
    Rcpp::Rcout << "use_augmentation: " << use_augmentation << std::endl;
  } else {
    Rcpp::Rcout << "*****dart prior (Off):\n";
  }
  if (p) Rcpp::Rcout << "data set: n, p: " << n << ", " << p << std::endl;
  else   Rcpp::Rcout << "data not set\n";
}

void StanForest::UpdateGlobalScaleParameters(string prior_type,
                                             double global_parameter,
                                             double& storage_eta,
                                             Random& random)
{
  if (prior_type == "standard-halfcauchy") {
    this->UpdateHalfCauchyScale(global_parameter, storage_eta, random);
  }
}

// Gibbs update of eta, the SD of the step heights, under the prior
//   h_l ~ N(0, eta^2),  eta ~ C+(0, A),  A = global_parameter / sqrt(num_trees).
// With the auxiliary variable xi this prior is
//   eta^2 | xi ~ IG(1/2, 1/xi),  xi ~ IG(1/2, 1/A^2).
void StanForest::UpdateHalfCauchyScale(double global_parameter,
                                       double& storage_eta,
                                       Random& random)
{
  double sum_sq     = 0.0;
  double num_leaves = 0.0;

  for (size_t j = 0; j < num_trees; j++) {
    std::vector<StanTree*> leaves;
    trees[j].CollectLeaves(leaves);

    for (auto* leaf : leaves) {
      double step_height = leaf->GetStepHeight();
      sum_sq     += step_height * step_height;
      num_leaves += 1.0;
    }
  }

  double scale_sq = global_parameter * global_parameter /
                    static_cast<double>(num_trees);
  double eta_sq   = prior_info.eta * prior_info.eta;

  double xi = random.inv_gamma(1.0, 1.0 / scale_sq + 1.0 / eta_sq);
  eta_sq    = random.inv_gamma(0.5 * (1.0 + num_leaves),
                               1.0 / xi + 0.5 * sum_sq);

  prior_info.eta = std::sqrt(eta_sq);
  storage_eta = prior_info.eta;
}
