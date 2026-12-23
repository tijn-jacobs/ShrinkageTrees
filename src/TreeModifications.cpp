// Computational assumption: any node can be split. That is, there always exists a covariate that can be chosen to assign a split rule to.
// This boils down to having "enough" continuous covariates in the data. 

// TO DO:
// - Move the non-jump / non-treemove functions to Functions.cpp
// - General clean-up
//    - remove instances of tree.GetParameters() and declare a variable as such.
// - Update .h file


#include "TreeModifications.h"


//                           //
// Non-reversible tree moves // 
//                           //

bool Grow(Tree& tree,
          Cutpoints& cutpoints,
          Data& data,
          TreePrior& tree_prior,
          const double& sigma,
          std::vector<size_t>& variable_inclusion_count,
          std::vector<double>& variable_inclusion_prob,
          ScaleMixture& scale_mixture,
          Random& random) {

  // goodbots in BART: all splittable bottom nodes
  std::vector<Tree*> goodbots;
  double PBx = GrowProbability(tree, cutpoints, tree_prior, goodbots);

  if (goodbots.empty()) return false;

  // --- draw bottom node (nx) ---
  size_t ni =
    static_cast<size_t>(std::floor(random.uniform() * goodbots.size()));
  Tree* nx = goodbots[ni];

  // --- draw variable v using Dirichlet weights (pv) ---
  std::vector<size_t> goodvars;  // variables nx can split on
  GetSplittableVariables(*nx, cutpoints, goodvars);

  random.SetInclusionWeights(variable_inclusion_prob);
  size_t v = random.discrete();

  // --- draw cutpoint c for variable v ---
  int L = 0;
  int U = static_cast<int>(cutpoints.values[v].size()) - 1;
  size_t c;

  // if v is not splittable at nx, use ancestor cut (degenerate tree strategy)
  if (!std::binary_search(goodvars.begin(), goodvars.end(), v)) {
    c = nx->FindSameCut(v);
  } else {
    nx->PossibleCuts(v, &L, &U);
    c = static_cast<size_t>(
      L + std::floor(random.uniform() * (U - L + 1)));
  }

  // -------------------------------
  // Metropolis ratio: tree structure
  // -------------------------------

  double Pbotx = 1.0 / static_cast<double>(goodbots.size());
  size_t dnx = nx->NodeDepth();

  double PGnx =
    tree_prior.base /
    std::pow(1.0 + static_cast<double>(dnx), tree_prior.power);

  double PGly, PGry;
  if (goodvars.size() > 1) {
    // there is at least one other good variable for children
    PGly = tree_prior.base /
           std::pow(1.0 + static_cast<double>(dnx + 1),
                    tree_prior.power);
    PGry = PGly;
  } else {
    // only v was good; check exhaustions in children
    if (static_cast<int>(c) - 1 < L) {
      PGly = 0.0;
    } else {
      PGly = tree_prior.base /
             std::pow(1.0 + static_cast<double>(dnx + 1),
                      tree_prior.power);
    }

    if (U < static_cast<int>(c) + 1) {
      PGry = 0.0;
    } else {
      PGry = tree_prior.base /
             std::pow(1.0 + static_cast<double>(dnx + 1),
                      tree_prior.power);
    }
  }

  // Probability of a prune move in the new tree. There are change moves too, so
  // this is p_PRUNE and not 1 - p_GROW (see ReversibleJump()).
  double PDy = tree_prior.p_PRUNE;

  double Pnogy;
  Tree* nxp = nx->GetParent();
  if (nxp == nullptr) {
    Pnogy = 1.0;
  } else {
    if (nxp->IsNog()) {
      Pnogy = 1.0 / static_cast<double>(tree.NumberOfNogs());
    } else {
      Pnogy = 1.0 / static_cast<double>(tree.NumberOfNogs() + 1);
    }
  }

  double tree_ratio =
    (PGnx * (1.0 - PGly) * (1.0 - PGry) * PDy * Pnogy) /
    ((1.0 - PGnx) * Pbotx * PBx);

  // -------------------------------
  // Likelihood part
  // -------------------------------

  double nl, nr;
  double rl, rr;
  SufficientStatistics(tree, nx, v, c, cutpoints, data,
                       nl, rl, nr, rr);

  double log_alpha = -std::numeric_limits<double>::infinity();

  if ((nl >= 5.0) && (nr >= 5.0)) {
    double lhl = LogPostLikelihood(nl, rl, sigma, tree_prior.eta);
    double lhr = LogPostLikelihood(nr, rr, sigma, tree_prior.eta);
    double lht =
      LogPostLikelihood(nl + nr, rl + rr, sigma, tree_prior.eta);

    log_alpha = std::log(tree_ratio) + (lhl + lhr - lht) + std::log(sigma);
    if (log_alpha > 0.0) log_alpha = 0.0;
  }

  // -------------------------------
  // MH accept / reject
  // -------------------------------
  if (log(random.uniform()) < log_alpha) {
    Parameters par_left(nx->GetParameters());
    Parameters par_right(nx->GetParameters());

    par_left.SetParameters(
      0, DrawMuOneLeave(nl, rl, tree_prior.eta, sigma, random));
    par_right.SetParameters(
      0, DrawMuOneLeave(nr, rr, tree_prior.eta, sigma, random));

    tree.GrowChildren(nx, v, c, par_left, par_right);
    variable_inclusion_count[v]++;

    return true;
  }
  return false;
}


bool Prune(Tree& tree,
           Cutpoints& cutpoints,
           Data& data,
           TreePrior& tree_prior,
           const double& sigma,
           std::vector<size_t>& variable_inclusion_count,
           std::vector<double>& variable_inclusion_prob,
           ScaleMixture& scale_mixture,
           Random& random) {

  // splittable leaves of the current tree
  std::vector<Tree*> goodbots;
  GrowProbability(tree, cutpoints, tree_prior, goodbots);

  // collect nog nodes
  std::vector<Tree*> nogs;
  tree.CollectNogs(nogs);
  if (nogs.empty()) return false;

  // choose nog to prune
  size_t ni =
    static_cast<size_t>(std::floor(random.uniform() * nogs.size()));
  Tree* nx = nogs[ni];

  // prior prob of growing at nx in new tree
  double PGnx_new =
    tree_prior.base /
    std::pow(1.0 + static_cast<double>(nx->NodeDepth()),
             tree_prior.power);

  // prior prob of growing at children in current tree
  double PGly_cur = ProbNodeGrows(*(nx->GetLeft()), cutpoints, tree_prior);
  double PGry_cur = ProbNodeGrows(*(nx->GetRight()), cutpoints, tree_prior);

  // birth probability in new tree
  double PB_new =
    (nx->GetParent() == nullptr) ? 1.0 : tree_prior.p_GROW;

  // number of splittable nodes in new tree (after prune)
  int nsplittable = static_cast<int>(goodbots.size());
  if (Splittable(*(nx->GetLeft()), cutpoints))  nsplittable--;
  if (Splittable(*(nx->GetRight()), cutpoints)) nsplittable--;
  nsplittable++;  // add nx itself

  double Pbot_new = 1.0 / static_cast<double>(nsplittable);

  // death probability and choosing this nog in current tree
  double PD_cur = tree_prior.p_PRUNE;
  double Pnog_cur = 1.0 / static_cast<double>(nogs.size());

  double tree_ratio =
    ((1.0 - PGnx_new) * PB_new * Pbot_new) /
    (PGnx_new *
     (1.0 - PGly_cur) * (1.0 - PGry_cur) *
     PD_cur * Pnog_cur);

  // Likelihood: combine children into parent
  double nl, nr;
  double rl, rr;
  SufficientStatistics(tree,
                       nx->GetLeft(), nx->GetRight(),
                       cutpoints, data,
                       nl, rl, nr, rr);

  double lhl = LogPostLikelihood(nl, rl, sigma, tree_prior.eta);
  double lhr = LogPostLikelihood(nr, rr, sigma, tree_prior.eta);
  double lht = LogPostLikelihood(nl + nr, rl + rr,
                                 sigma, tree_prior.eta);

  double log_alpha =
    std::log(tree_ratio) + (lht - lhl - lhr) - std::log(sigma);
  if (log_alpha > 0.0) log_alpha = 0.0;

  if (log(random.uniform()) < log_alpha) {
    Parameters par(tree.GetParameters());
    par.SetParameters(
      0, DrawMuOneLeave(nl + nr, rl + rr,
                        tree_prior.eta, sigma, random));

    variable_inclusion_count[nx->GetSplitVar()]--;
    tree.KillChildren(nx, par);
    return true;
  }
  return false;
}


// Tree-prior ratio of a change move, on the log scale. The move gives the
// node `node`, whose children are leaves, a new split variable and cutpoint.
// A leaf that can still split has the factor 1 - p in the tree prior; a leaf
// with no cutpoint left on any variable has none. A change of the cut can turn
// one into the other for the two children. The grow moves count this when they
// make the children, and the prune moves through Splittable().
// The split variable and the cutpoint are drawn from the same distribution in
// the prior and in the proposal, so they need no term.
//   other_variable: a second variable can be split at `node`, so both children
//     can split whatever the cut.
//   proposed_cut, lower_bound_index, upper_bound_index: the proposed cutpoint
//     and the range of cutpoints of its variable at `node`.
static double LogTreeRatio_CHANGE(Tree* node, const TreePrior& tree_prior,
                                  Cutpoints& cutpoints, bool other_variable,
                                  int proposed_cut, int lower_bound_index,
                                  int upper_bound_index) {

  // Children that can split after the change, and now
  int splittable_proposed =
      static_cast<int>(other_variable || (proposed_cut > lower_bound_index)) +
      static_cast<int>(other_variable || (proposed_cut < upper_bound_index));
  int splittable_current =
      static_cast<int>(Splittable(*node->GetLeft(), cutpoints)) +
      static_cast<int>(Splittable(*node->GetRight(), cutpoints));
  if (splittable_proposed == splittable_current) return 0.0;

  // Probability that a child splits, at one level below `node`
  double p_child = tree_prior.base /
      std::pow(2.0 + static_cast<double>(node->NodeDepth()), tree_prior.power);
  return (splittable_proposed - splittable_current) * std::log(1.0 - p_child);
}


bool Change(Tree& tree, Cutpoints& cutpoints, Data& data, TreePrior& tree_prior, 
            const double& sigma, std::vector<size_t>& variable_inclusion_count, 
            std::vector<double>& variable_inclusion_prob, 
            ScaleMixture& scale_mixture, Random& random) {

  // Collect all NOG nodes (non-terminal nodes) and randomly choose one to change
  std::vector<Tree*> nog_nodes;
  tree.CollectNogs(nog_nodes);
  size_t c_node_id = floor(random.uniform() * nog_nodes.size());
  Tree* c_node = nog_nodes[c_node_id]; // Selected NOG node for modification

  // Compute sufficient statistics for the current split
  double count_left_current, count_right_current; // Effective counts in the child nodes
  double residual_left_current, residual_right_current; // Weighted sums at child nodes
  SufficientStatistics(tree, c_node->GetLeft(), c_node->GetRight(),
                       cutpoints, data, count_left_current,
                       residual_left_current, count_right_current,
                       residual_right_current);

  // Compute log-likelihood ratios for the current state
  double log_lik_left_current = LogPostLikelihood(count_left_current,
                                                   residual_left_current,
                                                   sigma, tree_prior.eta);
  double log_lik_right_current = LogPostLikelihood(count_right_current,
                                                    residual_right_current,
                                                    sigma, tree_prior.eta);

  // Get all variables that can be split and draw a new variable for the split
  std::vector<size_t> variables;
  GetSplittableVariables(*c_node, cutpoints, variables);
  random.SetInclusionWeights(variable_inclusion_prob);
  size_t proposed_split_var = random.discrete(); // Draw new split variable

  // Draw a cut value for the proposed splitting variable
  size_t proposed_cut_val;
  int lower_bound_index = 0;
  int upper_bound_index = cutpoints.values[proposed_split_var].size() - 1;

  // Check if the selected variable can be split
  if (!std::binary_search(variables.begin(), variables.end(), proposed_split_var)) {
    // If the variable cannot be split, use the cutpoint of the closest ancestor
    proposed_cut_val = c_node->FindSameCut(proposed_split_var);
  } else {
    // If the variable is valid for splitting, select a random cutpoint
    c_node->PossibleCuts(proposed_split_var, &lower_bound_index,
                         &upper_bound_index);
    proposed_cut_val = lower_bound_index +
                       floor(random.uniform() * (upper_bound_index - lower_bound_index + 1));
  }

  // Compute sufficient statistics for the proposed split
  double count_left_proposed, count_right_proposed; // Effective counts for proposed nodes
  double residual_left_proposed, residual_right_proposed; // Weighted sums for proposed nodes
  SufficientStatistics(tree, c_node, proposed_split_var, proposed_cut_val, 
                       cutpoints, data, count_left_proposed, 
                       residual_left_proposed, count_right_proposed,
                       residual_right_proposed);

  // Minimum node size, as in Grow(), which uses the same counts. Without it a
  // change could leave a leaf that the grow move can never make; the two moves
  // would then not target the same trees. A variable without a cutpoint left
  // at this node gets the cut of an ancestor, so one child is empty: that
  // proposal is rejected here as well.
  if ((count_left_proposed < 5.0) || (count_right_proposed < 5.0)) return false;

  // Tree prior: a child that can split before the change and not after it, or
  // the reverse
  double log_tree_ratio = LogTreeRatio_CHANGE(
      c_node, tree_prior, cutpoints, variables.size() > 1,
      static_cast<int>(proposed_cut_val), lower_bound_index, upper_bound_index);

  // Compute log-likelihood ratios for the proposed state
  double log_lik_left_proposed = LogPostLikelihood(count_left_proposed, 
                                                    residual_left_proposed, 
                                                    sigma, tree_prior.eta);
  double log_lik_right_proposed = LogPostLikelihood(count_right_proposed, 
                                                     residual_right_proposed, 
                                                     sigma, tree_prior.eta);

  // Calculate the acceptance ratio (alpha) for the Metropolis-Hastings step
  double log_alpha = log_tree_ratio +
                     log_lik_left_proposed + log_lik_right_proposed -
                     (log_lik_left_current + log_lik_right_current);
  log_alpha = std::min(0.0, log_alpha); // Ensure log_alpha does not exceed 0

  // Perform the Metropolis-Hastings acceptance step
  if (log(random.uniform()) < log_alpha) {
    variable_inclusion_count[c_node->GetSplitVar()]--;
    variable_inclusion_count[proposed_split_var]++;
    c_node->SetSplitVar(proposed_split_var);
    c_node->SetCutVal(proposed_cut_val);
    return true; // Change accepted
  } else {
    return false; // Change rejected
  }
}


//                            //
// Reversible Jump tree moves // 
//                            //


bool RJ_Grow(Tree& tree, Cutpoints& cutpoints, Data& data, TreePrior& tree_prior, 
             const double& sigma, const double& omega, std::vector<size_t>& variable_inclusion_count, 
             std::vector<double>& variable_inclusion_prob, const size_t& delayed_proposal,
             ScaleMixture& scale_mixture, Random& random) {

  // Collect all leaf nodes to potentially grow from
  std::vector<Tree*> leaves;  
  tree.CollectLeaves(leaves);
  size_t number_of_leaves = leaves.size();
  
  // Select a random bottom node from the list of leaf nodes
  size_t g_node_index = floor(random.uniform() * number_of_leaves);
  Tree* g_node = leaves[g_node_index]; // The selected leaf node for the growth

  // Initialize the proposed cutpoint variable
  size_t cut_val = 0;

  // Retrieve the variables that the selected node can split on
  std::vector<size_t> cut_variables;
  GetSplittableVariables(*g_node, cutpoints, cut_variables);

  // The leaf is drawn from all leaves (matching the move ratio), so it may have
  // no cutpoints left on any variable: a cut at the edge of its range leaves
  // such a leaf. This is easy to reach with a single covariate (e.g. one column
  // in X_train_treat) or with only low-cardinality covariates.
  // The proposal is then a null move: reject it.
  if (cut_variables.empty()) return false;

  // Draw the split variable uniformly from the variables that can be split
  size_t variable_index = floor(random.uniform() * cut_variables.size());
  size_t split_var = cut_variables[variable_index]; // The proposed variable to split on

  // Determine the range of cutpoints for the selected variable. Only the
  // cutpoints that are still available at this leaf are proposed: an ancestor
  // that splits on the same variable narrows the range. The tree prior draws
  // the cutpoint uniformly from this range, so its probability cancels against
  // the proposal and the acceptance ratio needs no term for it. The change move
  // and the conjugate engine draw from the same range.
  int lower_bound_index = 0;
  int upper_bound_index = cutpoints.values[split_var].size() - 1;
  g_node->PossibleCuts(split_var, &lower_bound_index, &upper_bound_index);

  // Draw a cutpoint for the proposed variable
  cut_val = lower_bound_index + 
      floor(random.uniform() * (upper_bound_index - lower_bound_index + 1));

  // Whether each new leaf could split again. With a second splittable variable
  // both can. Otherwise it depends on the cutpoints of split_var that are left
  // on either side of the cut. This is what Splittable() returns for the new
  // leaves once they exist, which the prune move uses.
  bool other_variable = cut_variables.size() > 1;
  bool left_splittable = other_variable || 
      (static_cast<int>(cut_val) > lower_bound_index);
  bool right_splittable = other_variable || 
      (static_cast<int>(cut_val) < upper_bound_index);

  // Compute sufficient statistics for the proposed split
  double left_count, right_count;  // Effective counts for the left and right child nodes
  double left_residual, right_residual; // Weighted sums of outcomes for proposed nodes
  size_t left_n, right_n;          // Numbers of observations in the proposed nodes
  SufficientStatistics(tree, g_node, split_var, cut_val, cutpoints, data, left_count,
                       left_residual, right_count, right_residual,
                       &left_n, &right_n);

  // Initialize parameters for the proposed child nodes
  Parameters par_left(g_node->GetParameters()),
             par_right(g_node->GetParameters());

  // Calculate the acceptance ratio (alpha) based on sufficient statistics
  double alpha = 0.0, log_alpha = 0.0;
  if ((left_n >= 5) && (right_n >= 5)) {  // Minimum node size, in observations
    size_t depth = g_node->NodeDepth(); // Depth of the selected node
    double grow_prob = (g_node->GetParent() == nullptr) ? 
                       1.0 : tree_prior.p_GROW;

    size_t number_of_nogs = (g_node->GetParent() == nullptr) ? 
                             1.0 : (g_node->GetParent()->IsNog() ? 
                             tree.NumberOfNogs() : (tree.NumberOfNogs() + 1.0));

    // Propose new mu values for the left and right nodes
    for (size_t p = 0; p < delayed_proposal; p++) {
      scale_mixture.Propose(par_left, tree.GetParameters(), left_residual, 
                            left_count, sigma, omega, random);
      scale_mixture.Propose(par_right, tree.GetParameters(), right_residual, 
                            right_count, sigma, omega, random);
    }

    // Compute the log-likelihood ratio for the proposed split
    double log_likelihood_ratio = scale_mixture.LogLikelihood(par_left, 
        tree.GetParameters(), left_residual, left_count, sigma) + 
        scale_mixture.LogLikelihood(par_right, tree.GetParameters(), 
        right_residual, right_count, sigma) - 
        scale_mixture.LogLikelihood(g_node->GetParameters(), 
        tree.GetParameters(), left_residual + right_residual, 
        left_count + right_count, sigma); 

    // Calculate the log move ratio and tree ratio for GROW move
    double log_move_ratio = LogMoveRatio(number_of_nogs, number_of_leaves, 
                                          tree_prior.p_PRUNE, grow_prob);
    double log_tree_ratio = LogTreeRatio_GROW(depth, tree_prior, 
                                              left_splittable, right_splittable);
    
    // Calculate the prior ratio based on the new parameters
    double log_prior_ratio = scale_mixture.LogPrior(par_left, 
        tree.GetParameters(), sigma, omega) + scale_mixture.LogPrior(par_right, 
        tree.GetParameters(), sigma, omega) - 
        scale_mixture.LogPrior(g_node->GetParameters(), 
        tree.GetParameters(), sigma, omega);

    // Compute the log of the proposal density ratio
    double log_proposition_ratio = scale_mixture.LogProposeDensity(
        g_node->GetParameters(), tree.GetParameters(), left_residual + 
        right_residual, left_count + right_count, sigma, omega) - 
        scale_mixture.LogProposeDensity(par_left, tree.GetParameters(), 
        left_residual, left_count, sigma, omega) - 
        scale_mixture.LogProposeDensity(par_right, tree.GetParameters(), 
        right_residual, right_count, sigma, omega);

    // Combine all components to compute log_alpha
    log_alpha = log_likelihood_ratio + log_move_ratio + log_tree_ratio + 
                log_proposition_ratio + log_prior_ratio;
    log_alpha = std::min(0.0, log_alpha); // Ensure log_alpha does not exceed 0
    alpha = exp(log_alpha); // Calculate acceptance probability
  }

  // Perform the Metropolis-Hastings acceptance step
  if (alpha > 0 && log(random.uniform()) < log_alpha) {
    // If accepted, update the tree with new parameters
    tree.GrowChildren(g_node, split_var, cut_val, par_left, par_right);
    variable_inclusion_count[split_var]++;
    return true; // Grow step accepted
  } else {
    return false; // Grow step rejected
  }
}


bool RJ_Prune(Tree& tree, Cutpoints& cutpoints, Data& data, TreePrior& tree_prior, 
              const double& sigma, const double& omega, std::vector<size_t>& variable_inclusion_count, 
              std::vector<double>& variable_inclusion_prob, const size_t& delayed_proposal,
              ScaleMixture& scale_mixture, Random& random) {

  // Collect all prunable nodes, which are the NOG nodes
  std::vector<Tree*> nog_nodes;
  tree.CollectNogs(nog_nodes);

  // Randomly select one NOG node for pruning
  size_t p_node_id = floor(random.uniform() * nog_nodes.size());
  Tree* p_node = nog_nodes[p_node_id];

  // Compute sufficient statistics for the current child nodes of the selected node
  double left_count, right_count; // Effective counts for left and right child nodes
  double left_residual, right_residual; // Weighted sums of outcomes for child nodes
  SufficientStatistics(tree, p_node->GetLeft(), p_node->GetRight(), cutpoints,
                       data, left_count, left_residual, right_count,
                       right_residual);

  // Retrieve global parameters from the tree
  Parameters global_parameters = tree.GetParameters();

  // Compute log-likelihood for the current split
  double log_lik_current = scale_mixture.LogLikelihood(p_node->GetLeft()->GetParameters(), 
        global_parameters, left_residual, left_count, sigma) + 
        scale_mixture.LogLikelihood(p_node->GetRight()->GetParameters(), 
        global_parameters, right_residual, right_count, sigma);

  // Compute log prior density at current parameter values
  double prior_current = scale_mixture.LogPrior(p_node->GetLeft()->GetParameters(), 
        global_parameters, sigma, omega) + scale_mixture.LogPrior(p_node->GetRight()->GetParameters(), 
        global_parameters, sigma, omega);

  // Compute log density at current parameter values
  double proposed_density_current = scale_mixture.LogProposeDensity(p_node->GetLeft()->GetParameters(), 
        global_parameters, left_residual, left_count, sigma, omega) + 
        scale_mixture.LogProposeDensity(p_node->GetRight()->GetParameters(), 
        global_parameters, right_residual, right_count, sigma, omega);

  // Propose a new value for the local parameters of the prunable node

  for (size_t p = 0; p < delayed_proposal; p++) {
    scale_mixture.Propose(p_node->GetParameters(), global_parameters, 
                          left_residual + right_residual, 
                          left_count + right_count, sigma, omega, random);
  }

  // Compute log-likelihood for the proposed split
  double log_lik_new = scale_mixture.LogLikelihood(p_node->GetParameters(), 
        global_parameters, left_residual + right_residual, 
        left_count + right_count, sigma);

  // Compute log prior density at proposed parameter values
  double prior_new = scale_mixture.LogPrior(p_node->GetParameters(), global_parameters, sigma, omega);

  // Compute proposed density at current parameter values
  double proposed_density_new = scale_mixture.LogProposeDensity(p_node->GetParameters(), 
        global_parameters, left_residual + right_residual, 
        left_count + right_count, sigma, omega);

  // Probability of a grow move in the pruned tree. Pruning the root gives a
  // stump, which can only grow.
  double grow_prob = (p_node->GetParent() == nullptr) ? 1.0 : tree_prior.p_GROW;

  // Compute the move ratio and tree ratio for the pruning operation. The reverse
  // grow move selects a leaf of the pruned tree, which has one leaf less.
  size_t number_of_nogs = tree.NumberOfNogs();
  size_t number_of_leaves = tree.NumberOfLeaves() - 1;

  double log_move_ratio = -LogMoveRatio(number_of_nogs, number_of_leaves, 
                                         tree_prior.p_PRUNE, grow_prob);
  double log_tree_ratio = LogTreeRatio_PRUNE(p_node, tree_prior, cutpoints);

  // Calculate the acceptance ratio (alpha)
  double log_alpha = log_move_ratio + log_tree_ratio + log_lik_new + 
                     prior_new - proposed_density_new - 
                     (log_lik_current + prior_current - proposed_density_current);
  log_alpha = std::min(0.0, log_alpha); // Ensure log_alpha does not exceed 0

  // Perform the Metropolis-Hastings acceptance step
  if (log(random.uniform()) < log_alpha) {
    variable_inclusion_count[p_node->GetSplitVar()]--;
    tree.KillChildren(p_node); // Remove the children of the pruned node
    return true;  // Pruning accepted
  } else {
    return false; // Pruning rejected
  }
}


bool RJ_Change(Tree& tree, Cutpoints& cutpoints, Data& data, TreePrior& tree_prior, 
               const double& sigma, const double& omega, std::vector<size_t>& variable_inclusion_count, 
               std::vector<double>& variable_inclusion_prob, const size_t& delayed_proposal,
               ScaleMixture& scale_mixture, Random& random) {

  // Collect all NOG nodes (non-terminal nodes)
  std::vector<Tree*> nog_nodes;
  tree.CollectNogs(nog_nodes);

  // Randomly select one NOG node to change its split variable and cut value
  size_t c_node_id = floor(random.uniform() * nog_nodes.size());
  Tree* c_node = nog_nodes[c_node_id];

  // Compute sufficient statistics for the current child nodes of the selected node
  double count_left_current, count_right_current; // Effective counts in child nodes
  double residual_left_current, residual_right_current; // Weighted sums at child nodes
  SufficientStatistics(tree, c_node->GetLeft(), c_node->GetRight(),
                       cutpoints, data, count_left_current,
                       residual_left_current, count_right_current,
                       residual_right_current);

  // Retrieve global parameters from the tree
  Parameters global_parameters = tree.GetParameters();

  // Compute log-likelihood for the current split
  double log_lik_current = scale_mixture.LogLikelihood(c_node->GetLeft()->GetParameters(),
        global_parameters, residual_left_current, count_left_current, sigma) +
        scale_mixture.LogLikelihood(c_node->GetRight()->GetParameters(),
        global_parameters, residual_right_current, count_right_current, sigma);

  // Compute log prior density at current parameter values
  double prior_current = scale_mixture.LogPrior(c_node->GetLeft()->GetParameters(),
        global_parameters, sigma, omega) + scale_mixture.LogPrior(c_node->GetRight()->GetParameters(),
        global_parameters, sigma, omega);

  // Compute log density at current parameter values
  double proposed_density_current = scale_mixture.LogProposeDensity(c_node->GetLeft()->GetParameters(),
        global_parameters, residual_left_current, count_left_current, sigma, omega) +
        scale_mixture.LogProposeDensity(c_node->GetRight()->GetParameters(),
        global_parameters, residual_right_current, count_right_current, sigma, omega);

  // Select all variables that can be split and draw a new variable to split on
  std::vector<size_t> variables;
  GetSplittableVariables(*c_node, cutpoints, variables);
  random.SetInclusionWeights(variable_inclusion_prob);
  size_t proposed_split_var = random.discrete(); // Draw new split variable

  // Draw a cut value for the proposed splitting variable
  size_t proposed_cut_val;
  int lower_bound_index = 0;
  int upper_bound_index = cutpoints.values[proposed_split_var].size() - 1;

  // Check if the selected variable can be split
  if (!std::binary_search(variables.begin(), variables.end(), proposed_split_var)) {
    proposed_cut_val = c_node->FindSameCut(proposed_split_var);
  } else {
    c_node->PossibleCuts(proposed_split_var, &lower_bound_index, &upper_bound_index);
    proposed_cut_val = lower_bound_index +
                       floor(random.uniform() * (upper_bound_index - lower_bound_index + 1));
  }

  // Compute sufficient statistics for the proposed split
  double count_left_proposed, count_right_proposed; // Effective counts for proposed nodes
  double residual_left_proposed, residual_right_proposed; // Weighted sums for proposed nodes
  size_t n_left_proposed, n_right_proposed; // Numbers of observations in the proposed nodes
  SufficientStatistics(tree, c_node, proposed_split_var, proposed_cut_val,
                       cutpoints, data, count_left_proposed,
                       residual_left_proposed, count_right_proposed,
                       residual_right_proposed,
                       &n_left_proposed, &n_right_proposed);

  // Minimum node size, in observations, as in the grow move. Without it a
  // change could leave a leaf with fewer than five observations, which the grow
  // move can never make; the two moves would then not target the same trees.
  // A variable without a cutpoint left at this node gets the cut of an
  // ancestor, so one child is empty: that proposal is rejected here as well.
  if ((n_left_proposed < 5) || (n_right_proposed < 5)) return false;

  // Tree prior: a child that can split before the change and not after it, or
  // the reverse
  double log_tree_ratio = LogTreeRatio_CHANGE(
      c_node, tree_prior, cutpoints, variables.size() > 1,
      static_cast<int>(proposed_cut_val), lower_bound_index, upper_bound_index);

  // Initialize parameters for the proposed child nodes
  Parameters par_left(global_parameters), par_right(global_parameters);
  for (size_t p = 0; p < delayed_proposal; p++) {
    scale_mixture.Propose(par_left, global_parameters, residual_left_proposed, 
                          count_left_proposed, sigma, omega, random);
    scale_mixture.Propose(par_right, global_parameters, residual_right_proposed, 
                          count_right_proposed, sigma, omega, random);
  }

  // Compute log-likelihood for the proposed split
  double log_lik_new = scale_mixture.LogLikelihood(par_left, global_parameters, 
        residual_left_proposed, count_left_proposed, sigma) + 
        scale_mixture.LogLikelihood(par_right, global_parameters, 
        residual_right_proposed, count_right_proposed, sigma);

  // Compute log prior density at proposed parameter values
  double prior_new = scale_mixture.LogPrior(par_left, global_parameters, sigma, omega) + 
                     scale_mixture.LogPrior(par_right, global_parameters, sigma, omega);

  // Compute proposed density at current parameter values
  double proposed_density_new = scale_mixture.LogProposeDensity(par_left, 
        global_parameters, residual_left_proposed, count_left_proposed, sigma, omega) + 
        scale_mixture.LogProposeDensity(par_right, global_parameters, 
        residual_right_proposed, count_right_proposed, sigma, omega);

  // Calculate the acceptance ratio (alpha) for the Metropolis-Hastings step
  double log_alpha = log_tree_ratio +
                     log_lik_new + prior_new - proposed_density_new -
                     (log_lik_current + prior_current - proposed_density_current);
  log_alpha = std::min(0.0, log_alpha); // Ensure log_alpha does not exceed 0

  // Perform the Metropolis-Hastings acceptance step
  if (log(random.uniform()) < log_alpha) {
    // If accepted, update the tree with new parameters
    variable_inclusion_count[c_node->GetSplitVar()]--;
    variable_inclusion_count[proposed_split_var]++;
    c_node->SetSplitVar(proposed_split_var);
    c_node->SetCutVal(proposed_cut_val);
    c_node->GetLeft()->SetParameters(par_left); // Update left child parameters
    c_node->GetRight()->SetParameters(par_right); // Update right child parameters
    return true; // Change accepted
  } else {
    return false; // Change rejected
  }
}


//                                            //
// Wrapper of tree moves and reversible jumps //
//                                            //


bool ReversibleJump(Tree& tree, Cutpoints& cutpoints, Data& data, 
                    TreePrior& tree_prior, const double& sigma, const double& omega, 
                    std::vector<size_t>& nodes, 
                    std::vector<double>& variable_inclusion_prob, 
                    const size_t& delayed_proposal,
                    bool reversible_jump, ScaleMixture& scale_mixture, 
                    Random& random) {

  // Set the probabilities for each action: grow, prune, change
  double prob_GROW = tree_prior.p_GROW;
  double prob_PRUNE = tree_prior.p_PRUNE;
  double U;

  // If using Reversible Jump MCMC
  if (reversible_jump) {

    // For a stump (a tree with only one node), we can only grow
    if (tree.TreeSize() == 1) {
      return RJ_Grow(tree, cutpoints, data, tree_prior, sigma, omega, nodes, 
                     variable_inclusion_prob, delayed_proposal, scale_mixture, random);
    } else {
      // Randomly select one of the actions based on the specified probabilities
      U = random.uniform();

      // Attempt to grow the tree
      if (U < prob_GROW) {
        return RJ_Grow(tree, cutpoints, data, tree_prior, sigma, omega, nodes, 
                       variable_inclusion_prob, delayed_proposal, scale_mixture, random);
      } 
      // Attempt to prune the tree
      else if (U < prob_GROW + prob_PRUNE) {
        return RJ_Prune(tree, cutpoints, data, tree_prior, sigma, omega, nodes, 
                        variable_inclusion_prob, delayed_proposal, scale_mixture, random);
      } 
      // Attempt to change the tree
      else {
        return RJ_Change(tree, cutpoints, data, tree_prior, sigma, omega, nodes, 
                         variable_inclusion_prob, delayed_proposal, scale_mixture, random);
      }
    }
  } 
  
  // If not using Reversible Jump MCMC
  else {

    // For a stump, we can only grow
    if (tree.TreeSize() == 1) {
      return Grow(tree, cutpoints, data, tree_prior, sigma, nodes, 
                  variable_inclusion_prob, scale_mixture, random);
    } else {
      // Randomly select one of the actions based on the specified probabilities
      U = random.uniform();

      // Attempt to grow the tree
      if (U < prob_GROW) {
        return Grow(tree, cutpoints, data, tree_prior, sigma, nodes, 
                    variable_inclusion_prob, scale_mixture, random);
      } 
      // Attempt to prune the tree
      else if (U < prob_GROW + prob_PRUNE) {
        return Prune(tree, cutpoints, data, tree_prior, sigma, nodes, 
                     variable_inclusion_prob, scale_mixture, random);
      } 
      // Attempt to change the tree
      else {
        return Change(tree, cutpoints, data, tree_prior, sigma, nodes, 
                      variable_inclusion_prob, scale_mixture, random);
      }
    }
  }
}

