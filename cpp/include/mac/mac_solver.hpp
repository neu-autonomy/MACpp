#pragma once

#include "types.hpp"
#include "laplacian.hpp"
#include "fiedler.hpp"
#include "frank_wolfe.hpp"

namespace mac {

// Maximum Algebraic Connectivity solver
class MACSolver {
public:
    // Constructor
    MACSolver(const EdgeList& fixed_edges,
              const EdgeList& candidate_edges,
              int n_nodes,
              const FiedlerOptions& fiedler_opts = FiedlerOptions());
    
    // Solve MAC problem: maximize lambda_2(L(x)) subject to constraints
    // cardinality: select exactly k edges
    // x_init: initial guess (optional, uses uniform if empty)
    OptimizationResult solve(
        int cardinality,
        const Vector& x_init = Vector(),
        const FrankWolfeOptions& fw_opts = FrankWolfeOptions()
    );
    
    // Evaluate objective at point x
    double evaluateObjective(const Vector& x);
    
    // Compute objective and gradient
    std::pair<double, Vector> evaluateWithGradient(const Vector& x);
    
    // Get the combined Laplacian L(x)
    SpMat getLaplacian(const Vector& x) const;
    
    // Access to problem data
    int numNodes() const { return n_nodes_; }
    int numCandidateEdges() const { return static_cast<int>(candidate_edges_.size()); }
    const EdgeList& candidateEdges() const { return candidate_edges_; }
    const Vector& edgeWeights() const { return edge_weights_; }
    
private:
    int n_nodes_;
    SpMat L_fixed_;
    EdgeList candidate_edges_;
    Vector edge_weights_;
    FiedlerOptions fiedler_opts_;
    LaplacianUpdater laplacian_updater_;
    
    // Problem cache for warm-starting
    mutable ProblemCache cache_;
    
    // Minimum weight threshold for active edges
    double min_weight_tol_ = 1e-10;
};

} // namespace mac
