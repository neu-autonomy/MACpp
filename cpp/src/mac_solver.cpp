#include "mac/mac_solver.hpp"
#include "mac/rounding.hpp"
#include <iostream>

namespace mac {

MACSolver::MACSolver(const EdgeList& fixed_edges,
                     const EdgeList& candidate_edges,
                     int n_nodes,
                     const FiedlerOptions& fiedler_opts)
    : n_nodes_(n_nodes),
      candidate_edges_(candidate_edges),
      fiedler_opts_(fiedler_opts),
      laplacian_updater_(n_nodes, candidate_edges) {
    
    // Build fixed Laplacian
    if (!fixed_edges.empty()) {
        L_fixed_ = buildLaplacian(n_nodes, fixed_edges);
    } else {
        L_fixed_ = SpMat(n_nodes, n_nodes);
    }
    
    // Extract candidate edge weights
    edge_weights_ = Vector(candidate_edges.size());
    for (size_t i = 0; i < candidate_edges.size(); ++i) {
        edge_weights_(i) = candidate_edges[i].weight;
    }
    
    // Initialize cache
    cache_.valid = false;
}

SpMat MACSolver::getLaplacian(const Vector& x) const {
    // Find active edges
    Vector active_weights = Vector::Zero(x.size());
    for (int i = 0; i < x.size(); ++i) {
        if (x(i) > min_weight_tol_) {
            active_weights(i) = x(i) * edge_weights_(i);
        }
    }
    
    return laplacian_updater_(active_weights);
}

double MACSolver::evaluateObjective(const Vector& x) {
    SpMat L = getLaplacian(x);
    FiedlerPair result = computeFiedlerShiftInvert(L, fiedler_opts_);
    
    if (!result.success) {
        // Fallback to direct method
        result = computeFiedlerDirect(L, fiedler_opts_);
    }
    
    return result.success ? result.value : 0.0;
}

std::pair<double, Vector> MACSolver::evaluateWithGradient(const Vector& x) {
    // Check cache
    if (cache_.valid && cache_.x.size() == x.size() && (cache_.x - x).norm() < 1e-14) {
        return {cache_.fiedler_val, cache_.gradient};
    }
    
    // Compute Laplacian
    SpMat L = getLaplacian(x);
    
    // Compute Fiedler pair with warm start
    Vector v0 = cache_.valid ? cache_.fiedler_vec : Vector();
    FiedlerPair result = computeFiedlerShiftInvert(L, fiedler_opts_, v0, cache_.amd_perm);
    
    if (!result.success) {
        result = computeFiedlerDirect(L, fiedler_opts_);
        if (!result.success) {
            std::cerr << "Warning: Fiedler computation failed\n";
            return {0.0, Vector::Zero(x.size())};
        }
    }
    
    double f = result.value;
    Vector fiedler_vec = result.vector;
    
    // Compute gradient: grad_k = w_k * (v_i - v_j)^2
    Vector grad = Vector::Zero(candidate_edges_.size());
    
    for (size_t k = 0; k < candidate_edges_.size(); ++k) {
        int i = candidate_edges_[k].i;
        int j = candidate_edges_[k].j;
        double w_k = edge_weights_(k);
        double diff = fiedler_vec(i) - fiedler_vec(j);
        grad(k) = w_k * diff * diff;
    }
    
    // Update cache
    cache_.x = x;
    cache_.fiedler_vec = fiedler_vec;
    cache_.fiedler_val = f;
    cache_.gradient = grad;
    cache_.valid = true;
    cache_.amd_perm = result.amd_perm; 

    return {f, grad};
}

OptimizationResult MACSolver::solve(int cardinality, const Vector& x_init,
                                    const FrankWolfeOptions& fw_opts) {
    int m = candidate_edges_.size();
    
    // Initial guess
    Vector x0;
    if (x_init.size() == m) {
        x0 = x_init;
    } else {
        // Uniform initialization
        x0 = Vector::Constant(m, static_cast<double>(cardinality) / m);
    }
    
    // Create problem function
    ProblemFn problem = [this](const Vector& x) {
        return this->evaluateWithGradient(x);
    };
    
    // Create LP solver for cardinality constraint
    LPSolverFn lp_solver = [cardinality](const Vector& grad) {
        return solveSubsetBoxLP(grad, cardinality);
    };
    
    // Solve with Frank-Wolfe
    FrankWolfe fw(fw_opts);
    OptimizationResult result = fw.solve(x0, problem, lp_solver);
    
    // Round final solution if needed
    // if (std::abs(result.x.sum() - cardinality) > 1e-6) {
    //     result.x = roundNearest(result.x, cardinality);
    //     result.objective = evaluateObjective(result.x);
    // }
    result.x = roundMadow(result.x, cardinality);
    result.objective = evaluateObjective(result.x);
    
    return result;
}

} // namespace mac
