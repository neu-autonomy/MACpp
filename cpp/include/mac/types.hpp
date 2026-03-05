#pragma once

#include <Eigen/Sparse>
#include <Eigen/Dense>
#include <vector>
#include <memory>
#include <functional>

namespace mac {

// Core types
using SpMat = Eigen::SparseMatrix<double>;
using SpMatRM = Eigen::SparseMatrix<double, Eigen::RowMajor>;
using Vector = Eigen::VectorXd;
using Matrix = Eigen::MatrixXd;
using Triplet = Eigen::Triplet<double>;

// Edge representation
struct Edge {
    int i, j;
    double weight;
    
    Edge(int i_, int j_, double w = 1.0) : i(i_), j(j_), weight(w) {}
    bool operator<(const Edge& other) const {
        return weight < other.weight;
    }
    bool operator>(const Edge& other) const {
        return weight > other.weight;
    }
};

using EdgeList = std::vector<Edge>;

// Optimization result
struct OptimizationResult {
    Vector x;                    // Solution
    double objective;            // Final objective value
    double dual_bound;           // Dual upper bound
    int iterations;              // Number of iterations
    double elapsed_time;         // Wall-clock time (seconds)
    std::vector<double> cost_history;
    std::vector<double> dual_history;
    std::vector<double> gap_history;
    bool converged;
};

// Frank-Wolfe options
struct FrankWolfeOptions {
    int max_iterations = 50;
    double relative_gap_tol = 1e-5;
    double grad_norm_tol = 1e-10;
    bool verbose = false;
    
    // Step size strategy: 0=naive (2/(k+2)), 1=line_search, 2=adaptive
    enum StepSizeRule { NAIVE = 0, LINE_SEARCH = 1, ADAPTIVE = 2 };
    StepSizeRule step_size_rule = NAIVE;
    
    // Line search options
    int max_line_search_iters = 20;
    double line_search_tol = 1e-6;
};

// Fiedler computation options
struct FiedlerOptions {
    double sigma = 1e-8;         // Shift parameter
    int k = 1;                   // Number of eigenvalues
    int subspace_dim = 20;       // Krylov subspace dimension
    double tol = 1e-8;           // Convergence tolerance
    int max_iterations = 300;
    bool use_cholesky = true;    // Use shift-invert with Cholesky
};

// Problem cache for warm-starting
struct ProblemCache {
    Vector x;                    // Previous solution
    Vector fiedler_vec;          // Previous Fiedler vector
    double fiedler_val;          // Previous Fiedler value
    Vector gradient;             // Previous gradient
    std::vector<int> amd_perm;   // AMD permutation for Cholesky
    bool valid = false;
};

} // namespace mac
