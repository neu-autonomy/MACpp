// Cross-check of the C++ MAC building blocks (cpp/) on an "i j w" edge list:
// fixed edges are consecutive poses (|i-j| == 1, as utils/split_edges.m), the
// rest are candidates; keep a fraction of them with naive Frank-Wolfe.
//
// The objective is assembled here rather than through mac::MACSolver, because
// MACSolver (cpp/src/mac_solver.cpp, upstream commit a93ece9) never adds the
// fixed-edge Laplacian (laplacian_updater_ is built without L_fixed_) and
// multiplies each candidate weight twice (x_k * w_k times a template that
// already holds w_k). This driver uses the library's LaplacianUpdater (with
// L_fixed and unit templates), computeFiedlerShiftInvert (Algorithm 2),
// FrankWolfe and solveSubsetBoxLP.
//
// Usage: intel_mac_cpp <edges.txt> [fraction=0.2] [iterations=45]
#include "mac/mac.hpp"
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>

int main(int argc, char** argv) {
    if (argc < 2) {
        std::cerr << "Usage: " << argv[0] << " <edges.txt> [fraction] [iterations]\n";
        return 2;
    }
    const double fraction = argc > 2 ? std::atof(argv[2]) : 0.2;
    const int iterations = argc > 3 ? std::atoi(argv[3]) : 45;

    std::ifstream in(argv[1]);
    if (!in) {
        std::cerr << "Cannot open " << argv[1] << "\n";
        return 2;
    }
    mac::EdgeList fixed, candidates;
    int i = 0, j = 0, n_nodes = 0;
    double w = 0.0;
    while (in >> i >> j >> w) {
        (std::abs(i - j) == 1 ? fixed : candidates).emplace_back(i, j, w);
        n_nodes = std::max(n_nodes, std::max(i, j) + 1);
    }
    const int m = static_cast<int>(candidates.size());
    const int cardinality = static_cast<int>(std::lround(fraction * m));

    mac::EdgeList unit_candidates;
    mac::Vector weights(m);
    for (int k = 0; k < m; ++k) {
        unit_candidates.emplace_back(candidates[k].i, candidates[k].j, 1.0);
        weights(k) = candidates[k].weight;
    }
    const mac::SpMat L_fixed = mac::buildLaplacian(n_nodes, fixed);
    const mac::LaplacianUpdater laplacian(n_nodes, unit_candidates, L_fixed);

    mac::FiedlerOptions fiedler_opts;
    fiedler_opts.use_cholesky = true;
    mac::Vector warm;
    std::vector<int> amd_perm;
    bool failed = false;
    auto fiedler = [&](const mac::Vector& x) {
        mac::FiedlerPair p = mac::computeFiedlerShiftInvert(
            laplacian(x.cwiseProduct(weights)), fiedler_opts, warm, amd_perm);
        if (!p.success) {
            failed = true;
        }
        return p;
    };
    mac::ProblemFn problem = [&](const mac::Vector& x) {
        mac::FiedlerPair p = fiedler(x);
        mac::Vector grad = mac::Vector::Zero(m);
        if (p.success) {
            warm = p.vector;
            amd_perm = p.amd_perm;
            for (int k = 0; k < m; ++k) {
                const double d = p.vector(candidates[k].i) - p.vector(candidates[k].j);
                grad(k) = weights(k) * d * d;
            }
        }
        return std::make_pair(p.success ? p.value : 0.0, grad);
    };
    mac::LPSolverFn lp = [cardinality](const mac::Vector& g) {
        return mac::solveSubsetBoxLP(g, cardinality);
    };

    mac::FrankWolfeOptions fw_opts;
    fw_opts.max_iterations = iterations;
    fw_opts.relative_gap_tol = 0.0;
    fw_opts.step_size_rule = mac::FrankWolfeOptions::NAIVE;

    const mac::Vector x0 = mac::Vector::Constant(m, static_cast<double>(cardinality) / m);
    const auto start = std::chrono::steady_clock::now();
    const mac::OptimizationResult result = mac::FrankWolfe(fw_opts).solve(x0, problem, lp);
    const std::chrono::duration<double> elapsed = std::chrono::steady_clock::now() - start;
    const mac::FiedlerPair final_pair = fiedler(result.x);

    std::cout << "[cpp] nodes=" << n_nodes << " fixed=" << fixed.size()
              << " candidates=" << m << " keep=" << cardinality << "\n";
    std::cout << "[cpp] Naive iters=" << result.iterations << " cum_time=" << elapsed.count()
              << " s lambda2=" << final_pair.value
              << (failed ? " (a Fiedler solve failed)" : "") << "\n";
    return failed ? 1 : 0;
}
