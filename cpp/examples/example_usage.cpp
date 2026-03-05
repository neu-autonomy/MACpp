#include "mac/mac_solver.hpp"
#include <iostream>
#include <iomanip>

using namespace mac;

int main() {
    std::cout << "Maximum Algebraic Connectivity Solver Example\n";
    std::cout << std::string(60, '=') << "\n\n";
    
    // Problem setup: 10-node graph
    int n_nodes = 10;
    int cardinality = 5;  // Select 5 edges
    
    // Fixed edges (e.g., a small base graph)
    EdgeList fixed_edges = {
        {0, 1, 1.0},
        {1, 2, 1.0},
        {2, 3, 1.0}
    };
    
    // Candidate edges (fully connected complement)
    EdgeList candidate_edges;
    for (int i = 0; i < n_nodes; ++i) {
        for (int j = i + 1; j < n_nodes; ++j) {
            // Skip if already in fixed edges
            bool is_fixed = false;
            for (const auto& e : fixed_edges) {
                if ((e.i == i && e.j == j) || (e.i == j && e.j == i)) {
                    is_fixed = true;
                    break;
                }
            }
            if (!is_fixed) {
                candidate_edges.emplace_back(i, j, 1.0 + 0.1 * (i + j));  // Varying weights
            }
        }
    }
    
    std::cout << "Problem size:\n";
    std::cout << "  Nodes: " << n_nodes << "\n";
    std::cout << "  Fixed edges: " << fixed_edges.size() << "\n";
    std::cout << "  Candidate edges: " << candidate_edges.size() << "\n";
    std::cout << "  Cardinality constraint: " << cardinality << "\n\n";
    
    // Create solver
    FiedlerOptions fiedler_opts;
    fiedler_opts.tol = 1e-8;
    fiedler_opts.max_iterations = 300;
    fiedler_opts.use_cholesky = true;
    
    MACSolver solver(fixed_edges, candidate_edges, n_nodes, fiedler_opts);
    
    // Configure Frank-Wolfe
    FrankWolfeOptions fw_opts;
    fw_opts.max_iterations = 50;
    fw_opts.relative_gap_tol = 1e-5;
    fw_opts.verbose = true;
    fw_opts.step_size_rule = FrankWolfeOptions::NAIVE;
    
    // Solve
    std::cout << "Starting optimization...\n\n";
    auto result = solver.solve(cardinality, Vector(), fw_opts);
    
    // Display results
    std::cout << "\n" << std::string(60, '=') << "\n";
    std::cout << "RESULTS\n";
    std::cout << std::string(60, '=') << "\n";
    std::cout << "Final algebraic connectivity: " << result.objective << "\n";
    std::cout << "Iterations: " << result.iterations << "\n";
    std::cout << "Time: " << result.elapsed_time << " seconds\n";
    std::cout << "Converged: " << (result.converged ? "Yes" : "No") << "\n\n";
    
    // Show selected edges
    std::cout << "Selected edges:\n";
    int count = 0;
    for (int i = 0; i < result.x.size(); ++i) {
        if (result.x(i) > 0.5) {
            const auto& edge = candidate_edges[i];
            std::cout << "  (" << edge.i << ", " << edge.j << ") "
                      << "weight=" << edge.weight << "\n";
            count++;
        }
    }
    std::cout << "Total selected: " << count << "\n";
    
    // Demonstrate objective evaluation
    std::cout << "\nVerifying objective: " << solver.evaluateObjective(result.x) << "\n";
    
    return 0;
}
