#include "mac/mac.hpp"
#include <iostream>
#include <chrono>
#include <iomanip>
#include <random>
#include <set>

using namespace mac;

struct BenchmarkResult {
    std::string name;
    double time_seconds;
    double objective;
    int iterations;
};

EdgeList generateRandomGraph(int n_nodes, int n_edges, EdgeList edges, int seed = 42) {
    std::mt19937 gen(seed);
    std::uniform_real_distribution<> weight_dist(0.5, 2.0);
    std::uniform_int_distribution<> node_dist(0, n_nodes - 1);
    
    std::set<std::pair<int, int>> added;
    // if edges is not empty, add them to the set
    EdgeList result;
    
    for (const auto& e : edges) {
        added.insert({e.i, e.j});
    }

    while (result.size() < static_cast<size_t>(n_edges)) {
        int i = node_dist(gen);
        int j = node_dist(gen);
        if (i >= j) continue;

        // avoid duplicates 
        if (added.find({i, j}) == added.end()) {
            result.emplace_back(i, j, weight_dist(gen));
            added.insert({i, j});
        }
    }
    
    return edges;
}

EdgeList generateBackbone(int n_nodes, int n_edges, int seed = 42) {
    std::mt19937 gen(seed);
    EdgeList edges;
    std::uniform_real_distribution<> weight_dist(0.5, 2.0);
    for (int i = 0; i < n_nodes - 1; ++i) {
        edges.emplace_back(i, i + 1, weight_dist(gen));
    }

    // if we want more edges than n_nodes - 1, add random edges
    if (n_edges > n_nodes - 1) {
        while (edges.size() < static_cast<size_t>(n_edges)) {
             std::uniform_int_distribution<> node_dist(0, n_nodes - 1);
            int i = node_dist(gen);
            int j = node_dist(gen);
            if (i >= j) continue;
            edges.emplace_back(i, j, weight_dist(gen));
        }
    }
    return edges;
}

BenchmarkResult runBenchmark(const std::string& name, int n_nodes, 
                             int n_candidates, int cardinality) {
    std::cout << "\n" << std::string(70, '=') << "\n";
    std::cout << "Benchmark: " << name << "\n";
    std::cout << std::string(70, '=') << "\n";
    std::cout << "  Nodes: " << n_nodes << "\n";
    std::cout << "  Fixed edges: " << n_nodes << "\n";
    std::cout << "  Candidate edges: " << n_candidates << "\n";
    std::cout << "  Cardinality: " << cardinality << "\n\n";
    
    // Generate problem
    // auto fixed = generateRandomGraph(n_nodes, n_fixed, 42);
    auto fixed = generateBackbone(n_nodes, n_nodes, 42);
    auto candidates = generateRandomGraph(n_nodes, n_candidates, fixed, 123);
    
    // Setup solver
    FiedlerOptions fiedler_opts;
    fiedler_opts.use_cholesky = true;
    fiedler_opts.tol = 1e-8;
    
    MACSolver solver(fixed, candidates, n_nodes, fiedler_opts);
    
    FrankWolfeOptions fw_opts;
    fw_opts.max_iterations = 100;
    fw_opts.relative_gap_tol = 1e-3;
    fw_opts.verbose = false;
    fw_opts.step_size_rule = FrankWolfeOptions::NAIVE;
    
    // Warm-up run
    solver.solve(cardinality, Vector(), fw_opts);
    
    // Timed run
    auto start = std::chrono::high_resolution_clock::now();
    auto result = solver.solve(cardinality, Vector(), fw_opts);
    auto end = std::chrono::high_resolution_clock::now();
    
    std::chrono::duration<double> elapsed = end - start;
    
    BenchmarkResult bench;
    bench.name = name;
    bench.time_seconds = elapsed.count();
    bench.objective = result.objective;
    bench.iterations = result.iterations;
    
    std::cout << "Results:\n";
    std::cout << "  Time: " << bench.time_seconds << " s\n";
    std::cout << "  Objective: " << bench.objective << "\n";
    std::cout << "  Iterations: " << bench.iterations << "\n";
    std::cout << "  Time/iteration: " 
              << (bench.time_seconds / bench.iterations * 1000) << " ms\n";
    
    return bench;
}

int main() {
    std::cout << "\n";
    std::cout << R"(
    ███╗   ███╗ █████╗  ██████╗    ███████╗ ██████╗ ██╗     ██╗   ██╗███████╗██████╗ 
    ████╗ ████║██╔══██╗██╔════╝    ██╔════╝██╔═══██╗██║     ██║   ██║██╔════╝██╔══██╗
    ██╔████╔██║███████║██║         ███████╗██║   ██║██║     ██║   ██║█████╗  ██████╔╝
    ██║╚██╔╝██║██╔══██║██║         ╚════██║██║   ██║██║     ╚██╗ ██╔╝██╔══╝  ██╔══██╗
    ██║ ╚═╝ ██║██║  ██║╚██████╗    ███████║╚██████╔╝███████╗ ╚████╔╝ ███████╗██║  ██║
    ╚═╝     ╚═╝╚═╝  ╚═╝ ╚═════╝    ╚══════╝ ╚═════╝ ╚══════╝  ╚═══╝  ╚══════╝╚═╝  ╚═╝
    )" << "\n";
    std::cout << "Performance Benchmark Suite\n";
    std::cout << "Version " << mac::version() << "\n\n";
    
    std::vector<BenchmarkResult> results;
    
    // Small problem
    results.push_back(runBenchmark("Small (10 nodes)", 10, 30, 5));
    
    // Medium problem
    results.push_back(runBenchmark("Medium (50 nodes)", 50, 200, 20));
    
    // Large problem
    results.push_back(runBenchmark("Large (100 nodes)", 100, 500, 50));
    
    // Very large problem
    results.push_back(runBenchmark("Very Large (200 nodes)", 200, 1000, 100));
    
    // Summary table
    std::cout << "\n" << std::string(70, '=') << "\n";
    std::cout << "SUMMARY\n";
    std::cout << std::string(70, '=') << "\n";
    std::cout << std::left << std::setw(25) << "Benchmark"
              << std::right << std::setw(12) << "Time (s)"
              << std::setw(12) << "Iterations"
              << std::setw(15) << "ms/iter"
              << std::setw(12) << "Objective" << "\n";
    std::cout << std::string(70, '-') << "\n";
    
    for (const auto& r : results) {
        std::cout << std::left << std::setw(25) << r.name
                  << std::right << std::setw(12) << std::fixed << std::setprecision(3) 
                  << r.time_seconds
                  << std::setw(12) << r.iterations
                  << std::setw(15) << std::fixed << std::setprecision(2)
                  << (r.time_seconds / r.iterations * 1000)
                  << std::setw(12) << std::fixed << std::setprecision(6)
                  << r.objective << "\n";
    }
    std::cout << std::string(70, '=') << "\n";
    
    std::cout << "\nPerformance characteristics:\n";
    std::cout << "  - Shift-invert Cholesky factorization\n";
    std::cout << "  - Sparse matrix operations (Eigen)\n";
    std::cout << "  - AMD permutation for fill-reduction\n";
    std::cout << "  - Warm-starting with cached Fiedler vectors\n";
    
    #ifdef _OPENMP
    std::cout << "  - OpenMP parallelization: ENABLED\n";
    #else
    std::cout << "  - OpenMP parallelization: DISABLED\n";
    #endif
    
    std::cout << "\n";
    return 0;
}
