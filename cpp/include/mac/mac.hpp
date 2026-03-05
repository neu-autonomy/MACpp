#pragma once

// Main convenience header - includes all MAC solver components

#include "mac/types.hpp"
#include "mac/laplacian.hpp"
#include "mac/fiedler.hpp"
#include "mac/rounding.hpp"
#include "mac/frank_wolfe.hpp"
#include "mac/mac_solver.hpp"
#include "mac/backbone.hpp"

/**
 * @file mac.hpp
 * @brief Main include file for the MAC Solver library
 * 
 * Maximum Algebraic Connectivity (MAC) Solver
 * ============================================
 * 
 * High-performance C++ library for optimizing graph algebraic connectivity
 * using Frank-Wolfe methods with sparse matrix operations.
 * 
 * Example Usage:
 * @code
 * #include "mac/mac.hpp"
 * 
 * using namespace mac;
 * 
 * int main() {
 *     EdgeList fixed = {{0, 1, 1.0}};
 *     EdgeList candidates = {{1, 2, 1.0}, {0, 2, 1.0}};
 *     
 *     MACSolver solver(fixed, candidates, 3);
 *     auto result = solver.solve(1);  // Select 1 edge
 *     
 *     std::cout << "Connectivity: " << result.objective << std::endl;
 *     return 0;
 * }
 * @endcode
 * 
 * Key Features:
 * - Sparse matrix operations via Eigen
 * - Fast Fiedler vector computation (shift-invert + Cholesky)
 * - Frank-Wolfe optimization with warm-starting
 * - Multiple step size strategies
 * - OpenMP parallelization support
 * 
 * Performance: 10-50x faster than MATLAB for large graphs
 */

namespace mac {

/**
 * @brief Library version information
 */
constexpr int VERSION_MAJOR = 1;
constexpr int VERSION_MINOR = 0;
constexpr int VERSION_PATCH = 0;

/**
 * @brief Get version string
 */
inline std::string version() {
    return std::to_string(VERSION_MAJOR) + "." + 
           std::to_string(VERSION_MINOR) + "." + 
           std::to_string(VERSION_PATCH);
}

} // namespace mac
