#pragma once

#include "types.hpp"
#include <random>

namespace mac {

// Round fractional weights to nearest integer solution
// Returns x with sum(x) = k, x_i in {0, 1}
Vector roundNearest(const Vector& weights, int k);

// Madow rounding: systematic sampling for cardinality-constrained rounding
// weights: fractional values to round
// k: cardinality constraint (sum must equal k)
// seed: random seed (use -1 for random)
Vector roundMadow(const Vector& weights, int k, int seed = -1);

// Multi-start Madow rounding with value function optimization
// Tries multiple random seeds and returns best according to value_fn
template<typename ValueFn>
Vector roundMadowMultiStart(const Vector& weights, int k, ValueFn value_fn, 
                            int max_iters = 10, int seed = -1);

// Solve LP: max g^T x s.t. 0 <= x <= 1, sum(x) = k
// This is equivalent to selecting top-k by gradient
Vector solveSubsetBoxLP(const Vector& gradient, int k);

} // namespace mac
