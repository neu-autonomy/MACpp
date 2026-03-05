#include "mac/rounding.hpp"
#include <algorithm>
#include <numeric>
#include <chrono>

namespace mac {

Vector roundNearest(const Vector& weights, int k) {
    int m = weights.size();
    std::vector<std::pair<double, int>> indexed_weights;
    indexed_weights.reserve(m);
    
    for (int i = 0; i < m; ++i) {
        indexed_weights.emplace_back(weights(i), i);
    }
    
    // Sort by weight descending
    std::sort(indexed_weights.begin(), indexed_weights.end(),
              [](const auto& a, const auto& b) { return a.first > b.first; });
    
    // Select top k
    Vector result = Vector::Zero(m);
    for (int i = 0; i < k && i < m; ++i) {
        result(indexed_weights[i].second) = 1.0;
    }
    
    return result;
}

Vector roundMadow(const Vector& weights, int k, int seed) {
    int m = weights.size();
    Vector result = Vector::Zero(m);
    
    // Generate random u in [0, 1)
    double u;
    if (seed >= 0) {
        std::mt19937 gen(seed);
        std::uniform_real_distribution<> dis(0.0, 1.0);
        u = dis(gen);
    } else {
        auto now = std::chrono::high_resolution_clock::now();
        auto timestamp = now.time_since_epoch().count();
        std::mt19937 gen(timestamp);
        std::uniform_real_distribution<> dis(0.0, 1.0);
        u = dis(gen);
    }
    
    // Compute cumulative sum
    Vector cumsum(m);
    cumsum(0) = weights(0);
    for (int i = 1; i < m; ++i) {
        cumsum(i) = cumsum(i - 1) + weights(i);
    }
    
    // Madow systematic sampling
    for (int i = 0; i < k; ++i) {
        double target = u + i;
        
        // Find index where cumsum crosses target
        for (int j = 0; j < m; ++j) {
            double lower = (j == 0) ? 0.0 : cumsum(j - 1);
            double upper = cumsum(j);
            
            if (lower <= target && target < upper) {
                result(j) = 1.0;
                break;
            }
        }
    }
    
    return result;
}

Vector solveSubsetBoxLP(const Vector& gradient, int k) {
    // max g^T x s.t. 0 <= x <= 1, sum(x) = k
    // Solution: set x_i = 1 for top-k indices by gradient
    return roundNearest(gradient, k);
}

} // namespace mac
