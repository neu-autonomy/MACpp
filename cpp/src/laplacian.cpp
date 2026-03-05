#include "mac/laplacian.hpp"
#include <unordered_map>

namespace mac {

// SpMat buildLaplacian(int n_nodes, const EdgeList& edges) {
//     Vector weights = Vector::Ones(edges.size());
//     return buildLaplacian(n_nodes, edges, weights);
// }

// SpMat buildLaplacian(int n_nodes, const EdgeList& edges, const Vector& weights) {
SpMat buildLaplacian(int n_nodes, const EdgeList& edges) {
    std::vector<Triplet> triplets;
    triplets.reserve(4 * edges.size());  // Each edge contributes 4 entries
    
    for (size_t k = 0; k < edges.size(); ++k) {
        int i = edges[k].i;
        int j = edges[k].j;
        double w = edges[k].weight;
        
        // Off-diagonal: -w at (i,j) and (j,i)
        triplets.emplace_back(i, j, -w);
        triplets.emplace_back(j, i, -w);
        
        // Diagonal: +w at (i,i) and (j,j)
        triplets.emplace_back(i, i, w);
        triplets.emplace_back(j, j, w);
    }
    
    SpMat L(n_nodes, n_nodes);
    L.setFromTriplets(triplets.begin(), triplets.end());
    return L;
}

LaplacianUpdater::LaplacianUpdater(int n_nodes, const EdgeList& candidate_edges,
                                   const SpMat& L_fixed)
    : n_nodes_(n_nodes), L_fixed_(L_fixed) {
    
    edge_templates_.reserve(candidate_edges.size());
    
    // Pre-compute triplet pattern for each edge
    for (const auto& edge : candidate_edges) {
        std::vector<Triplet> triplets;
        int i = edge.i;
        int j = edge.j;
        double base_w = edge.weight;
        
        // Pattern: weight will multiply these
        triplets.emplace_back(i, j, -base_w);
        triplets.emplace_back(j, i, -base_w);
        triplets.emplace_back(i, i, base_w);
        triplets.emplace_back(j, j, base_w);
        
        edge_templates_.push_back(std::move(triplets));
    }
}

SpMat LaplacianUpdater::operator()(const Vector& weights) const {
    std::vector<Triplet> all_triplets;
    all_triplets.reserve(4 * weights.size());
    
    // Accumulate weighted edge contributions
    for (int k = 0; k < weights.size(); ++k) {
        if (weights(k) > 1e-12) {  // Skip near-zero weights
            double w = weights(k);
            for (const auto& t : edge_templates_[k]) {
                all_triplets.emplace_back(
                    t.row(), t.col(), w * t.value()
                );
            }
        }
    }
    
    // Build candidate Laplacian
    SpMat L_candidate(n_nodes_, n_nodes_);
    L_candidate.setFromTriplets(all_triplets.begin(), all_triplets.end());
    
    // Combine with fixed
    if (L_fixed_.nonZeros() > 0) {
        return L_fixed_ + L_candidate;
    }
    return L_candidate;
}

SpMat laplacianToIncidence(const SpMat& L) {
    // Approximate reconstruction: find edges from Laplacian structure
    // This is a simplified version - exact reconstruction requires more info
    
    std::vector<Edge> edges;
    for (int k = 0; k < L.outerSize(); ++k) {
        for (SpMat::InnerIterator it(L, k); it; ++it) {
            if (it.row() < it.col() && it.value() < 0) {
                // Off-diagonal negative entry indicates an edge
                edges.emplace_back(it.row(), it.col(), -it.value());
            }
        }
    }
    
    int m = edges.size();
    int n = L.rows();
    std::vector<Triplet> triplets;
    triplets.reserve(2 * m);
    
    for (int k = 0; k < m; ++k) {
        triplets.emplace_back(k, edges[k].i, -1.0);
        triplets.emplace_back(k, edges[k].j, 1.0);
    }
    
    SpMat B(m, n);
    B.setFromTriplets(triplets.begin(), triplets.end());
    return B;
}

} // namespace mac
