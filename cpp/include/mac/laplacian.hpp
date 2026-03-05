#pragma once

#include "types.hpp"
#include <functional>

namespace mac {

// Build Laplacian from weighted edge list: L = A^T * diag(w) * A
SpMat buildLaplacian(int n_nodes, const EdgeList& edges);

// Build Laplacian with edge weights
SpMat buildLaplacian(int n_nodes, const EdgeList& edges, const Vector& weights);

// Create an efficient Laplacian updater function
// Returns a function that computes L_fixed + sum_i w_i * L_i for candidate edges
class LaplacianUpdater {
public:
    LaplacianUpdater(int n_nodes, const EdgeList& candidate_edges, 
                     const SpMat& L_fixed = SpMat());
    
    // Update Laplacian with new weights: L = L_fixed + sum w[i] * L_candidate[i]
    SpMat operator()(const Vector& weights) const;
    
    int numNodes() const { return n_nodes_; }
    int numEdges() const { return static_cast<int>(edge_templates_.size()); }

private:
    int n_nodes_;
    SpMat L_fixed_;
    std::vector<std::vector<Triplet>> edge_templates_;  // Pre-computed triplets per edge
};

// Build incidence matrix from Laplacian (approximate inverse operation)
SpMat laplacianToIncidence(const SpMat& L);

} // namespace mac
