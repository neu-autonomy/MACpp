#pragma once

#include "types.hpp"
#include "laplacian.hpp"
#include <Eigen/SparseCholesky>
#include <Eigen/OrderingMethods>

namespace mac {

// Calculate effective resistance for all edges
// Returns EdgeList where each edge has effective resistance as its weight
EdgeList calculateEffectiveResistance(int n_nodes, const EdgeList& edges, int pivot = -1);

EdgeList generateEffR(EdgeList all_edges);

EdgeList generateMaxST(EdgeList all_edges);

void unionSets(std::vector<int>& parent, std::vector<int>& rank,int i, int j);

int find(std::vector<int>& parent, int i);
}
