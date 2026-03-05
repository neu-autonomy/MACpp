#include "mac/backbone.hpp"
#include <iostream>
#include <Eigen/OrderingMethods>

namespace mac {

// Calculate effective resistance for all edges
// Based on the MATLAB code provided
// std::vector<double> calculateEffectiveResistance(int n_nodes, const EdgeList& edges, int pivot) {
// EdgeList calculateEffectiveResistance(int n_nodes, const EdgeList& edges, int pivot) {
EdgeList calculateEffectiveResistance(int n_nodes, const EdgeList& edges, int pivot) {
    int n = n_nodes;
    int m = edges.size();
    int ng;
    
    // Build full Laplacian L_x
    SpMat L_x = buildLaplacian(n, edges);
    SpMat Lg;
    std::vector<Triplet> triplets;

    // Remove pivot row/col to get grounded Laplacian
    // keep_idx = [1:pivot-1, pivot+1:n]
    if (pivot >= 0) {
        ng = n-1;
        std::vector<int> keep_idx;
        Lg.resize(ng, ng);
        keep_idx.reserve(ng);
        for (int i = 0; i < n; ++i) {
            if (i != pivot) {
                keep_idx.push_back(i);
            }
        }
    
        // Extract Lg = L_x(keep_idx, keep_idx)
        for (int k = 0; k < L_x.outerSize(); ++k) {
            for (SpMat::InnerIterator it(L_x, k); it; ++it) {
                int row = it.row();
                int col = it.col();
            
                // Check if both row and col are in keep_idx
                auto row_it = std::find(keep_idx.begin(), keep_idx.end(), row);
                auto col_it = std::find(keep_idx.begin(), keep_idx.end(), col);
            
                if (row_it != keep_idx.end() && col_it != keep_idx.end()) {
                    int new_row = std::distance(keep_idx.begin(), row_it);
                    int new_col = std::distance(keep_idx.begin(), col_it);
                    triplets.emplace_back(new_row, new_col, it.value());
                }
            }
        }
        Lg.setFromTriplets(triplets.begin(), triplets.end());
    }
    else {
        ng = n;
        Lg.resize(ng, ng);
        Lg = L_x;
    }
    
    // Factor with AMD permutation and Cholesky
    Eigen::SimplicialLLT<SpMat, Eigen::Lower, Eigen::AMDOrdering<int>> chol;
    chol.compute(Lg);
    
    if (chol.info() != Eigen::Success) {
        std::cerr << "Cholesky factorization failed, adding regularization.\n";
        // Add regularization: Lg = Lg + 1e-6*I
        SpMat I(ng, ng);
        I.setIdentity();
        Lg = Lg + 1e-6 * I;
        chol.compute(Lg);
        
        if (chol.info() != Eigen::Success) {
            std::cerr << "Cholesky factorization still failed after regularization!\n";
            return EdgeList(); // Return empty EdgeList on failure
        }
    }
    
    // Build incidence matrix D (ng x m)
    // D is (n-1) x m where each column corresponds to an edge
    SpMat D(ng, m);
    std::vector<Triplet> d_triplets;
    d_triplets.reserve(2 * m);
    
    if (pivot >= 0) {
        // With pivot: create reduced incidence matrix
        for (int e = 0; e < m; ++e) {
            int i = edges[e].i;
            int j = edges[e].j;
            
            // If i != pivot, add +1 to appropriate row
            if (i != pivot) {
                int row = i;
                if (i > pivot) row = row - 1; // shift down if after pivot
                d_triplets.emplace_back(row, e, 1.0);
            }
            
            // If j != pivot, add -1 to appropriate row
            if (j != pivot) {
                int row = j;
                if (j > pivot) row = row - 1; // shift down if after pivot
                d_triplets.emplace_back(row, e, -1.0);
            }
        }
    } else {
        // No pivot: create full incidence matrix
        for (int e = 0; e < m; ++e) {
            int i = edges[e].i;
            int j = edges[e].j;
            
            // Standard incidence matrix: +1 at source, -1 at destination
            d_triplets.emplace_back(i, e, 1.0);
            d_triplets.emplace_back(j, e, -1.0);
        }
    }
    D.setFromTriplets(d_triplets.begin(), d_triplets.end());
    
    // Solve Lg^{-1} * D (multi-RHS system)
    // X = Lg \ D
    Eigen::MatrixXd D_dense = Eigen::MatrixXd(D);
    Eigen::MatrixXd X = chol.solve(D_dense);
    
    if (chol.info() != Eigen::Success) {
        std::cerr << "Solve failed!\n";
        return EdgeList(); // Return empty EdgeList on failure
    }
    
    // Effective resistances for each edge: grad = sum(D .* X, 1)'
    // This computes the element-wise product of D and X, then sums along columns
    EdgeList eff_edges;
    eff_edges.reserve(m);
    for (int e = 0; e < m; ++e) {
        double sum = 0.0;
        for (int row = 0; row < ng; ++row) {
            sum += D.coeff(row, e) * X(row, e);
        }
        // Create edge with same nodes but effective resistance as weight
        eff_edges.push_back({edges[e].i, edges[e].j, sum});
    }
    
    return eff_edges;
}

EdgeList generateEffR(EdgeList all_edges) {
    // Returns a spanning tree constructed from the effective resistance metric
    
    // Determine number of nodes
    int n_nodes = 0;
    for (const auto& edge : all_edges) {
        n_nodes = std::max(n_nodes, std::max(edge.i, edge.j));
    }
    n_nodes++; // since vertices are 0-indexed
    
    // Calculate effective resistance for all edges at once
    // This returns an EdgeList where each edge has effective resistance as its weight
    
    // Find a pivot node that is not connected to any edge
    // This avoids the sign issue with edges connected to the pivot
    
    
    EdgeList eff_edges = calculateEffectiveResistance(n_nodes, all_edges);
    
    // Pass the EdgeList with effective resistance weights to generateMaxST
    // Since we want minimum resistance (i.e., maximum spanning tree on resistances)
    return generateMaxST(eff_edges);
}


EdgeList generateMaxST(EdgeList all_edges) {
    // Returns a maximum spanning tree constructed from the edge weights (uses kruskal's algorithm)
    // sort edges by weight in descending order
    std::sort(all_edges.begin(), all_edges.end(), [](const Edge& a, const
    Edge& b) {
            return a.weight > b.weight;
        });

    int numVertices = 0;
    for (const auto& e : all_edges) {
        numVertices = std::max(numVertices, std::max(e.i, e.j));
    }
    numVertices++; // since vertices are 0-indexed
    EdgeList mst;
    std::vector<int> parent(numVertices);
    std::vector<int> rank(numVertices, 0);

    for (int i = 0; i < numVertices; ++i) {
        parent[i] = i;
    }
    for (const auto& e : all_edges) {
        if (find(parent, e.i) != find(parent, e.j)) {
            mst.push_back(e);
            unionSets(parent, rank, e.i, e.j);
        }
    }
    return mst;
}


void unionSets(std::vector<int>& parent,
               std::vector<int>& rank,
               int i, int j) {

    int root_i = find(parent, i);
    int root_j = find(parent, j);

    if (root_i == root_j)
        return;

    if (rank[root_i] < rank[root_j]) {
        parent[root_i] = root_j;
    } else if (rank[root_i] > rank[root_j]) {
        parent[root_j] = root_i;
    } else {
        parent[root_j] = root_i;
        rank[root_i]++;
    }
}


int find(std::vector<int>& parent, int i) {

    if (parent[i] != i) {
        parent[i] = find(parent, parent[i]);
    }
    return parent[i];
}
}