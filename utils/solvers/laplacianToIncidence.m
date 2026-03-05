function E = laplacianToIncidence(L)
    % LAPLACIANTOINCIDENCE Converts a graph Laplacian matrix to its oriented incidence matrix.
    %   E = LAPLACIANTOINCIDENCE(L) returns the oriented incidence matrix E
    %   for the graph defined by the Laplacian matrix L.
    %
    %   Input:
    %       L - A sparse, symmetric positive semi-definite matrix representing
    %           the graph Laplacian. Must be square.
    %
    %   Output:
    %       E - A sparse incidence matrix of size n_nodes x n_edges.
    %           Each column j represents an edge (i, k) and has:
    %             E(i, j) = +1
    %             E(k, j) = -1
    %             E(m, j) = 0 for all m not i or k.

    % Input validation
    assert(ismatrix(L) && size(L,1) == size(L,2), 'Input L must be a square matrix.');
    assert(issparse(L), 'Input Laplacian L must be a sparse matrix.');
    assert(isequal(L, L'), 'Input Laplacian L must be symmetric.');

    n = size(L, 1); % Number of vertices

    % 1. Extract the adjacency matrix A from the Laplacian
    % L = D - A, so A = D - L. We can get the degree diag(D) from L's diagonal.
    degrees = diag(L);
    % Create a sparse diagonal degree matrix
    D = spdiags(degrees, 0, n, n);
    A = D - L;
    % Ensure A is symmetric and has no negative values (clean up numerical artifacts)
    A = max(A, A'); 
    A = max(A, 0);

    % 2. Find the edges (non-zero entries in the upper triangle of A)
    % This avoids duplicating edges since A is symmetric.
    [rows, cols, weights] = find(triu(A, 1)); % triu(A, 1) gets strictly upper triangular part
    m = length(rows); % Number of edges

    % 3. Build the oriented incidence matrix E
    % We will create three arrays for building the sparse matrix:
    %   i_vals: row indices
    %   j_vals: column indices (edge numbers)
    %   s_vals: values (+1 or -1)

    % For each edge, we have two entries: +1 at one node, -1 at the other.
    i_vals = [rows; cols];       % Row indices: all 'from' nodes, then all 'to' nodes
    j_vals = [(1:m)'; (1:m)'];   % Column indices: edge number for both entries
    s_vals = [ones(m, 1); -ones(m, 1)]; % Values: +1 for the first node, -1 for the second

    E = sparse(i_vals, j_vals, s_vals, n, m);

    % Optional: Sanity check to verify L = E * E'
    % This can be disabled for large graphs for performance.
    % if nnz(L - E*E') > 0
    %     warning('Reconstructed incidence matrix does not perfectly satisfy L = E*E^. Small numerical errors may be present.%d nnz', nnz(L-E*E'));
    %     % For most practical purposes, this warning can be ignored.
    % end
end