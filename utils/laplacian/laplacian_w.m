function L = laplacian_w(n, edges, w)
%LAPLACIAN_W  Build graph Laplacian as A' * diag(w) * A.
%
%   L = laplacian_from_incidence(n, edges, w)
%
%   INPUTS:
%     n     : number of vertices
%     edges : m-by-2 array of undirected edges [i j] (1-based indices)
%     w     : m-by-1 vector of edge weights
%
%   OUTPUT:
%     L     : n-by-n Laplacian matrix (sparse)
%
%   Notes:
%     - For each edge k = (i,j), we arbitrarily orient i->j.
%     - The incidence matrix row has -1 at i and +1 at j.
%     - L = A' * diag(w) * A is symmetric and PSD.
    
    if issparse(edges)
        [i,j] = find(edges);
        m = size(i,1);
    else
        m = size(edges,1);
        i = edges(:,1);
        j = edges(:,2);
    end
    % Build directed incidence matrix A (m-by-n)
    rows = [(1:m)'; (1:m)'];      % row indices
    cols = [i; j];                 % column indices
    vals = [-ones(m,1); ones(m,1)];% -1 at i, +1 at j
    A = sparse(rows, cols, vals, m, n);

    % Construct Laplacian
    L = A' * spdiags(w, 0, m, m) * A;
end
