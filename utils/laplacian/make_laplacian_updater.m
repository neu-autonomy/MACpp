function updateL = make_laplacian_updater(n, edges)
%MAKE_LAPLACIAN_UPDATER  Precompute a fast updater for a fixed-edge Laplacian.
%   updateL = make_laplacian_updater(n, edges)
%   INPUTS:
%     n      : number of vertices
%     edges  : m-by-2 int array, each row [i j] (1-based, i~=j), undirected
%   OUTPUT:
%     updateL: handle so that L = updateL(w) returns the n-by-n sparse Laplacian
%              for the given m-by-1 weights w (nonnegative or general).
%
%   Performance notes:
%   - Fixed sparsity pattern is preallocated once.
%   - Subsequent calls do O(m) numeric work, no pattern rebuilds.
%   - Diagonal is updated via a single sparse matvec.
%
%   Example:
%       n = 5; edges = [1 2; 2 3; 2 4; 4 5];
%       upd = make_laplacian_updater(n, edges);
%       w = [1; 2; 3; 4];
%       L = upd(w);

    % sanitize and get edge endpoints
    i = edges(:,1); j = edges(:,2);
    assert(isinteger(i) || isfloat(i), 'edges must be numeric'); %#ok<*ISMT>
    m = numel(i);
    assert(size(edges,2)==2, 'edges must be m-by-2');
    assert(all(i>=1 & i<=n), 'edge i endpoints out of range')
    assert(all(j>=1 & j<=n), 'edge j endpoints out of range')
    assert(all(i~=j), 'edge endpoints equal');

    % Ensure undirected symmetry (we’ll write both (i,j) and (j,i))
    i = i(:); j = j(:);

    % Precompute:
    % 1) A sparse "shell" L with the desired nonzero pattern (2m off-diag + n diag).
    Ipat = [i; j; (1:n)'];
    Jpat = [j; i; (1:n)'];
    L = sparse(Ipat, Jpat, 0, n, n, 2*m + n);  % all zeros but pattern fixed

    % 2) Linear indices for the off-diagonals where each w_e maps to two entries:
    p_off = [ sub2ind([n,n], i, j) ; sub2ind([n,n], j, i) ];

    % 3) Indices for the diagonal
    p_diag = 1:n+1:n*n;  % linear indices of diag entries

    % 4) Unsigned incidence transpose S = B_u^T (n-by-m), so S*w are the diag sums
    %    Column e has ones at rows i and j (endpoints of edge e).
    S = sparse([i; j], [ (1:m)'; (1:m)' ], 1, n, m, 2*m);

    % Capture working vectors once to reduce repeated allocations (optional micro-opt):
    w2 = zeros(2*m,1);  % will hold [-w; -w] without realloc
    dw = zeros(n,1);    % will hold S*w

    function Lout = updateLFunc(w)
        % Validate size quickly (no heavy checks for speed)
        % Expect w as m-by-1 (double or single)
        % Off-diagonals: -w on (i,j) and (j,i)
        w2(1:m)   = -w;
        w2(m+1:end) = -w;
        L(p_off) = w2;

        % Diagonals: degree sums via S*w
        % (This is a single sparse matvec with fixed pattern.)
        dw = S * w;
        L(p_diag) = dw;

        % Return (copy-on-write)—pattern is unchanged, only numeric values updated.
        Lout = L;
    end

    % Expose the updater handle
    updateL = @updateLFunc;
end
