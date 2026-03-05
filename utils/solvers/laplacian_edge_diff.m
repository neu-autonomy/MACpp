% function delta_w = laplacian_weight_update(L_ref, L_new, edges, n)
% % Compute edge weight updates between two Laplacians using sparse ops
% %
% % Inputs:
% %   L_ref  : reference Laplacian (sparse n x n)
% %   L_new  : updated Laplacian (sparse n x n)
% %   edges  : m x 2 matrix of edge list (each row [i,j], i<j)
% %   n      : number of nodes
% %
% % Output:
% %   delta_w : m x 1 sparse vector of edge weight differences
% 
%     m = size(edges,1);
% 
%     % Build sparse incidence matrix B
%     ii = repelem((1:m)', 2);           % edge indices repeated
%     jj = edges(:);                     % node indices
%     vv = [ones(m,1); -ones(m,1)];      % +1, -1
%     B = sparse(ii, jj, vv, m, n);
% 
%     % Compute edge weights from Laplacians (still sparse)
%     w_ref = 0.5 * diag(B * L_ref * B'); 
%     w_new = 0.5 * diag(B * L_new * B');
% 
%     % Difference
%     delta_w = w_new - w_ref;
% end
% function [delta_w, edges] = laplacian_weight_update(L_ref, L_new, tol)
% % LAPLACIAN_EDGE_WEIGHT_DIFF_SPARSE  Sparse-safe edge weight differences
% %
% % [delta_w, edges] = laplacian_edge_weight_diff_sparse(L_ref, L_new, tol)
% %
% % Inputs:
% %   L_ref  - sparse n x n reference Laplacian
% %   L_new  - sparse n x n updated Laplacian (same node ordering)
% %   tol    - optional numeric tolerance: differences with abs <= tol are set to 0
% %            (default: 1e-12)
% %
% % Outputs:
% %   delta_w - m x 1 vector of weight differences (w_new - w_ref)
% %             Order corresponds to rows of `edges`.
% %   edges   - m x 2 array of node indices [i j] (with i < j) that index entries of delta_w
% %
% % Notes:
% %   - The function assumes the same edge set appears in L_ref and L_new (no new
% %     edges). If L_new has extra nonzeros, a warning is emitted; deltas are
% %     computed only for edges present in L_ref.
% %   - Standard Laplacian convention L(i,j) = -w_ij for i~=j is assumed; the code
% %     detects sign convention from L_ref and uses the appropriate sign flip.
% 
% if nargin < 3 || isempty(tol)
%     tol = 1e-12;
% end
% 
% % Ensure sparse
% if ~issparse(L_ref), L_ref = sparse(L_ref); end
% if ~issparse(L_new), L_new = sparse(L_new); end
% 
% [n1,n2] = size(L_ref);
% [n3,n4] = size(L_new);
% if n1~=n2 || n3~=n4 || n1~=n3
%     error('L_ref and L_new must be square and of the same size.');
% end
% n = n1;
% 
% % Get upper-triangular off-diagonal nonzeros from L_ref (i < j)
% [i, j, vals_ref] = find(triu(L_ref, 1));
% m = numel(vals_ref);
% edges = [i j];
% % i = edges(:,1);
% % j = edges(:,2);
% % Linear indices for quick lookup in L_new
% linIdx = sub2ind([n n], i, j);
% 
% % Values in L_new at same positions (zero if absent)
% vals_new = full(L_new(linIdx));
% 
% % Sign convention detection and convert off-diagonals to positive edge weights
% % (Typical Laplacian has negative off-diagonals -> weight = -L(i,j))
% sref = median(vals_ref);            % robust sign test for reference
% snew = median(vals_new);            % sign test for new (may be zero if all zero)
% 
% if sref < 0
%     w_ref = -vals_ref;
% elseif sref > 0
%     w_ref = vals_ref;
% else
%     % degenerate: reference off-diags are zero or mixed; fall back to abs
%     w_ref = abs(vals_ref);
% end
% 
% if snew < 0
%     w_new = -vals_new;
% elseif snew > 0
%     w_new = vals_new;
% else
%     % If L_new had zeros at these locations, snew==0 is fine; use abs as fallback
%     w_new = abs(vals_new);
% end
% 
% % Compute delta and zero small entries
% delta = w_new - w_ref;
% delta(abs(delta) <= tol) = 0;
% 
% % Warn if L_new has extra edges not present in L_ref
% [i2,j2,~] = find(triu(L_new,1));
% if ~isempty(i2)
%     idx_ref = sub2ind([n n], i, j);
%     idx_new = sub2ind([n n], i2, j2);
%     extra = setdiff(idx_new, idx_ref);
%     if ~isempty(extra)
%         warning('L_new contains %d off-diagonal nonzeros not present in L_ref. Proceeding using edges from L_ref only.', numel(extra));
%     end
% end
% 
% % Return as column vector (sparse if many zeros)
% delta_w = delta(:);
% 
% end
function [delta_w] = laplacian_edge_diff(L_ref, L_new, inds)
%LAPLACIAN_EDGE_DIFF  Compute edge weight differences from two Laplacians.
%
% [delta_w, edges] = laplacian_edge_diff(L_ref, L_new)
%
% Inputs:
%   L_ref  - sparse n x n reference Laplacian
%   L_new  - sparse n x n updated Laplacian (same sparsity pattern, no new edges)
%   inds   - indices of the edges (from sub2ind([n,n],edge_rows, edge_cols))
%
% Outputs:
%   delta_w - m x 1 vector of weight differences (w_new - w_ref)
%   edges   - m x 2 array of node indices [i j], i<j
%
% Notes:
%   Works entirely with sparse operations. Assumes L(i,j) = -w_ij for i≠j.

    if ~issparse(L_ref) || ~issparse(L_new)
        error('Inputs must be sparse Laplacians.');
    end

    n = size(L_ref,1);
    if size(L_ref,2) ~= n || ~isequal(size(L_ref), size(L_new))
        error('Laplacians must be square and same size.');
    end

    % Extract upper-triangular off-diagonal entries from L_ref
    v_ref = L_ref(inds);
    v_new = L_new(inds);
    delta_w = v_ref-v_new;
end
