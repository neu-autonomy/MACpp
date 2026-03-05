function chol_struct = update_chol_from_edges(chol_struct, changed_idx, deltaW_diag, n)
% Update the stored Cholesky factorization using edge weight changes.
% - chol_struct: contains .R (upper chol), .p (perm), .sigma
% - changed_idx: indices of changed edges
% - deltaW_diag: vector of edge weight deltas
% - n: number of vertices

R = chol_struct.R;
p = chol_struct.p;

for k = 1:numel(changed_idx)
    idx = changed_idx(k);
    dw  = deltaW_diag(idx);

    if abs(dw) < 1e-14, continue; end

    % edge incidence: suppose we have edge (i,j)
    edge = chol_struct.edge_list(idx,:);   % store this once in chol_struct
    e = zeros(n,1);
    e(edge(1)) = 1; e(edge(2)) = -1;

    u = sqrt(abs(dw)) * e;

    if dw > 0
        R = sparse(cholupdate(full(R), u(p), '+'));  % permute u consistently
    else
        R = sparse(cholupdate(full(R), u(p), '-'));
    end
end

chol_struct.R = R;
end