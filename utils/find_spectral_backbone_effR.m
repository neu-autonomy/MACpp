
function [backbone_edges, candidate_edges, edge_importance] = find_spectral_backbone_effR(edge_list, num_nodes, maxst, weighted)
    %%% 1. Compute the Fiedler vector of the full graph
    if nargin < 3
        maxst=true;
    end
    if nargin < 4
        weighted = true;
    end
    L = laplacian_w(num_nodes, edge_list, edge_list(:,3));
    n = size(L,1);
    pvec = amd(L );
    % pvec = 1:n;
    [rows,cols] = find(L );
    try
        R = chol(L(pvec,pvec), 'upper');
    catch
        % small regularization if needed
        fprintf("regularizaiton required")
        epsreg = 1e-12 * speye(n);
        R = chol(L(pvec,pvec) + epsreg(pvec,pvec), 'upper');
    end

    %% 2. TODO Calculate EFfective resistance
 edge_importance = zeros(size(edge_list, 1), 1);
    
    % Precompute R^{-T} for the standard basis vectors
    % For efficiency, we'll compute the action of R^{-T} on each basis vector
    R_invT_basis = zeros(n, n);
    for i = 1:n
        e_i = zeros(n, 1);
        e_i(i) = 1;
        R_invT_basis(:, i) = solve_with_chol(R, pvec, e_i); % R^{-T} e_i
    end
    
    % Now compute effective resistance * weight for each edge: w * ||R^{-T}(e_i - e_j)||²
    for idx = 1:size(edge_list, 1)
        node_i = edge_list(idx, 1);
        node_j = edge_list(idx, 2);
        
        % Get R^{-T} for the two nodes
        v_i = R_invT_basis(:, node_i);
        v_j = R_invT_basis(:, node_j);
        eff_R = v_i(node_i) - 2*v_i(node_j) + v_j(node_j);

        % Compute effective resistance
        weight = 1;
        if weighted
            weight = edge_list(idx,3)*edge_list(idx,3);
            % weight = edge_list(idx,3);

        end
        % edge_importance(idx) = edge_l ist(idx,3) * diff' * diff;
        % edge_importance(idx) = weight*diff' * diff;
        edge_importance(idx) = weight * eff_R;

    end
    %%
    if maxst
        [~, ~, mst_mask] = split_mst([edge_list(:,1:2), -edge_importance], num_nodes);
    else
        [~, ~, mst_mask] = split_mst([edge_list(:,1:2), edge_importance], num_nodes);

    end
    %%% 4. Reconstruct backbone and candidates using *original* weights
    backbone_edges  = edge_list(mst_mask, :);
    backbone_edges(:,3) = edge_importance(mst_mask); %% TODO REmove this;

    candidate_edges = edge_list(~mst_mask, :);
    edge_importance = edge_importance(mst_mask);
    %%
    %%% 3. Use these scores to build a maximum spanning tree
    % [backbone_edges, candidate_edges, inds] = split_mst([edge_list(:,1:2), -edge_importance], num_nodes);
    % 
    % % Remove the effective resistance weight from the output
    % 
    % % [backbone_edges, candidate_edges]  = split_mst([edge_list, -edge_importance], num_nodes);
    % backbone_inds = find(inds);
    % all_edges_sorted = sort(edge_list, 2);
    % 
    % backbone_edges(:,3) = all_edges_sorted(backbone_inds,3);
    % cand_inds = find(inds==0);
    % candidate_edges(:,3) = all_edges_sorted(cand_inds,3);
    % 
    % % backbone_mask = (inds > 0);
    % % backbone_edges = edge_list(backbone_mask, :);
    % % 
    % % % Candidate edges are those where mst_indices == 0
    % % candidate_edges = edge_list(~backbone_mask, :);
end


% function x = solve_with_chol(R, pvec, b)
% % Solve A x = b given A(p,p) = R' * R (R upper from chol)
% n = length(b);
% bp = b(pvec);
% yp = R' \ bp;
% xp = R \ yp;
% x = zeros(n,1);
% x(pvec) = xp;
% end
function x = solve_with_chol(R, pvec, b)

x = zeros(length(b),1);
x(pvec) = R \ (R' \ b(pvec));

end