
function [backbone_edges, candidate_edges] = find_spectral_backbone(edge_list, num_nodes)
    %%% 1. Compute the Fiedler vector of the full graph
    L = laplacian_w(num_nodes, edge_list, edge_list(:,3));
    [v, ~] = eigs(L, 2, 'smallestabs');
    fiedler_vector = v(:,2);
    % 
    % pvec = amd(L );
    % [rows,cols] = find(L );
    % try
    %     R = chol(L(pvec,pvec), 'upper');
    % catch
    %     % small regularization if needed
    %     epsreg = 1e-3 * speye(n);
    %     R = chol(L(pvec,pvec) + epsreg(pvec,pvec), 'upper');
    % end
    % Rinv = solve_with_chol(R, pvec, eye(size(R)));
    
    % 2. Find the edge whose nodes have the largest difference in the Fiedler vector
    % These edges are the "bottlenecks" or "bridges" between clusters
    edge_importance = zeros(size(edge_list,1), 1);
    for i = 1:size(edge_list,1)
        node_i = edge_list(i,1);
        node_j = edge_list(i,2);
        edge_importance(i) = edge_list(i,3) * norm(fiedler_vector(node_i) - fiedler_vector(node_j));
    end
    
    % 3. Use these scores to build a maximum spanning tree
    % G = graph(edge_list(:,1), edge_list(:,2), edge_importance);
    % T = minspantree(G, 'Type', 'max');
    % backbone_edges = T.Edges.EndNodes;
    % [backbone_edges, candidate_edges]  = split_mst([edge_list(:,1:2), -edge_importance], num_nodes);
    [~, ~, mst_mask] = split_mst([edge_list(:,1:2), -edge_importance], num_nodes);

    %%% 4. Reconstruct backbone and candidates using *original* weights
    backbone_edges  = edge_list(mst_mask, :);
    candidate_edges = edge_list(~mst_mask, :);
end

