function [backbone_edges, candidate_edges, mst_mask] = split_mst(edge_list, num_nodes)
    % Fast version using MATLAB's ismember function

    % Create graph and compute MST
    G = graph(edge_list(:,1), edge_list(:,2), edge_list(:,3), num_nodes);
    T = minspantree(G);
    
    % Extract backbone edges
    backbone_edges = [T.Edges.EndNodes, T.Edges.Weight];
    
    % Create sorted edge pairs for comparison
    mst_edges_sorted = sort(backbone_edges(:,1:2), 2);
    all_edges_sorted = sort(edge_list(:,1:2), 2);
    % 
    % Use ismember to find which edges are in MST (much faster)
    [~, mst_indices] = ismember(all_edges_sorted, mst_edges_sorted, 'rows');
    
    % all_edges_sorted = sort(edge_list(:,1:2), 2);

    % Use ismember to find which edges are in MST (much faster)
    % [~, mst_indices] = ismember(edge_list(:,1:2), mst_edges_sorted, 'rows');

    % Candidate edges are those not found in MST
    % candidate_edges = edge_list(mst_indices == 0, :);
    mst_mask = mst_indices > 0;   % <-- logical mask, no zeros
    candidate_edges = edge_list(~mst_mask, :);
end