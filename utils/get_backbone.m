function x = get_backbone(mac_weights, edge_list, num_nodes, weights)
%     num_edges = size(mac_weights, 1);
%     x = zeros(num_edges, 1);
%     Nst = num_nodes - 1;
%     G = graph(edge_list(:,1), edge_list(:,2), -mac_weights);
%     T = minspantree(G);
% 
%     assert(size(T.Edges,1) == Nst, "Minimum Spanning Tree edge count should be num_nodes-1");
% 
%     maxST_edges = T.Edges.EndNodes;
% 
%     % Find indices of MST edges in the original edge_list
%     maxST_inds = false(num_edges, 1);
% 
%     % Canonicalize both lists by sorting node pairs
%     canonical_edge_list = sort(edge_list, 2);
%     canonical_maxST_edges = sort(maxST_edges, 2);
% 
%     % Use ismember to find matching edges (handles both [u,v] and [v,u])
%     [is_mst_edge, loc] = ismember(canonical_maxST_edges, canonical_edge_list, 'rows');
% 
%     % Ensure all MST edges are found
%     if ~all(is_mst_edge)
%         error('Could not find all MST edges in original edge list');
%     end
% 
%     maxST_inds(loc) = true;
% 
%     % Add the maximum spanning tree edges to the solution.
%     x(maxST_inds) = 1;
% end

 % num_edges = size(mac_weights, 1);
 %    x = zeros(num_edges, 1);
 %    Nst = num_nodes - 1;
 % 
 %    % Create graph and check connectivity
 %    G = graph(edge_list(:,1), edge_list(:,2), -mac_weights);
 % 
 %    % Check if graph is connected
 %    if numel(unique(conncomp(G))) > 1
 %        fprintf("Graph is disconnected. Falling back to madow rounding\n")
 %        x = round_madow(mac_weights, k);
 %        return;
 %    end
 % 
 %    T = minspantree(G);
 % 
 %    % Improved edge matching using graph edge indices
 %    maxST_inds = false(num_edges, 1);
 % 
 %    % Get the actual node pairs from the MST
 %    maxST_edges = T.Edges.EndNodes;
 % 
 %    % Convert both edge lists to canonical form (sorted node pairs)
 %    canonical_edge_list = sort(edge_list, 2);
 %    canonical_maxST_edges = sort(maxST_edges, 2);
 % 
 %    % Use ismembertol for better numerical stability
 %    [is_mst_edge, loc] = ismember(canonical_maxST_edges, canonical_edge_list, 'rows');
 % 
 %    if ~all(is_mst_edge)
 %        % Try alternative matching with tolerance
 %        [is_mst_edge, loc] = ismembertol(canonical_maxST_edges, canonical_edge_list, 1e-10, 'ByRows', true);
 %        if ~all(is_mst_edge)
 %            fprintf("Could not match all MST edges. Found %d/%d. Falling back to madow rounding\n", ...
 %                    sum(is_mst_edge), Nst);
 %            x = round_madow(mac_weights, k);
 %            return;
 %        end
 %    end
 % 
 %    maxST_inds(loc) = true;
 %    x(maxST_inds) = 1;

    if nargin < 4 || isempty(weights)
        weights = mac_weights;
    end
     num_edges = size(mac_weights, 1);
    x = zeros(num_edges, 1);
    Nst = num_nodes - 1; % edges in a spanning tree



    % Ensure nodes are labeled 1:num_nodes (MATLAB graph renumbers otherwise)
    nodes_used = unique(edge_list(:));
    if ~isequal(nodes_used(:), (1:num_nodes)')
        error('edge_list must use contiguous node IDs from 1:num_nodes');
    end

    % Find maximum spanning tree via minimum spanning tree on negated weights
    G = graph(edge_list(:,1), edge_list(:,2), -mac_weights.*weights, num_nodes);
    T = minspantree(G);

    assert(size(T.Edges,1) == Nst, ...
        "Minimum Spanning Tree edge count should be num_nodes-1");

    maxST_edges = T.Edges.EndNodes;

    % Canonicalize both edge sets
    canonical_edge_list = sort(edge_list, 2);
    canonical_maxST_edges = sort(maxST_edges, 2);

    % Build adjacency map from node pairs to edge indices
    adj = sparse(canonical_edge_list(:,1), canonical_edge_list(:,2), ...
                 1:num_edges, num_nodes, num_nodes);
    adj = max(adj, adj'); % undirected

    % Locate MST edges
    maxST_inds = false(num_edges, 1);
    for i = 1:size(canonical_maxST_edges,1)
        u = canonical_maxST_edges(i,1);
        v = canonical_maxST_edges(i,2);
        e_idx = adj(u,v);
        if e_idx == 0
            error('Edge (%d,%d) not found in original edge list', u, v);
        end
        maxST_inds(e_idx) = true;
    end

    % Add MST edges to solution
    x(maxST_inds) = 1;

end