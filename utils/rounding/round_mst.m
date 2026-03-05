% function x = round_mst(mac_weights, k, edge_list, num_nodes)
%     % First finds the max spanning tree given the mac_weights and
%     % edge_list, and then adds the remaining best num_nodes-(k-1) edges
%     % w: relaxed solution in [0,1]^m
%     % k: number of edges to keep
%     % edge_list: [mx2], where m is number of edges, and column 1 and 2 are start and target nodes, respectively 
%     % mac_weights: [mx1], assumed to be positive
% 
%     num_edges = size(mac_weights, 1);
%     x = zeros(num_edges, 1);
%     Nst = num_nodes - 1;
% 
%     if k < Nst
%         fprintf("Number of Kept edges less than requirement for MaxST\n")
%         fprintf("Falling back to madow rounding\n")
%         x = round_madow(mac_weights, k);
%         return;
%     end
% 
%     % Create graph and check connectivity
%     try
%         G = graph(edge_list(:,1), edge_list(:,2), -mac_weights);
% 
%         % Check if graph is connected
%         if numel(unique(conncomp(G))) > 1
%             fprintf("Graph is disconnected. Falling back to madow rounding\n")
%             x = round_madow(mac_weights, k);
%             return;
%         end
% 
%         T = minspantree(G);
% 
%         if size(T.Edges,1) < Nst
%             fprintf("Could not find complete spanning tree. Falling back to madow rounding\n")
%             x = round_madow(mac_weights, k);
%             return;
%         end
% 
%     catch ME
%         fprintf("Error in MST computation: %s. Falling back to madow rounding\n", ME.message)
%         x = round_madow(mac_weights, k);
%         return;
%     end
% 
%     % Improved edge matching using graph edge indices
%     maxST_inds = false(num_edges, 1);
% 
%     % Get the actual node pairs from the MST
%     maxST_edges = T.Edges.EndNodes;
% 
%     % Convert both edge lists to canonical form (sorted node pairs)
%     canonical_edge_list = sort(edge_list, 2);
%     canonical_maxST_edges = sort(maxST_edges, 2);
% 
%     % Use ismembertol for better numerical stability
%     [is_mst_edge, loc] = ismember(canonical_maxST_edges, canonical_edge_list, 'rows');
% 
%     if ~all(is_mst_edge)
%         % Try alternative matching with tolerance
%         [is_mst_edge, loc] = ismembertol(canonical_maxST_edges, canonical_edge_list, 1e-10, 'ByRows', true);
%         if ~all(is_mst_edge)
%             fprintf("Could not match all MST edges. Found %d/%d. Falling back to madow rounding\n", ...
%                     sum(is_mst_edge), Nst);
%             x = round_madow(mac_weights, k);
%             return;
%         end
%     end
% 
%     maxST_inds(loc) = true;
%     x(maxST_inds) = 1;
% 
%     % Add remaining edges with highest weights
%     num_edges_left_to_add = k - Nst;
%     if num_edges_left_to_add > 0
%         % Create mask for non-MST edges
%         non_mst_mask = ~maxST_inds;
%         non_mst_weights = mac_weights;
%         non_mst_weights(maxST_inds) = -Inf; % Set MST edges to negative infinity
% 
%         [~, sorted_inds] = sort(non_mst_weights, 'descend');
%         top_edges = sorted_inds(1:min(num_edges_left_to_add, sum(non_mst_mask)));
%         x(top_edges) = 1;
%     end
% 
%     % Optional: Verify we have exactly k edges
%     if sum(x) ~= k
%         fprintf("Warning: Selected %d edges instead of %d. Adjusting...\n", sum(x), k);
%         % Fallback to ensure exactly k edges
%         x = round_madow(mac_weights, k);
%     end
% end
function x = round_mst(mac_weights, k, edge_list, num_nodes, weights)
    % Rounds a solution by first finding a maximum spanning tree (MaxST),
    % then adding the best remaining edges until k edges are selected.
    %
    % Inputs:
    %   mac_weights : [m x 1] edge weights (assumed positive)
    %   k           : number of edges to keep
    %   edge_list   : [m x 2], each row is (u,v) for an undirected edge
    %   num_nodes   : number of nodes in the graph
    %
    % Output:
    %   x : [m x 1] binary vector indicating chosen edges
    if isempty(weights)
        weights = mac_weights;
    end
    num_edges = size(mac_weights, 1);
    x = zeros(num_edges, 1);
    Nst = num_nodes - 1; % edges in a spanning tree

    if k < Nst
        fprintf("Number of kept edges < requirement for MaxST\n")
        fprintf("Falling back to madow rounding\n")
        x = round_madow(mac_weights, k);
        return;
    end

    % Ensure nodes are labeled 1:num_nodes (MATLAB graph renumbers otherwise)
    nodes_used = unique(edge_list(:));
    if ~isequal(nodes_used(:), (1:num_nodes)')
        error('edge_list must use contiguous node IDs from 1:num_nodes');
    end

    % Find maximum spanning tree via minimum spanning tree on negated weights
    G = graph(edge_list(:,1), edge_list(:,2), -weights, num_nodes);
    T = minspantree(G);

    assert(size(T.Edges,1) == Nst, ...
        "Minimum Spanning Tree edge count should be num_nodes-1");

    maxST_edges = T.Edges.EndNodes;

    % Canonicalize both edge sets
    canonical_edge_list = sort(edge_list, 2);
    canonical_maxST_edges = sort(maxST_edges, 2);

    % % Build adjacency map from node pairs to edge indices
    % adj = sparse(canonical_edge_list(:,1), canonical_edge_list(:,2), ...
    %              1:num_edges, num_nodes, num_nodes);
    % adj = max(adj, adj'); % undirected
    % 
    % % Locate MST edges
    % maxST_inds = false(num_edges, 1);
    % for i = 1:size(canonical_maxST_edges,1)
    %     u = canonical_maxST_edges(i,1);
    %     v = canonical_maxST_edges(i,2);
    %     e_idx = adj(u,v);
    %     if e_idx == 0
    %         error('Edge (%d,%d) not found in original edge list', u, v);
    %     end
    %     maxST_inds(e_idx) = true;
    % end
    % 
    % % Add MST edges to solution
    % x(maxST_inds) = 1;
    [is_mst_edge, loc] = ismember(canonical_maxST_edges, canonical_edge_list, 'rows');
    
    % Ensure all MST edges are found
    if ~all(is_mst_edge)
        error('Could not find all MST edges in original edge list');
    end
    
    maxST_inds(loc) = true;
    % Exclude MST edges from remaining selection
    remaining_weights = mac_weights;
    remaining_weights(maxST_inds) = -inf;
    x(maxST_inds) = 1;

    % Add the highest-weight remaining edges
    num_edges_left_to_add = k - Nst;
    if num_edges_left_to_add > 0
        [~, I] = maxk(remaining_weights, num_edges_left_to_add);
        x(I) = 1;
    end
    assert(max(x) == 1)
    assert(sum(x) == k)
end
