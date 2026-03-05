function x = round_mst_madow(mac_weights, k, edge_list, num_nodes, weights)
    % w: relaxed solution in [0,1]^m
    % k: number of edges to keep
    % edge_list: [mx2] 
    % mac_weights: [mx1], assumed to be positive
    % edge_weigths: (optional)
    if isempty(weights)
        weights = mac_weights;
    end
    num_edges = size(mac_weights, 1);
    x = zeros(num_edges, 1);
    Nst = num_nodes - 1;

    if k < Nst
        fprintf("Number of Kept edges less than requirement for MaxST\n")
        fprintf("Falling back to madow rounding\n")
        x = round_madow(mac_weights, k);
    else
        % To find the maximum spanning tree, we find the minimum spanning
        % tree on the graph with negative weights.
        G = graph(edge_list(:,1), edge_list(:,2), -weights);
        T = minspantree(G);
        
        assert(size(T.Edges,1) == Nst, "Minimum Spanning Tree edge count should be num_nodes-1");
        
        maxST_edges = T.Edges.EndNodes;
        
        % Find indices of MST edges in the original edge_list
        maxST_inds = false(num_edges, 1);
        
        % Canonicalize both lists by sorting node pairs
        canonical_edge_list = sort(edge_list, 2);
        canonical_maxST_edges = sort(maxST_edges, 2);
        
        % Use ismember to find matching edges (handles both [u,v] and [v,u])
        [is_mst_edge, loc] = ismember(canonical_maxST_edges, canonical_edge_list, 'rows');
        
        % Ensure all MST edges are found
        if ~all(is_mst_edge)
            error('Could not find all MST edges in original edge list');
        end
        
        maxST_inds(loc) = true;
        
        % Add the maximum spanning tree edges to the solution.
        x(maxST_inds) = 1;
        
        % Create a copy of weights to modify, to avoid altering the original input.
        remaining_weights = mac_weights;
        % Set the weights of the MST edges to 0 so they are not selected again.
        remaining_weights(maxST_inds) = 0;
        % Add the remaining edges with the highest weights.
        num_edges_left_to_add = k - Nst;
        if num_edges_left_to_add > 0
            remaining_weights = remaining_weights * (num_edges_left_to_add / sum(remaining_weights));
            x_to_add = round_madow(remaining_weights, num_edges_left_to_add);
            % x(I) = 1;
            x = x + x_to_add;
        end
        assert(max(x) == 1)
        assert(sum(x) == k)
        % new_edge_list = edge_list(x==1,:);
        % num_conn = max(conncomp(graph(new_edge_list(:,1),new_edge_list(:,2))))
    end

end
