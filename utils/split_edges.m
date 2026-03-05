function [chain_edges, loop_edges] = split_edges(edge_list)
%%SPLIT_EDGES  [chain_edges, loop_edges] = split_edges(edge_list)
% chain_edges: (nx3) array, where n is the number of chain edges, and idx
% 1,2,3 are the head, tail, and weight of the edge respectively
% loop_edges: (nx3) array, where n is the number of loop edges, and idx
% 1,2,3 are the head, tail, and weight of the edge respectively
    chain_edges = [];
    loop_edges = [];
    for i = 1:length(edge_list)
        id1 = edge_list(i,1);
        id2 = edge_list(i,2);
        if abs(id2 - id1) > 1
            loop_edges = [loop_edges; edge_list(i,:)];
        else
            chain_edges = [chain_edges; edge_list(i,:)];
        end
    end
end
