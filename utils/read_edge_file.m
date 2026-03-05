function [odom_edges, lc_edges, num_nodes] = read_edge_file(path)
    raw_data = readlines(path);
    num_edges = nnz(~cellfun(@isempty, raw_data));
    edge_list = zeros(num_edges,3);
    count = 0;
    num_nodes = 0;
    for i = 1:length(raw_data)
        
        if ~isempty(raw_data{i}) 
            count = count + 1;
            edge = split(raw_data{i});
            head = str2double(edge{1})+1; % +1 is to account for 1s indexing
            tail = str2double(edge{2})+1;
            max_pair = max(head,tail);
            num_nodes = max(num_nodes, max_pair);
            weight = str2double(edge{3});
            edge_list(count, 1) = head;
            edge_list(count,2) = tail;
            edge_list(count,3) = weight;
        end
    end
    assert(count == num_edges, "Something went wrong with counting number of edges");
    [odom_edges, lc_edges] = split_edges(edge_list);
end