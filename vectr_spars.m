clear all, close all;
addpath('fw')
addpath('utils')
addpath('utils/rounding/')
addpath('')
%% Read File
data_dir = 'data/short_bridge/';
paths = {'pose_graph_19700101_001041_454.g2o'};


keep_edges_fixed = false;

for path_idx =1:length(paths)
    path = paths{path_idx};    
    [odom_edges, lc_edges, num_nodes, nodes] = read_g2o_file(strcat(data_dir, path));

    results = struct();

    % parameter_sets = {};
    rounder_names = {};
    parameter_sets= {};
    parameter_sets{end+1}= struct('name', 'FW chol shift-invert', 'alg', @frank_wolfe, 'eigsolver', 'krylove-chol', 'rounding', 'madow'); % naieve with krylove (eigs) solver

    for i = 1:length(parameter_sets)
        name = parameter_sets{i}.name;
        name = matlab.lang.makeValidName(name);
        results.(name) = struct('xrounded', {{}}, 'f_round', [],'f_round_eigs', [], 'round_time',[], 'bins', []);
        rounder_names{end+1} = name;
    end 
    results.fw_log = {};
    results.xfw = {};
    results.ufw = [];
    results.f_cost = [];
    pct_min = (num_nodes-1)/ (size(lc_edges,1) + size(odom_edges,1));

    pct_candidates_fixed = [flip(pct_min-logspace(log10(pct_min/50), log10(pct_min-0.1), 5)), linspace(pct_min,1,5)];
    pct_candidates_fixed = linspace(0.95,1.0,2);

    num_to_keep = size(lc_edges,1)-1;
    % pct_candidates_fixed = [num_to_keep/size(lc_edges,1)];
    results_fixed = solve_mac(true, pct_candidates_fixed, odom_edges, lc_edges, num_nodes, parameter_sets);

    results_filename = sprintf('mac_results_%s.mat', path);
    save(fullfile(data_dir, results_filename), 'results_fixed');
    fprintf('Results saved to: %s\n', fullfile(data_dir, results_filename));
end
function f = eval_cost(xfw, odom_edges, lc_edges,mac_def)

    candidate_edges = mac_def.edge_list; % mx2 array of candidatee dge indices, 
    chosen_idx = xfw==1;
    chosen_edges =  candidate_edges(chosen_idx, :);
    chosen_weights = mac_def.weights(chosen_idx);
   
    % num_conneval = max(conncomp(graph(chosen_edges(:,1), chosen_edges(:,2))))
    edge_list = [odom_edges; chosen_edges, chosen_weights];
    f = eval_fiedler(mac_def.num_nodes, edge_list);
end
function f = eval_fiedler(num_nodes, edge_list)
    % total_edge_list -> [row,col,weight];
    L = laplacian_w(num_nodes,edge_list(:,1:2), edge_list(:,3));
    try
        [~,D] = eigs(L, 2, 'smallestabs');
        f = D(2,2);

    catch
         f = 0.0;
    end
end

function bins = find_connected(xfw, mac_def)
    candidate_edges = mac_def.edge_list; % mx2 array of candidatee dge indices, 
    chosen_idx = xfw==1;
    chosen_edges =  candidate_edges(chosen_idx, :);
    
    Laplacian = mac_def.laplacian(xfw);
    A = -(Laplacian - diag(diag(Laplacian)));
    G = graph(A);
    % G = graph(chosen_edges(:,1), chosen_edges(:,2), ones(length(chosen_edges),1));
    bins = conncomp(G,'Type','weak');
end