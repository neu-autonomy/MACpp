clear all, close all;
addpath('fw')
addpath('utils')
addpath('utils/rounding/')
addpath('')
%% Read File
data_dir = 'data/';
% paths = { 'plaza2','grid3D','input_INTEL',  'single_drone', 'tiers'};
path = 'fgsmall';

% pct_candidates_sweep = 0.2:0.2:1.0;
% pct_candidates_sweep = [0.0];

% pct_candidates_sweep = [0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9,0.9999, 1.0];
pct_candidates  = 0.9;

keep_edges_fixed = false;


[odom_edges, lc_edges, num_nodes] = read_edge_file(strcat(data_dir, path));

num_candidate_edges = size(lc_edges,1) + size(odom_edges,1);
total_edges = [odom_edges; lc_edges];
total = sparse(total_edges(:,1), total_edges(:,2), total_edges(:,3));

odom = [];
lc = total;
mac_def = MAC(odom,lc, num_nodes);

xfw = ones(num_candidate_edges,1);
xfw(end) = 0.0;
L_mac = mac_def.laplacian(xfw);

candidate_edges = mac_def.edge_list; % mx2 array of candidatee dge indices, 
chosen_idx = xfw>0;
chosen_edges =  candidate_edges(chosen_idx, :);
chosen_weights = mac_def.weights(chosen_idx);
edge_list = [[]; chosen_edges, chosen_weights];
L_gt = laplacian_w(num_nodes,edge_list(:,1:2), edge_list(:,3));


function f = eval_cost(xfw, odom_edges, lc_edges,mac_def)
    % total_edges = [odom_edges;lc_edges];% m x 3 of [row,col,weight]

    candidate_edges = mac_def.edge_list; % mx2 array of candidatee dge indices, 
    chosen_idx = xfw>0;
    chosen_edges =  candidate_edges(chosen_idx, :);
    chosen_weights = mac_def.weights(chosen_idx);
   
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
