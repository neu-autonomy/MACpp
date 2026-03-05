clear all, close all;
addpath('fw')
addpath('utils')
addpath('utils/rounding/')
addpath('utils/laplacian/')
addpath('utils/solvers/')
addpath('')

%% Read File
data_dir = 'data/sphere/';
path = 'sphere2500.g2o';

% data_dir = 'data/';
% path = 'sphere2500';
% fprintf('Processing: %s\n', path);

% Read g2o file with full measurement data
[odom_edges, lc_edges, num_nodes, vertices, odom_measurements, lc_measurements] = ...
read_g2o_file_full(strcat(data_dir, path));
% [odom_edges, lc_edges, num_nodes] = read_edge_file(strcat(data_dir, path));
total_edges = [odom_edges; lc_edges];


%% Generate MaxST and EffR files
% [backbone_edges, candidate_edges, mst_mask]  = split_mst([total_edges(:,1:2),-total_edges(:,3)], num_nodes);
% maxst_edges = [backbone_edges(:,1:2), -backbone_edges(:,3)];
% 
% [effr_edges_st, ~, effR] = find_spectral_backbone_effR(total_edges, num_nodes, true, false);effr_edges(:, 3) = effR;
% 
% mlds_effr = calc_effR(num_nodes, total_edges, 1);
% 
% % sort maxst_edges by weight
% [~, idx] = sort(maxst_edges(:,3), 'descend');
% maxst_edges = maxst_edges(idx,:);
% % sort effr_edges by weight
% [~, idx] = sort(effr_edges_st(:,3), 'descend');
% effr_edges_st = effr_edges_st(idx,:);
% 
% 
% % sort total_edges by weight
% [~, idx] = sort(total_edges(:,3), 'descend');
% total_edges = total_edges(idx, :);
[odom_edges, lc_edges, effR] = find_spectral_backbone_effR(total_edges, num_nodes, true, false);
% effr_edges(:, 3) = effR;
results_fixed = solve_mac(true, size(lc_edges,1)*0.9, odom_edges, lc_edges, num_nodes, {struct('name', 'Madow Fixed', 'rounding', 'madow')});
