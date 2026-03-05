clear all, close all;
addpath('fw')
addpath(genpath('utils'))
%% Read File
data_dir = 'data/';
paths={
    'bal-93.txt',...
    'Replica-REPoffice1_100.txt',...
    'Replica-REPoffice0_100.txt',...
    'Replica-REProom1_100.txt',...
    'Replica-REProom0_100.txt',...
    'bal-392.txt',...
    'MipNerf-garden.txt',...
    'IMC-gate.txt'
    };
% paths = { 
%         'MIT_snl', ...
%          'intel_snl', ...
%          'M3500_snl', ...
%          'city10k_snl', ...
%          'torus3D_snl',...
%          'sphere2500_snl',...
%          'grid3D_snl',...
%          'smallGrid3D_snl',...
%          'parking-garage_snl',...
%         'all_nclt_sessions', ...
%         'ais2klinik', ...
%          'city10000', ...
%          'intel', ...
%          'plaza1', ...
%          'sphere2500',...
%         % %  'input_INTEL',  ...
%         % %  'grid3D', ...
%         % %  'mrclam7',...
%         % %  'plaza2',...
%         % %  'tiers',...
%         % %   'single_drone'
%          };
pct_candidates = 0.8;
for path_idx =1:length(paths)
    path = paths{path_idx};   
    fprintf(path+"\n")
    raw_data = readlines(strcat(data_dir, path));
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
    G = graph(edge_list(:,1), edge_list(:,2), edge_list(:,3), num_nodes);
    T = minspantree(G);

    negative_edge_list = [edge_list(:,1:2), -1*edge_list(:,3)];
    [odom_edges, lc_edges] = split_mst(negative_edge_list, num_nodes);
    odom_edges(:,3) = -odom_edges(:,3);
    lc_edges(:,3) = -lc_edges(:,3);

    fw_params = struct('alg', @frank_wolfe, 'eigsolver', 'krylove-chol');
    num_candidate_edges = size(lc_edges,1); % n in the K-choice problem
    num_fixed_edges = size(odom_edges,1);
    num_edges = num_candidate_edges + num_fixed_edges;
    num_kept_edges = round(pct_candidates * num_candidate_edges); % k in the K-choice problem
    odom = sparse(odom_edges(:,1), odom_edges(:,2), odom_edges(:,3));
    lc = sparse(lc_edges(:,1), lc_edges(:,2), lc_edges(:,3));
    mac_def = MAC(odom,lc, num_nodes);

    cache =struct('Q', []);
    % Solve with frank wolfe
    if isfield(fw_params, 'eigsolver')
        eigsolver = fw_params.eigsolver;
        mac_problem = mac_def.create_problem(cache, true, eigsolver);
        fw_params = rmfield(fw_params, 'eigsolver');
    end
    x0 = ones(num_candidate_edges,1)* num_kept_edges / num_candidate_edges; % Initial guess
    solve_lp = @(g) solve_subset_box_lp(-1*g, int32(num_kept_edges));
    alg = fw_params.alg;
    fw_params = rmfield(fw_params, {'alg'});
    [xfw, ufw, log] = alg(x0, mac_problem, solve_lp, 'verbose', false, ...
                                            'maxiter', 50, ...
                                            'relative_duality_gap_tol',0.0, ...
                                            fw_params);
    points = log.point;
    L = {};
    fiedler_vec = {};
    fiedler_val = {};
    for j = 1:length(points)
        L{end+1} = mac_def.laplacian(points{j});
        opts.isreal = true;
        [vecs, f_all] = eigs(L{end}, 2, 'smallestabs', opts);
        fvecs = vecs(:,2);
        fval = f_all(2,2);
        fiedler_vec{end+1} = fvecs;
        fiedler_val{end+1} = fval;
    end
    lap_info = struct('L',L,'fiedler_vec',fiedler_vec,'fiedler_val',fiedler_val);
    savefile = sprintf("data/eig_benchmarks/%s_info.mat",path);
    save(savefile,'lap_info');
end