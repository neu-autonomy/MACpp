function results = solve_mac_mac(solve_only_backbone_size, pct_candidates_sweep,odom_edges, lc_edges, num_nodes, parameter_sets)
    results = struct();
    results.fw_log = {};
    results.xfw = {};
    results.ufw = [];
    results.f_cost = [];
    %% Create Mac Problem for solving for backbone
    total_edges = [odom_edges; lc_edges];
    total = sparse(total_edges(:,1), total_edges(:,2), total_edges(:,3));
    mac_def = MAC([],total, num_nodes);
    fw_params = struct('alg', @frank_wolfe, 'eigsolver', 'krylove-chol');
    cache =struct('Q', []);
    % Solve with frank wolfe
    if isfield(fw_params, 'eigsolver')
        eigsolver = fw_params.eigsolver;
        mac_problem = mac_def.create_problem(cache, true, eigsolver);
        fw_params = rmfield(fw_params, 'eigsolver');
    end
    x0 = ones(size(total_edges,1),1) ; % Initial guess
    if ~solve_only_backbone_size
        solve_lp = @(g) solve_subset_box_lp(-1*g, int32(size(total_edges,1)));
        alg = fw_params.alg;
        fw_params = rmfield(fw_params, {'alg'});
        [xfw, ufw, logfw] = alg(x0, mac_problem, solve_lp, 'verbose', false, ...
                                                'maxiter', 300, ...
                                                'relative_duality_gap_tol', 1e-8, ...
                                                fw_params);
    else
        solve_lp = @(g) solve_subset_box_lp(-1*g, int32(size(num_nodes-1,1)));
        alg = fw_params.alg;
        fw_params = rmfield(fw_params, {'alg'});
        [xfw, ufw, logfw] = alg(x0, mac_problem, solve_lp, 'verbose', false, ...
                                                'maxiter', 300, ...
                                                'relative_duality_gap_tol', 1e-8, ...
                                                fw_params);
    end
    xrounded = get_backbone(xfw, mac_def.edge_list, num_nodes, mac_def.weights);
    assert(mac_problem(xrounded) < 0);
    results.backbone_unrounded_f = mac_problem(xfw);
    results.backbone_rounded_f = mac_problem(xrounded);
    
    % create backbone_edges from xrounded
    backbone_edge_indices = find(xrounded);
    backbone_edges = [mac_def.edge_list(backbone_edge_indices,:), mac_def.weights(backbone_edge_indices)];

    % check that backbone is connected
    backbone = laplacian_w(num_nodes, backbone_edges(:,1:2), backbone_edges(:,3));
    backboneA = diag(diag(backbone)) - backbone;
    assert(max(conncomp(graph(backboneA))) == 1);

    % create free edges from xrounded
    free_edge_indices = find(   1-xrounded);
    free_edges = [mac_def.edge_list(free_edge_indices,:), mac_def.weights(free_edge_indices)];

    % backbone = sparse(backbone_edges(:,1), backbone_edges(:,2), backbone_edges(:,3));
    % free = sparse(free_edges(:,1), free_edges(:,2), free_edges(:,3));
    % mac_def = MAC(backbone,free, num_nodes);
    mac_results = solve_mac(true, pct_candidates_sweep, backbone_edges, free_edges, num_nodes, parameter_sets);
    names = {};
    for i = 1:length(parameter_sets)
        name = parameter_sets{i}.name;
        name = matlab.lang.makeValidName(name);
        % results.(name) = struct('xrounded', {{}}, 'f_round', [],'f_round_eigs', [], 'round_time',[], 'bins', []);
        results.(name) = mac_results.(name);
        names{end+1} = name;
    end 
    results.fw_log = mac_results.fw_log;
    results.xfw = mac_results.xfw;
    results.ufw = mac_results.ufw;
    results.f_cost = mac_results.f_cost;
    % num_candidate_edges = size(lc_edges,1); % n in the K-choice problem
    % num_fixed_edges = size(odom_edges,1);
    % num_edges = num_candidate_edges + num_fixed_edges;
    % for pct_idx = 1:length(pct_candidates_sweep)
    %     pct_candidates = pct_candidates_sweep(pct_idx);
    %     num_kept_edges = round(pct_candidates * num_candidate_edges); % k in the K-choice problem
        
    %     %% Solve via Frank Wolfe
    %     fw_params = struct('alg', @frank_wolfe, 'eigsolver', 'krylove-chol');
        
    %     cache =struct('Q', []);
    %     % Solve with frank wolfe
    %     if isfield(fw_params, 'eigsolver')
    %         eigsolver = fw_params.eigsolver;
    %         mac_problem = mac_def.create_problem(cache, true, eigsolver);
    %         fw_params = rmfield(fw_params, 'eigsolver');
    %     end
    %     x0 = ones(num_candidate_edges,1)* num_kept_edges / num_candidate_edges; % Initial guess
    %     solve_lp = @(g) solve_subset_box_lp(-1*g, int32(num_kept_edges));
    %     alg = fw_params.alg;
    %     fw_params = rmfield(fw_params, {'alg'});
    %     [xfw, ufw, logfw] = alg(x0, mac_problem, solve_lp, 'verbose', false, ...
    %                                             'maxiter', 100, ...
    %                                             'relative_duality_gap_tol', 1e-8, ...
    %                                             fw_params);
    %     results.fw_log{end+1} = logfw;
    %     results.xfw{end+1} = xfw;
    %     results.ufw(end+1)= -ufw;
    %     % results.f_cost(end+1)= f_cost(xfw, mac_def);
    %     results.f_cost(end+1)= mac_problem(xfw);

    %     % results.ufw(end+1)= -ufw;
    
    %     %% Run Rounders
    %     for i = 1:length(parameter_sets)
    %         rng(0)
    %         if isfield(parameter_sets{i}, 'rounding')
    %             rounder = parameter_sets{i}.rounding;
    %             if strcmp(rounder, 'madow') 
    %                 roundfun = @(x) round_madow(x, num_kept_edges, 2002, mac_problem, 1);
    %             elseif strcmp(rounder, 'random')
    %                 roundfun = @(x) round_random(x, num_kept_edges);
    %             elseif strcmp(rounder, 'nearest')
    %                 roundfun = @(x) round_nearest(x, num_kept_edges);
    %             elseif strcmp(rounder, 'mst')
    %                 error("TODO for later: implement MST rounding for fixed edges")
                    
    %             else
    %                 error("Rounding not implemented")
    %             end
    %         end
     
    %         name = names{i};
    %         fprintf("Running Rounding Algorithm %s\n", name)
    %         tic
    %         xrounded = roundfun(xfw);
    %         % f_round_mac = mac_def.evaluate_objective(xrounded);
    %         f_round_mac = mac_problem(xrounded);
    %         % f_round_eigs = f_cost(xrounded,  mac_def);
    
    %         round_time = toc;
    
    %         bins = find_connected(xrounded, mac_def);
    %         results.(name).xrounded{end+1} = xrounded;
    %             % results.(name).f_round(end+1) = f_round;
    %         results.(name).f_round(end+1) = f_round_mac;
    %         % results.(name).f_round_eigs(end+1) = f_round_eigs;
    %         results.(name).round_time(end+1) = round_time;
    %         results.(name).bins(end+1) = max(bins);
    
    %     end 
    % end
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
