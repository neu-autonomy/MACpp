% function results = solve_mac(keep_edges_fixed, pct_candidates_sweep,odom_edges, lc_edges, num_nodes, parameter_sets)
function results = solve_mac(keep_edges_fixed, num_edges_to_remove_sweep,odom_edges, lc_edges, num_nodes, parameter_sets)

    results = struct();
    names = {};
    for i = 1:length(parameter_sets)
        name = parameter_sets{i}.name;
        name = matlab.lang.makeValidName(name);
        results.(name) = struct('xrounded', {{}},...
                            'f_round',{{}}, ...
                            'f_mean',[],...
                            'f_std',[],...
                            'round_time',{{}}, ...
                            'bins',{{}});
        names{end+1} = name;
    end 
    results.fw_log = {};
    results.xfw = {};
    results.ufw = [];
    results.f_cost = [];
    
    % Initialize edge mapping as cell array (will be populated in the loop)
    results.edge_mapping = {};
    
    %% Create Mac Problem 
    for pct_idx = 1:length(num_edges_to_remove_sweep)
        % pct_candidates = pct_candidates_sweep(pct_idx);
        num_edges_to_remove = num_edges_to_remove_sweep(pct_idx);

        fprintf("removing %.2f candidates ", num_edges_to_remove)
        if keep_edges_fixed
            num_candidate_edges = size(lc_edges,1); % n in the K-choice problem
            num_fixed_edges = size(odom_edges,1);
            num_edges = num_candidate_edges + num_fixed_edges;
            % num_kept_edges = round(pct_candidates * num_candidate_edges); % k in the K-choice problem
            num_kept_edges = num_candidate_edges - num_edges_to_remove;
            odom = sparse(odom_edges(:,1), odom_edges(:,2), odom_edges(:,3));
            lc = sparse(lc_edges(:,1), lc_edges(:,2), lc_edges(:,3));
            % f_cost = @(x, mac_def) eval_cost(x, odom_edges, lc_edges, mac_def);
        else
    
            num_candidate_edges = size(lc_edges,1) + size(odom_edges,1);
            num_fixed_edges = 0;
            % num_kept_edges = round(pct_candidates * num_candidate_edges); % k in the K-choice problem
            num_kept_edges = num_candidate_edges - num_edges_to_remove;
            total_edges = [odom_edges; lc_edges];
            total = sparse(total_edges(:,1), total_edges(:,2), total_edges(:,3));
            odom = [];
            lc = total;
            % f_cost = @(x, mac_def) eval_cost(x, [], [], mac_def);
    
        end
        fprintf("")
        mac_def = MAC(odom,lc, num_nodes);
        % mac_def = MLD(odom,lc, num_nodes);

        % mac_def = MAC([],total, num_nodes);

        % Store edge mapping: vector index -> [from_node, to_node]
        % The vector x0/xfw/xrounded has length num_candidate_edges
        % Each index i corresponds to edge_list(i,:) = [from_node, to_node]
        edge_mapping_current = struct();
        edge_mapping_current.edge_list = mac_def.edge_list;  % [num_candidate_edges x 2] array
        edge_mapping_current.num_candidate_edges = num_candidate_edges;
        edge_mapping_current.num_fixed_edges = num_fixed_edges;
        edge_mapping_current.keep_edges_fixed = keep_edges_fixed;
        
        % For convenience, also store separate arrays for from/to nodes
        edge_mapping_current.from_nodes = mac_def.edge_list(:, 1);
        edge_mapping_current.to_nodes = mac_def.edge_list(:, 2);
        
        % Store original edges information
        if keep_edges_fixed
            edge_mapping_current.fixed_edges = odom_edges(:, 1:2);  % Fixed (odometry) edges
            edge_mapping_current.candidate_edges = lc_edges(:, 1:2);  % Candidate (loop closure) edges
            edge_mapping_current.description = 'Vector indices correspond to loop closure edges only (odometry edges are fixed)';
        else
            edge_mapping_current.candidate_edges = [odom_edges(:, 1:2); lc_edges(:, 1:2)];  % All edges are candidates
            edge_mapping_current.fixed_edges = [];
            edge_mapping_current.description = 'Vector indices correspond to all edges (odometry + loop closures)';
        end

        if keep_edges_fixed
            results.backend_f = mac_def.evaluate_objective(zeros(num_candidate_edges,1));
        end
        
        %% Solve via Frank Wolfe
        fw_params = struct('alg', @frank_wolfe, 'eigsolver', 'krylove-chol');
    
        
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
        [xfw, ufw, logfw] = alg(x0, mac_problem, solve_lp, 'verbose', true, ...
                                                'maxiter', 100, ...
                                                'relative_duality_gap_tol', 1e-4, ...
                                                fw_params);
        results.fw_log{end+1} = logfw;
        results.xfw{end+1} = xfw;
        results.ufw(end+1)= -ufw;
        % results.f_cost(end+1)= f_cost(xfw, mac_def);
        results.f_cost(end+1)= mac_problem(xfw);

        % Store edge mapping for this pct_candidates value
        results.edge_mapping{end+1} = edge_mapping_current;

        % results.ufw(end+1)= -ufw;
    
        %% Run Rounders
        for i = 1:length(parameter_sets)
            rng(0)
            if isfield(parameter_sets{i}, 'rounding')
                rounder = parameter_sets{i}.rounding;
                if strcmp(rounder, 'madow') 
                    roundfun = @(x) round_madow(x, num_kept_edges, [], mac_problem, 1);
                elseif strcmp(rounder, 'random')
                    roundfun = @(x) round_random(x, num_kept_edges);
                elseif strcmp(rounder, 'nearest')
                    roundfun = @(x) round_nearest(x, num_kept_edges);
                 elseif strcmp(rounder, 'mst_madow')
                    wei = [];
                    if isfield(parameter_sets{i}, 'use_original_weight_mst')
                        if parameter_sets{i}.use_original_weight_mst; wei = mac_def.weights; end
                    end
                    if keep_edges_fixed
                        error("TODO for later: implement MST rounding for fixed edges")
                    end
                    % roundfun = @(x) round_mst(x, num_kept_edges, total_edges(:,1:2), num_nodes);
                    roundfun = @(x) round_mst_madow(x, num_kept_edges, mac_def.edge_list, num_nodes,  wei);
                elseif strcmp(rounder, 'mst')
                    wei = [];
                    if isfield(parameter_sets{i}, 'use_original_weight_mst')
                        if parameter_sets{i}.use_original_weight_mst; wei = mac_def.weights; end
                    end
                    if keep_edges_fixed
                        error("TODO for later: implement MST rounding for fixed edges")
                    end
                    % roundfun = @(x) round_mst(x, num_kept_edges, total_edges(:,1:2), num_nodes);
                    roundfun = @(x) round_mst(x, num_kept_edges, mac_def.edge_list, num_nodes, wei);
    
                else
                    error("Rounding not implemented")
                end
            end
     
            name = names{i};
            fprintf("Running Rounding Algorithm %s\n", name)
            xrounded = [];
            f_round_mac = [];

            round_times = [];
            bins = [];
            for l = 1:10
                tic
                xrd = roundfun(xfw);
                round_time = toc;
                bins = [bins, max(find_connected(xrd, mac_def))];

                xrounded = [xrounded, xrd];
                f_round_mac = [f_round_mac, mac_problem(xrd)];
                round_times = [round_times, round_time];
            end
            mean_f_round = mean(f_round_mac);
            std_f_round = std(f_round_mac);
            results.(name).xrounded{end+1} = xrounded;
                % results.(name).f_round(end+1) = f_round;
            results.(name).f_round{end+1} = f_round_mac;
            results.(name).f_mean(end+1) = mean_f_round;
            results.(name).f_std(end+1) = std_f_round;
            results.(name).round_time{end+1} = round_times;
            results.(name).bins{end+1} = bins;
    
        end 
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