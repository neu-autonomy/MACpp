        clear all, close all;
addpath('fw')
addpath(genpath('utils'))
%% Read File
data_dir = 'data/';
% paths = { 'intel', 'city10000', 'torus3D', 'grid3D','parking-garage',  'sphere2500'};
paths={'intel'};
% paths = {'plaza1', 'mrclam7', 'all_nclt_sessions'};
% paths = {'ais2klinik', 'sphere2500'};
% paths = {'sphere2500'};
% paths = {'single_drone'};
% paths = { 'ais2klinik', ...
%          'all_nclt_sessions', ...
%          'city10000', ...
%          'grid3D', ...
%          'input_INTEL',  ...
%          'intel', ...
%          'mrclam7',...
%          'plaza1', ...
%          'plaza2',...
%          'single_drone',...
%          'sphere2500',...
%          'tiers'
         % };
% paths = { 
    % 'MIT_snl', ...
    %      'intel_snl', ...
    %      'M3500_snl', ...
    %      'city10k_snl', ...
    %      'torus3D_snl',...
    %      'sphere2500_snl',...
    %      'grid3D_snl',...
    %      'smallGrid3D_snl',...
    %      'parking-garage_snl',...
    %     'all_nclt_sessions', ...
    %     'ais2klinik', ...
    %      'city10000', ...
    %      'grid3D', ...
    %      'input_INTEL',  ...
         % 'intel', ...
         % 'mrclam7',...
         % 'plaza1', ...
         % 'plaza2',...
         % 'sphere2500',...
         % 'tiers',...
         %  'single_drone'
         % };


set_weights_to_1 = false;

for path_idx =1:length(paths)
    path = paths{path_idx};   
    fprintf(path+"\n")
    [odom_edges, lc_edges, num_nodes] = read_edge_file(strcat(data_dir, path));
    if set_weights_to_1
        odom_edges(:,3) = 1;
        lc_edges(:,3) = 1;
    end
    edge_list=[odom_edges; lc_edges];
 


    mld_params_fixed = {};
    mld_params_fixed{end+1}= struct('name', 'MLD Madow Fixed', 'rounding', 'madow'); % 

    mac_params_fixed = {};
    mac_params_fixed{end+1}= struct('name', 'MAC Madow Fixed', 'rounding', 'madow'); % naieve with krylove (eigs) solver
    % [V, D] = eigs(L+speye(size(L,1))*1e-6, 10, 'smallestabs');
    % D
    % plot(1:10, diag(D))

    pct_min = (num_nodes-1)/ (size(lc_edges,1) + size(odom_edges,1));

    %% Solve using Fixed
    pct_candidates_fixed = linspace(0.01,1.0,5);
    fprintf("Running MAC w/ odom backbone\n")
    mld_fixed = solve_mld(true, pct_candidates_fixed, odom_edges, lc_edges, num_nodes, mld_params_fixed);
    
    % mac_fixed = solve_mac(true, pct_candidates_fixed, odom_edges, lc_edges, num_nodes, mac_params_fixed);

    %% Plot
    close all
    figure(1)
    grid on 
    hold on

    max_f_round = 0;

    for i = 1:length(mld_params_fixed)
            name = mld_params_fixed{i}.name;
            name = matlab.lang.makeValidName(name);
            f_rounds = -[mld_fixed.(name).f_mean];
            dual_f = mld_fixed.ufw;
            max_f_round = max(max_f_round, max(f_rounds));
            figure(1)
            plot(pct_candidates_fixed*(1-pct_min)+pct_min, f_rounds, 'Marker','+', 'DisplayName', name)
            plot(pct_candidates_fixed*(1-pct_min)+pct_min, dual_f, 'Marker','.', 'DisplayName', 'Dual')

    end
    solve_info_name = sprintf('final_figures/mld_info/%s_info.mat', path);
    % fig_base_name = sprintf('mac_pgo_figs/%s', path);
    % 
    % if set_weights_to_1
    %     solve_info_name = sprintf('mac_pgo_info_unweighted/%s_info.mat', path);
    %     fig_base_name = sprintf('mac_pgo_figs_unweighted/%s', path);
    % end
    save(solve_info_name, 'mld_fixed')
    figure(1)
    xline(pct_min, 'r--', 'LineWidth',2, 'DisplayName', 'pct min')
    ylim([-max_f_round/10,max_f_round*1.10])

    fig1=figure(1);
    if set_weights_to_1
        title(sprintf("%s Cost vs %% Candidates (unweighted)", path))
    else
        title(sprintf("%s Cost vs %% Candidates", path))
    end
    legend('Location','southeast')

    % savefig(fig1, strcat(fig_base_name,'_Cost_vs_pct.fig'))
    % saveas(fig1, strcat(fig_base_name,'_Cost_vs_pct.png'))
    savefig(fig1, strcat(fig_base_name, '_Cost_vs_pct.fig'))


end

function results = solve_mld(keep_edges_fixed, pct_candidates_sweep,odom_edges, lc_edges, num_nodes, parameter_sets)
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
    %% Create Mac Problem 
    for pct_idx = 1:length(pct_candidates_sweep)
        pct_candidates = pct_candidates_sweep(pct_idx);
        fprintf("keeping %.2f candidates ", pct_candidates)
        if keep_edges_fixed
            num_candidate_edges = size(lc_edges,1); % n in the K-choice problem
            num_fixed_edges = size(odom_edges,1);
            num_edges = num_candidate_edges + num_fixed_edges;
            num_kept_edges = round(pct_candidates * num_candidate_edges); % k in the K-choice problem
            odom = sparse(odom_edges(:,1), odom_edges(:,2), odom_edges(:,3));
            lc = sparse(lc_edges(:,1), lc_edges(:,2), lc_edges(:,3));
            % f_cost = @(x, mac_def) eval_cost(x, odom_edges, lc_edges, mac_def);
        else
    
            num_candidate_edges = size(lc_edges,1) + size(odom_edges,1);
            num_fixed_edges = 0;
            num_kept_edges = round(pct_candidates * num_candidate_edges); % k in the K-choice problem
            total_edges = [odom_edges; lc_edges];
            total = sparse(total_edges(:,1), total_edges(:,2), total_edges(:,3));
            odom = [];
            lc = total;
            % f_cost = @(x, mac_def) eval_cost(x, [], [], mac_def);
    
        end
        fprintf("")
        mac_def = MLD(odom,lc, num_nodes);

        if keep_edges_fixed
            results.backend_f = mac_def.evaluate_objective(zeros(num_candidate_edges,1));
        end
        
        %% Solve via Frank Wolfe
        fw_params = struct('alg', @frank_wolfe, 'd_solver', 'chol');
    
        
        cache =struct('Q', []);
        % Solve with frank wolfe
        if isfield(fw_params, 'd_solver')
            d_solver = fw_params.d_solver;
            mac_problem = mac_def.create_problem(cache, true, d_solver);
            fw_params = rmfield(fw_params, 'd_solver');
        end
        x0 = ones(num_candidate_edges,1)* num_kept_edges / num_candidate_edges; % Initial guess
        solve_lp = @(g) solve_subset_box_lp(-1*g, int32(num_kept_edges));
        alg = fw_params.alg;
        fw_params = rmfield(fw_params, {'alg'});
        [xfw, ufw, logfw] = alg(x0, mac_problem, solve_lp, 'verbose', true, ...
                                                'maxiter', 100, ...
                                                'relative_duality_gap_tol', 0, ...
                                                fw_params);
        results.fw_log{end+1} = logfw;
        results.xfw{end+1} = xfw;
        results.ufw(end+1)= -ufw;
        % results.f_cost(end+1)= f_cost(xfw, mac_def);
        results.f_cost(end+1)= mac_problem(xfw);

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
    % bins = conncomp(G,'Type','weak');
    bins = conncomp(G);

end