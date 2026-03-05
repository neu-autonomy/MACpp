clear all, close all;
addpath('fw')
addpath('utils')
addpath('utils/rounding/')
addpath('')
%% Read File
data_dir = 'data/';
paths = {'tiers'};


keep_edges_fixed = false;

for path_idx =1:length(paths)
    path = paths{path_idx};    
    [odom_edges, lc_edges, num_nodes] = read_edge_file(strcat(data_dir, path));

    results = struct();

    parameter_sets = {};
    rounder_names = {};
    parameter_sets{end+1}= struct('name', 'MST Madow', 'rounding', 'round_mst'); % naieve with krylove (eigs) solver
    parameter_sets{end+1}= struct('name', 'MST', 'rounding', 'mst'); % naieve with krylove (eigs) solver
    parameter_sets{end+1}= struct('name', 'Madow', 'rounding', 'madow'); % naieve with krylove (eigs) solver
    parameter_sets{end+1}= struct('name', 'Random', 'rounding', 'random'); % naieve with krylove (eigs) solver
    parameter_sets{end+1}= struct('name', 'Nearest', 'rounding', 'nearest'); % naieve with krylove (eigs) solver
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

    pct_candidates_sweep = [flip(pct_min-logspace(log10(pct_min/50), log10(pct_min-0.1), 5)), linspace(pct_min,1,5)];
    for pct_idx = 1:length(pct_candidates_sweep)
        pct_candidates = pct_candidates_sweep(pct_idx);
        fprintf("Solving for Dataset %s with pct_candidates %f\n\n\n", path, pct_candidates)

        %% Create Mac Problem 
        if keep_edges_fixed
            num_candidate_edges = size(lc_edges,1); % n in the K-choice problem
            num_fixed_edges = size(odom_edges,1);
            num_edges = num_candidate_edges + num_fixed_edges;
            num_kept_edges = round(pct_candidates * num_candidate_edges); % k in the K-choice problem
            odom = sparse(odom_edges(:,1), odom_edges(:,2), odom_edges(:,3));
            lc = sparse(lc_edges(:,1), lc_edges(:,2), lc_edges(:,3));
            f_cost = @(x, mac_def) eval_cost(x, odom_edges, lc_edges, mac_def)
        else

            num_candidate_edges = size(lc_edges,1) + size(odom_edges,1);
            num_fixed_edges = 0;
            num_kept_edges = round(pct_candidates * num_candidate_edges); % k in the K-choice problem
            total_edges = [odom_edges; lc_edges];
            total = sparse(total_edges(:,1), total_edges(:,2), total_edges(:,3));
            odom = [];
            lc = total;
            f_cost = @(x, mac_def) eval_cost(x, [], total_edges, mac_def);

        end
        mac_def = MAC(odom,lc, num_nodes);
        % mac_def = MAC([],total, num_nodes);

        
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
                                                'maxiter', 50, ...
                                                'relative_duality_gap_tol', 1e-8, ...
                                                fw_params);
        results.fw_log{end+1} = logfw;
        results.xfw{end+1} = xfw;
        results.ufw(end+1)= -ufw;
        results.f_cost(end+1)= f_cost(xfw, mac_def);
        % results.ufw(end+1)= -ufw;

        %% Run Rounders
        for i = 1:length(parameter_sets)
            rng(0)
            if isfield(parameter_sets{i}, 'rounding')
                rounder = parameter_sets{i}.rounding;
                if strcmp(rounder, 'madow') 
                    roundfun = @(x) round_madow(x, num_kept_edges, 2002, mac_problem, 1);
                elseif strcmp(rounder, 'random')
                    roundfun = @(x) round_random(x, num_kept_edges);
                elseif strcmp(rounder, 'nearest')
                    roundfun = @(x) round_nearest(x, num_kept_edges);
                elseif strcmp(rounder, 'round_mst')
                    if keep_edges_fixed
                        error("TODO for later: implement MST rounding for fixed edges")
                    end
                    % roundfun = @(x) round_mst(x, num_kept_edges, total_edges(:,1:2), num_nodes);
                    roundfun = @(x) round_mst_madow(x, num_kept_edges, mac_def.edge_list, num_nodes);
                elseif strcmp(rounder, 'mst')
                    if keep_edges_fixed
                        error("TODO for later: implement MST rounding for fixed edges")
                    end
                    % roundfun = @(x) round_mst(x, num_kept_edges, total_edges(:,1:2), num_nodes);
                    roundfun = @(x) round_mst(x, num_kept_edges, mac_def.edge_list, num_nodes);

                else
                    error("Rounding not implemented")
                end
            end
     
            name = rounder_names{i};
            fprintf("Running Rounding Algorithm %s\n", name)
            tic
            xrounded = roundfun(xfw);
                        %     f_round = mac_problem(xrounded);

            % if size(xrounded,1) == num_candidate_edges
            %     f_round = mac_problem(xrounded);
            % elseif 
            % else
            %     error('xround shoudld either be the number of candidate edges, or total edges')
            % end
            f_round_mac = mac_def.evaluate_objective(xrounded);
            f_round_eigs = f_cost(xrounded,  mac_def);

            round_time = toc;
 
            bins = find_connected(xrounded, mac_def);
            
            results.(name).xrounded{end+1} = xrounded;
                % results.(name).f_round(end+1) = f_round;
            results.(name).f_round(end+1) = -f_round_mac;
            results.(name).f_round_eigs(end+1) = f_round_eigs;
            results.(name).round_time(end+1) = round_time;
            results.(name).bins(end+1) = max(bins);

        end
    end
    %% Plot
    close all
    figure(1)
    grid on 
    hold on
    figure(2)
    grid on 
    hold on
    figure(3)
    grid on 
    hold on
    max_f_round = 0;
    for i = 1:length(rounder_names)
            name = rounder_names{i};
            xroundeds = [results.(name).xrounded];
            f_rounds = [results.(name).f_round_eigs];
            round_times = [results.(name).round_time];
            bins = [results.(name).bins];
            max_f_round = max(max_f_round, max(f_rounds));
            figure(1)
            plot(pct_candidates_sweep, f_rounds, 'DisplayName', name)

            figure(2)
            plot(pct_candidates_sweep, round_times, 'DisplayName', name)

            figure(3)
            plot(pct_candidates_sweep, bins, 'DisplayName', name)
    end
    figure(1)
    plot(pct_candidates_sweep, results.ufw, 'DisplayName','Dual')
    % plot a line or box at the pct where the number of kept edges (num_candidate_edges*pct) > num_nodes-1
    xline(pct_min, 'r--', 'LineWidth',2, 'DisplayName', 'pct min')
    % ylim([-0.1,max_f_round +0.1])
    ylim( [-max_f_round/10,max_f_round*1.10])

    fig1=figure(1);
    title(sprintf("%s Cost vs %% Candidates", path))
    legend('Location','southwest')
    fig2=figure(2);
    title(sprintf("%s Time vs %% Candidates", path))
    legend('Location','northwest')

    solve_info_name = sprintf('rounder_info/%s.mat', path);
    % save(solve_info_name, 'results', 'logfw')

    fig3=figure(3);
    title(sprintf("%s Num Components vs %% Candidates", path))
    xline(pct_min, 'r--', 'LineWidth',2, 'DisplayName', 'pct min')

    legend('Location','northeast')

    fig_base_name = sprintf('rounder_figs/%s', path);
    % savefig(fig1, strcat(fig_base_name,'_Cost_vs_pct.fig'))
    % saveas(fig1, strcat(fig_base_name,'_Cost_vs_pct.png'))
    % 
    % savefig(fig2, strcat(fig_base_name,'_Time_vs_pct.fig'))
    % saveas(fig2, strcat(fig_base_name,'_Time_vs_pct.png'))
    % 
    % savefig(fig3, strcat(fig_base_name,'_Bins_vs_pct.fig'))
    % saveas(fig3, strcat(fig_base_name,'_Bins_vs_pct.png'))

    % 
    % for k = 1:length(pct_candidates_sweep)
    %     iterations = [results.fw_log{k}.iter];
    %     costs = [results.fw_log{k}.cost];
    %     figure
    %     plot(iterations,costs)
    %     title(sprintf("%s pct %0.2f Cost vs Iteration", path, pct_candidates_sweep(k)))
    % 
    % end
end
figure(1)
figure(2)
%% Plot original
        % close all
        % figure(1)
        % grid on 
        % hold on
        % 
        % figure(2)
        % hold on
        % grid on 
        % 
        % figure(3)
        % hold on
        % grid on 
        % 
        % 
        % 
        % for i = 1:length(solver_names)
        %     name = solver_names{i};
        %     iterations = [results.(name).logfw.iter];
        %     costs = [results.(name).logfw.cost];
        %     times = [results.(name).logfw.time];
        %     duals = [results.(name).logfw.dual];
        %     precond_times = [results.(name).logfw.precond_time];
        %     precond_times = cumsum(precond_times);
        % 
        %     dual_gap =  abs( (duals(2:end)-costs(2:end)) ./ costs(2:end));
        %     figure(1)
        %     plot(iterations, costs, 'DisplayName', name)
        %     figure(2)
        %     plot(iterations(2:end), dual_gap, 'DisplayName',name)
        %     figure(3)
        %     plot(times, costs, 'DisplayName',name)
        % 
        % 
        % 
        % end
        % fig1=figure(1);
        % title(sprintf("%s %0.2f Cost vs Iteration", path, pct_candidates))
        % legend
        % fig2=figure(2);
        % title(sprintf("%s %0.2f Relative Dual Gap vs Iteration", path, pct_candidates))
        % legend
        % fig3=figure(3);
        % title(sprintf("%s %0.2f Cost vs Time", path, pct_candidates))
        % legend


        %% Save Results
        % solve_info_name = sprintf('solve_info_eigsolver/%s_pct_%0.2f_fw', path, pct_candidates);
        % save(solve_info_name, 'results')
        % 
        % fig_base_name = sprintf('figs_eigsolver/%s_pct_%0.2f_fw', path, pct_candidates);
        % % savefig(fig1, strcat(fig_base_name, '_Cost_vs_Iterations.fig'))
        % % savefig(fig2, strcat(fig_base_name,'_DualGap_vs_iterations.fig'))
        % savefig(fig3, strcat(fig_base_name,'_Cost_vs_Time.fig'))
%     end
% end
function f = eval_cost(xfw, odom_edges, lc_edges,mac_def)
    % total_edges = [odom_edges;lc_edges];% m x 3 of [row,col,weight]
    % [sorted_matrix1, idx1] = sortrows(mac_def.edge_list(:,1:2), [1,2]);
    % [sorted_matrix2, idx2] = sortrows(lc_edges(:,1:2), [1,2]);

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