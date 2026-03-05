clear all, close all;

addpath(genpath('utils'));
addpath(genpath('fw'));

%% Read File
data_dir = 'data/';
paths = {'input_INTEL',  'mrclam7', 'tiers'};
% paths = {'sphere2500',  'city10000', 'grid3D'};
% path = 'mrclam7';
for path_idx =1:length(paths)
    path = paths{path_idx};    
    fprintf("Solving for Dataset %s\n\n\n", path)
    [odom_edges, lc_edges, num_nodes] = read_edge_file(strcat(data_dir, path));
    
    %% Create Mac Problem 
    pct_candidates = 0.2;
    num_candidate_edges = size(lc_edges,1); % n in the K-choice problem
    num_fixed_edges = size(odom_edges,1);
    num_edges = num_candidate_edges + num_fixed_edges;
    num_kept_edges = round(pct_candidates * num_candidate_edges); % k in the K-choice problem
     
    odom = sparse(odom_edges(:,1), odom_edges(:,2), odom_edges(:,3));
    lc = sparse(lc_edges(:,1), lc_edges(:,2), lc_edges(:,3));
    mac_def = MAC(odom,lc, num_nodes);
    
    %% Solve via Frank Wolfe
    parameter_sets = {
        struct('name', 'FW_naieve', 'alg', @frank_wolfe,'eigsolver', 'krylove-chol'), ...
        % struct('name', 'FW_exact', 'alg', @frank_wolfe, 'stepsize', @fw_exact_step,'eigsolver', 'krylove-chol'), ...
        % struct('name', 'FW_backtracking', 'alg', @frank_wolfe, 'stepsize', @fw_bt_step,'eigsolver', 'krylove-chol'), ...
        % struct('name', 'PFW_exact', 'alg', @pairwise_frank_wolfe,'stepsize', @fw_exact_step,'eigsolver', 'krylove-chol'),...
        % struct('name', 'AFW_exact', 'alg', @pairwise_frank_wolfe,'stepsize', @fw_exact_step,'eigsolver', 'krylove-chol','variant','awaysteps'),

        };
    
    solver_names = {};
    results = struct();
    for i = 1:length(parameter_sets)
        cache =struct('Q', []);
         if isfield(parameter_sets{i}, 'eigsolver')
                eigsolver = parameter_sets{i}.eigsolver;
                mac_problem = mac_def.create_problem(cache, true, eigsolver);
                parameter_sets{i} = rmfield(parameter_sets{i}, 'eigsolver');
        end
        x0 = ones(num_candidate_edges,1)* num_kept_edges / num_candidate_edges; % Initial guess
        solve_lp = @(g) solve_subset_box_lp(-1*g, int32(num_kept_edges));
        name = parameter_sets{i}.name;
        name = matlab.lang.makeValidName(name);
    
        solver_names{end+1} = name;
        alg = parameter_sets{i}.alg;
        fw_params = rmfield(parameter_sets{i}, {'name','alg'});
        fprintf("Running Algorithm %s\n", name)
        tic
        [xfw, ufw, logfw] = alg(x0, mac_problem, solve_lp, 'verbose', true, ...
                                            'maxiter', 45, ...
                                            'relative_duality_gap_tol', 0.0, ...
                                            fw_params);
        fw_time = toc;
        [final_cost, ~] = mac_problem(xfw);
        results.(name).fw_time = fw_time;
        results.(name).cost = final_cost;
        results.(name).dual = ufw;
        results.(name).logfw= logfw;
    end
    
    %% Plot
    close all
    figure(1)
    % grid on 
    hold on
    % 
    % figure(2)
    % hold on
    % grid on 
    % 
    % figure(3)
    % hold on
    % % grid on 
    
    for i = 1:length(solver_names)
        name = solver_names{i};
        iterations = [results.(name).logfw.iter];
        costs = -[results.(name).logfw.cost];
        times = [results.(name).logfw.time];
        duals = [results.(name).logfw.dual];
        dual_gap =  abs( (duals(2:end)-costs(2:end)) ./ costs(2:end));
        name = strrep(name, '_','-');

        % figure(1)
        % plot(iterations, costs, 'DisplayName', name)
        % figure(2)
        % plot(iterations(2:end), dual_gap, 'DisplayName',name)
        % figure(3)
        % plot(times, costs, 'DisplayName',name)
        figure(1)
        hold on
        plot(iterations, costs, 'DisplayName', name, 'Linewidth', 2)
        path = strrep(path,'_','-');
        % title(sprintf("%s: Cost vs Iteration", path))
        ylabel("Algebraic Connectivity")
        xlabel("Iteration")
        % 
        % figure(2)
        % hold on
        % plot(iterations, times, 'DisplayName',name)
        % title(sprintf("%s: Time vs Iteration", path))
        % ylabel("Time (s)")
        % xlabel("Iteration")

    end
    fig1=figure(1);
    legend('Location','best')
    fontsize(gcf,scale=1.5);
    % fig2=figure(2);
    % title("Relative Dual Gap vs Iteration")
    % legend
    % fig3=figure(3);
    % title("Cost vs Time")
    % legend
    
    %% Save Results
    solve_info_name = sprintf('solve_info/%s_fw.mat',path );
    save(solve_info_name, 'results')
    fig_base_name = sprintf('figs/%s_fw',path );
    % savefig(fig1, strcat(fig_base_name, '_Cost_vs_Iterations.fig'))
    % savefig(fig2, strcat(fig_base_name,'_DualGap_vs_iterations.fig'))
    % savefig(fig3, strcat(fig_base_name,'_Cost_vs_Time.fig'))
    % savefig(fig2, strcat(fig_base_name,'_Time_vs_iterations.fig'))
    % saveas(fig2, strcat(fig_base_name,'_Time_vs_iterations.png'))

    savefig(fig1, strcat(fig_base_name, '_Cost_vs_Iterations_vs_Time.fig'))
    saveas(fig1, strcat(fig_base_name, '_Cost_vs_Iterations_vs_Time.png'))

end