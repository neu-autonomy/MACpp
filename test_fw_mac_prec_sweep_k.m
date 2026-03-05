clear all, close all;
addpath('fw')
addpath('utils')
addpath('')
%% Read File
data_dir = 'data/';
% paths = { 'plaza2','grid3D','input_INTEL',  'single_drone', 'tiers'};
paths = {'grid3D'};

% pct_candidates_sweep = [0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9];
pct_candidates_sweep = [0.6];


for path_idx =1:length(paths)
    path = paths{path_idx};    
    [odom_edges, lc_edges, num_nodes] = read_edge_file(strcat(data_dir, path));
    
    for pct_idx = 1:length(pct_candidates_sweep)
        pct_candidates = pct_candidates_sweep(pct_idx);
        fprintf("Solving for Dataset %s with pct_candidates %f\n\n\n", path, pct_candidates)

        %% Create Mac Problem 
        num_candidate_edges = size(lc_edges,1); % n in the K-choice problem
        num_fixed_edges = size(odom_edges,1);
        num_edges = num_candidate_edges + num_fixed_edges;
        num_kept_edges = round(pct_candidates * num_candidate_edges); % k in the K-choice problem
        
        odom = sparse(odom_edges(:,1), odom_edges(:,2), odom_edges(:,3));
        lc = sparse(lc_edges(:,1), lc_edges(:,2), lc_edges(:,3));
        mac_def = MAC(odom,lc, num_nodes);

        
        %% Solve via Frank Wolfe
        amd_prec = @(x) amd_regularized_chol_prec(mac_def, x);
        parameter_sets = {};
        parameter_sets{end+1}= struct('name', 'FW naieve', 'alg', @frank_wolfe, 'eigsolver', 'krylov'); % naieve with krylove (eigs) solver
        parameter_sets{end+1} = struct('name', 'FW amd chol xi', 'alg', @frank_wolfe, 'preconditioner', amd_prec, 'prec_freq', 1); % initialize every iteration
        
        solver_names = {};
        results = struct();
        for i = 1:length(parameter_sets)
            rng(0)
            cache =struct('Q', []);
            if isfield(parameter_sets{i}, 'eigsolver')
                eigsolver = parameter_sets{i}.eigsolver;
                mac_problem = mac_def.create_problem(cache, true, eigsolver);
                parameter_sets{i} = rmfield(parameter_sets{i}, 'eigsolver');
            else
                mac_problem = mac_def.create_problem(cache, true, 'tracemin');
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
                                                'maxiter', 50, ...
                                                'relative_duality_gap_tol', 1e-8, ...
                                                fw_params);
            fw_time = toc;
            results.(name).fw_time = fw_time;
            results.(name).dual = ufw;
            results.(name).logfw= logfw;
        end
        
        %% Plot
        close all
        figure(1)
        grid on 
        hold on
        
        figure(2)
        hold on
        grid on 
        
        figure(3)
        hold on
        grid on 
        
        figure(4)
        subplot(3,1,1)
        hold on
        grid on 
        subplot(3,1,2)
        hold on
        grid on 
        subplot(3,1,3)
        hold on
        grid on 

        figure(5)
        hold on
        grid on 
        
        for i = 1:length(solver_names)
            name = solver_names{i};
            iterations = [results.(name).logfw.iter];
            costs = [results.(name).logfw.cost];
            times = [results.(name).logfw.time];
            duals = [results.(name).logfw.dual];
            precond_times = [results.(name).logfw.precond_time];
            precond_times = cumsum(precond_times);
            if ~isempty(results.(name).logfw.problem_log{1})
                problem_log =  [results.(name).logfw.problem_log{:}];
                fiedler_iters = [problem_log.iters];
                fiedler_res = [problem_log.residual];
                fiedler_time = [problem_log.total];
                figure(4)
                subplot(3,1,1)
                plot(iterations, fiedler_iters, 'DisplayName', name);
                subplot(3,1,2)
                plot(iterations, fiedler_res, 'DisplayName', name);
                subplot(3,1,3)
                plot(iterations, fiedler_time, 'DisplayName', name);
            end

            dual_gap =  abs( (duals(2:end)-costs(2:end)) ./ costs(2:end));
            figure(1)
            plot(iterations, costs, 'DisplayName', name)
            figure(2)
            plot(iterations(2:end), dual_gap, 'DisplayName',name)
            figure(3)
            plot(times, costs, 'DisplayName',name)

            figure(5)
            plot(times-precond_times, costs, 'DisplayName',name)

        end
        fig1=figure(1);
        title("Cost vs Iteration")
        legend
        fig2=figure(2);
        title("Relative Dual Gap vs Iteration")
        legend
        fig3=figure(3);
        title("Cost vs Time")
        legend
        fig4 = figure(4);
        subplot(3,1,1)
        title("Fiedler iterations vs Iterations")
        subplot(3,1,2)
        title("Fiedler residual vs Iterations")
        subplot(3,1,3)
        title("Fiedler time vs Iterations")
        legend
        
        fig5 = figure(5);
        title("Cost vs time - precond time")
        legend

        %% Save Results
        solve_info_name = sprintf('solve_info/%s_pct_%0.2f_fw', path, pct_candidates);
        save(solve_info_name, 'results')
        
        fig_base_name = sprintf('figs/%s_pct_%0.2f_fw', path, pct_candidates);
        savefig(fig1, strcat(fig_base_name, '_Cost_vs_Iterations.fig'))
        savefig(fig2, strcat(fig_base_name,'_DualGap_vs_iterations.fig'))
        savefig(fig3, strcat(fig_base_name,'_Cost_vs_Time.fig'))
        savefig(fig4, strcat(fig_base_name,'_Fiedler_vs_Iterations.fig'))
        savefig(fig5, strcat(fig_base_name,'_Cost_vs_Time_No_Precond.fig'))
    end
end

function Msolve = amd_regularized_chol_prec(mac_def, x)
    if nargin < 2 || isempty(x)
        x = ones(mac_def.num_candidate_edges,1); % Default, precondition using data matrix
    end
    L = mac_def.laplacian(x);
    n = size(L, 1);
    L_reg = L + 1e-4 * speye(n);
    p = amd(L_reg);
    R = chol(L_reg(p,p));
    
    Msolve = @(r) solve_permuted(r, R, p, n);
end

function Msolve = jacobi_prec(mac_def, x)
    if nargin < 2
        x = ones(mac_def.num_candidate_edges,1); % Default, precondition using data matrix
    end
    L = mac_def.laplacian(x);
        D = full(diag(L));
        D(D<=0) = mean(D(D>0));
        Msolve = @(r) r ./ D;
end

function x = solve_permuted(r, R, p, n)
    r_perm = r(p);
    x_perm = R \ (R' \ r_perm);
    x = zeros(n,1);
    x(p) = x_perm;
end
