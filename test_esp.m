% Test script for GreedyESP algorithm on SLAM/PGO datasets
% This script runs the greedy edge selection problem (ESP) algorithm
% to select edges that maximize the weighted number of spanning trees
% (equivalent to maximizing log determinant of the graph Laplacian)
%
% Mirrors test_mld.m but uses GreedyESP instead of Frank-Wolfe optimization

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
 


    esp_params_fixed = {};
    esp_params_fixed{end+1}= struct('name', 'ESP Greedy', 'lazy', false);
    esp_params_fixed{end+1}= struct('name', 'ESP Lazy', 'lazy', true);

    pct_min = (num_nodes-1)/ (size(lc_edges,1) + size(odom_edges,1));

    %% Solve using Fixed edges (odom as backbone)
    pct_candidates_fixed = linspace(0.01,1.0,5);
    fprintf("Running ESP w/ odom backbone\n")
    esp_fixed = solve_esp(true, pct_candidates_fixed, odom_edges, lc_edges, num_nodes, esp_params_fixed);

    %% Plot
    close all
    figure(1)
    grid on 
    hold on

    max_f_round = 0;

    for i = 1:length(esp_params_fixed)
        name = esp_params_fixed{i}.name;
        name = matlab.lang.makeValidName(name);
        f_values = [esp_fixed.(name).f_mean];
        max_f_round = max(max_f_round, max(f_values));
        figure(1)
        plot(pct_candidates_fixed*(1-pct_min)+pct_min, f_values, 'Marker','+', 'DisplayName', name)
    end
    
    solve_info_name = sprintf('final_figures/esp_info/%s_info.mat', path);
    
    save(solve_info_name, 'esp_fixed')
    figure(1)
    xline(pct_min, 'r--', 'LineWidth',2, 'DisplayName', 'pct min')
    ylim([0, max_f_round*1.10])
    fig_base_name = sprintf('figs/%s_greedy_esp',path );

    fig1=figure(1);
    if set_weights_to_1
        title(sprintf("%s trace-log-det vs %% Candidates (unweighted)", path))
    else
        title(sprintf("%s trace-log-det vs %% Candidates", path))
    end
    xlabel('% of Total Edges')
    ylabel('log(Weighted # Spanning Trees)')
    legend('Location','southeast')
    savefig(fig1, strcat(fig_base_name, '_Cost_vs_pct.fig'))

end

function results = solve_esp(keep_edges_fixed, pct_candidates_sweep, odom_edges, lc_edges, num_nodes, parameter_sets)
    results = struct();
    names = {};
    for i = 1:length(parameter_sets)
        name = parameter_sets{i}.name;
        name = matlab.lang.makeValidName(name);
        results.(name) = struct('selected_edges', {{}},...
                            'result',{{}}, ...
                            'f_mean',[],...
                            'f_std',[],...
                            'time',{{}}, ...
                            'bins',{{}});
        names{end+1} = name;
    end 
    results.num_kept_edges = [];
    
    %% Create GreedyESP Problem 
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
        else
            num_candidate_edges = size(lc_edges,1) + size(odom_edges,1);
            num_fixed_edges = 0;
            num_kept_edges = round(pct_candidates * num_candidate_edges); % k in the K-choice problem
            total_edges = [odom_edges; lc_edges];
            total = sparse(total_edges(:,1), total_edges(:,2), total_edges(:,3));
            odom = [];
            lc = total;
        end
        
        results.num_kept_edges(end+1) = num_kept_edges;
        fprintf("(k=%d)\n", num_kept_edges)
        
        %% Run ESP algorithms
        for i = 1:length(parameter_sets)
            rng(0)
            name = names{i};
            lazy = parameter_sets{i}.lazy;
            
            fprintf("Running ESP Algorithm %s\n", name)
            
            % Create GreedyESP instance
            esp = GreedyESP(odom, lc, num_nodes, 'lazy', lazy);
            
            % Run edge selection
            [result, selected_edges, time_elapsed] = esp.subsets_lazy(num_kept_edges, 'verbose', false);
            
            % Evaluate objective (log determinant)
            % Build Laplacian from selected edges
            selected_lc_edges = lc_edges(result == 1, :);
            if keep_edges_fixed
                all_edges = [odom_edges; selected_lc_edges];
            else
                all_edges = selected_lc_edges;
            end
            
            % Compute log determinant (objective value)
            L = laplacian_w(num_nodes, all_edges(:,1:2), all_edges(:,3));
            
            % Ground the laplacian at pivot node
            pivot = esp.pivot;
            keep_idx = [1:pivot-1, pivot+1:num_nodes];
            Lg = L(keep_idx, keep_idx);
            
            % Compute log determinant
            p = amd(Lg);
            try
                R = chol(Lg(p,p), 'upper');
                f_value = 2*sum(log(diag(R)));
            catch
                R = chol(Lg(p,p) + speye(num_nodes-1)*1e-6, 'upper');
                f_value = 2*sum(log(diag(R)));
            end
            
            % Check connectivity
            bins = find_connected_esp(result, esp, odom_edges, keep_edges_fixed);
            
            % Store results
            results.(name).selected_edges{end+1} = selected_edges;
            results.(name).result{end+1} = result;
            results.(name).f_mean(end+1) = f_value;
            results.(name).f_std(end+1) = 0; % Single run, no std
            results.(name).time{end+1} = time_elapsed;
            results.(name).bins{end+1} = bins;
            
            fprintf("  Completed in %.4f seconds, log-det = %.4f, connected components = %d\n", ...
                time_elapsed, full(f_value), max(bins));
        end 
    end
end

function bins = find_connected_esp(result, esp, odom_edges, keep_edges_fixed)
    % Find connected components in the selected graph
    candidate_edges = esp.edge_list; % mx2 array of candidate edge indices
    chosen_idx = result == 1;
    chosen_edges = candidate_edges(chosen_idx, :);
    
    if keep_edges_fixed
        % Include fixed edges
        all_edges = [odom_edges(:,1:2); chosen_edges];
    else
        all_edges = chosen_edges;
    end
    
    % Create graph and find connected components
    G = graph(all_edges(:,1), all_edges(:,2));
    bins = conncomp(G);
end
