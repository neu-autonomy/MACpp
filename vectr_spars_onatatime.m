clear all, close all;
addpath('fw')
addpath('utils')
addpath('utils/rounding/')
addpath('')
%% Read File
data_dir = 'data/short_bridge/';
paths = {'pose_graph_19700101_001041_454.g2o'};


keep_edges_fixed = false;

for path_idx =1:length(paths)
    path = paths{path_idx};    
    % [odom_edges, lc_edges, num_nodes, nodes] = read_g2o_file(strcat(data_dir, path));
    [odom_edges, lc_edges, num_nodes, vertices, odom_measurements, lc_measurements] = ...
        read_g2o_file_full(strcat(data_dir, path));


    % parameter_sets = {};
    parameter_set = struct('name', 'FW chol shift-invert', 'alg', @frank_wolfe, 'eigsolver', 'krylove-chol', 'rounding', 'madow'); % naieve with krylove (eigs) solver
    parameter_sets = {parameter_set};  % Wrap in cell array for solve_mac

    % Get parameter set names for later use
    names = {matlab.lang.makeValidName(parameter_set.name)};

    name = parameter_set.name;
    name = matlab.lang.makeValidName(name);
    pct_min = (num_nodes-1)/ (size(lc_edges,1) + size(odom_edges,1));

    % pct_candidates_fixed = [flip(pct_min-logspace(log10(pct_min/50), log10(pct_min-0.1), 5)), linspace(pct_min,1,5)];
    % pct_candidates_fixed = linspace(0.95,1.0,2);
    num_candidates_to_keep = size(lc_edges,1)-20:size(lc_edges,1)-1;
    pct_candidates_fixed = num_candidates_to_keep / size(lc_edges,1);

    num_to_keep = size(lc_edges,1)-1;
    % pct_candidates_fixed = [num_to_keep/size(lc_edges,1)];
    
    % Get the raw MAC results
    results_raw = solve_mac(true, pct_candidates_fixed, odom_edges, lc_edges, num_nodes, parameter_sets);
    
    %% Restructure results to match SE-Sync format
    % Each trial corresponds to dropping one specific edge
    num_lc = size(lc_edges, 1);
    num_trials = length(pct_candidates_fixed);
    
    fprintf('\n===== Restructuring MAC results to match SE-Sync format =====\n');
    
    % Create baseline result (keeping all edges)
    baseline_result = struct();
    baseline_result.description = 'All edges (baseline)';
    baseline_result.num_lc_edges = num_lc;
    baseline_result.num_odom_edges = size(odom_edges, 1);
    
    % For baseline, we need to run with all edges kept
    pct_baseline = 1.0;
    results_baseline = solve_mac(true, pct_baseline, odom_edges, lc_edges, num_nodes, parameter_sets);
    baseline_result.xfw = results_baseline.xfw{1};
    baseline_result.fiedler = results_baseline.f_cost(1);
    baseline_result.ufw = results_baseline.ufw(1);
    baseline_result.edge_mapping = results_baseline.edge_mapping{1};
    
    % Copy rounding results for baseline
    for i = 1:length(names)
        name = names{i};
        baseline_result.(name) = struct();
        baseline_result.(name).xrounded = results_baseline.(name).xrounded{1};
        baseline_result.(name).f_round = results_baseline.(name).f_round{1};
        baseline_result.(name).f_mean = results_baseline.(name).f_mean(1);
        baseline_result.(name).f_std = results_baseline.(name).f_std(1);
        baseline_result.(name).round_time = results_baseline.(name).round_time{1};
        baseline_result.(name).bins = results_baseline.(name).bins{1};
    end
    
    fprintf('Baseline computed: Fiedler = %.6f\n', baseline_result.fiedler);
    
    % Create cell array of results, one per dropped edge
    results_fixed = cell(num_trials, 1);
    
    for trial_idx = 1:num_trials
        % Determine which edge(s) were dropped based on pct_candidates
        num_kept = num_candidates_to_keep(trial_idx);
        num_dropped = num_lc - num_kept;
        
        fprintf('Processing trial %d/%d: keeping %d edges (dropping %d)\n', ...
            trial_idx, num_trials, num_kept, num_dropped);
        
        % Store trial results
        results_fixed{trial_idx} = struct();
        results_fixed{trial_idx}.num_edges_dropped = num_dropped;
        results_fixed{trial_idx}.num_edges_kept = num_kept;
        results_fixed{trial_idx}.pct_candidates = pct_candidates_fixed(trial_idx);
        
        % Get the solution for this trial
        results_fixed{trial_idx}.xfw = results_raw.xfw{trial_idx};
        results_fixed{trial_idx}.fiedler = results_raw.f_cost(trial_idx);
        results_fixed{trial_idx}.ufw = results_raw.ufw(trial_idx);
        results_fixed{trial_idx}.edge_mapping = results_raw.edge_mapping{trial_idx};
        
        % Identify which edge(s) were effectively dropped (xfw ≈ 0 in continuous solution)
        % or which edges have lowest selection probability
        xfw_current = results_raw.xfw{trial_idx};
        [sorted_xfw, sort_idx] = sort(xfw_current, 'ascend');
        
        % The edges with lowest xfw values are the ones most likely to be dropped
        dropped_indices = sort_idx(1:num_dropped);
        edge_map = results_raw.edge_mapping{trial_idx};
        dropped_edges = edge_map.candidate_edges(dropped_indices, :);
        
        results_fixed{trial_idx}.dropped_lc_indices = dropped_indices;  % Indices in LC array
        results_fixed{trial_idx}.dropped_edges = dropped_edges;  % [from_node, to_node] pairs
        results_fixed{trial_idx}.dropped_edge_xfw = xfw_current(dropped_indices);  % xfw values for dropped edges
        
        % Store single dropped edge info for compatibility (when num_dropped == 1)
        if num_dropped == 1
            results_fixed{trial_idx}.dropped_edge = dropped_edges;  % [from, to]
            results_fixed{trial_idx}.dropped_index = dropped_indices;
        end
        
        % Copy rounding results
        for i = 1:length(names)
            name = names{i};
            results_fixed{trial_idx}.(name) = struct();
            results_fixed{trial_idx}.(name).xrounded = results_raw.(name).xrounded{trial_idx};
            results_fixed{trial_idx}.(name).f_round = results_raw.(name).f_round{trial_idx};
            results_fixed{trial_idx}.(name).f_mean = results_raw.(name).f_mean(trial_idx);
            results_fixed{trial_idx}.(name).f_std = results_raw.(name).f_std(trial_idx);
            results_fixed{trial_idx}.(name).round_time = results_raw.(name).round_time{trial_idx};
            results_fixed{trial_idx}.(name).bins = results_raw.(name).bins{trial_idx};
        end
        
        % Store timing information (approximation since solve_mac doesn't track per-sweep time)
        results_fixed{trial_idx}.elapsed_time = 0;  % Would need to modify solve_mac to track this
        
        fprintf('  Dropped edge(s): ');
        for i = 1:size(dropped_edges, 1)
            fprintf('%d->%d (xfw=%.4f)', dropped_edges(i,1), dropped_edges(i,2), xfw_current(dropped_indices(i)));
            if i < size(dropped_edges, 1)
                fprintf(', ');
            end
        end
        fprintf('\n');
        fprintf('  Fiedler value: %.6f\n', results_fixed{trial_idx}.fiedler);
    end

    %% Save results in SE-Sync compatible format
    results_filename = sprintf('mac_results_%s.mat', path);
    save(fullfile(data_dir, results_filename), 'results_fixed', 'baseline_result', ...
        'odom_edges', 'lc_edges', 'num_nodes', 'num_lc', 'num_trials');
    fprintf('\nResults saved to: %s\n', fullfile(data_dir, results_filename));
    
    %% Display summary
    fprintf('\n===== MAC SUMMARY =====\n');
    fprintf('Total loop closure edges: %d\n', num_lc);
    fprintf('Trials performed: %d\n', num_trials);
    fprintf('Baseline (all edges): Fiedler = %.6f\n', baseline_result.fiedler);
    
    all_fiedlers = cellfun(@(x) x.fiedler, results_fixed);
    [max_fiedler, best_idx] = max(all_fiedlers);
    [min_fiedler, worst_idx] = min(all_fiedlers);
    
    fprintf('\nBest result (highest Fiedler value):\n');
    fprintf('  Trial %d: Fiedler = %.6f\n', best_idx, max_fiedler);
    fprintf('  Dropped edge(s): ');
    for i = 1:size(results_fixed{best_idx}.dropped_edges, 1)
        fprintf('%d->%d', results_fixed{best_idx}.dropped_edges(i,1), results_fixed{best_idx}.dropped_edges(i,2));
        if i < size(results_fixed{best_idx}.dropped_edges, 1)
            fprintf(', ');
        end
    end
    fprintf('\n');
    
    fprintf('\nWorst result (lowest Fiedler value):\n');
    fprintf('  Trial %d: Fiedler = %.6f\n', worst_idx, min_fiedler);
    fprintf('  Dropped edge(s): ');
    for i = 1:size(results_fixed{worst_idx}.dropped_edges, 1)
        fprintf('%d->%d', results_fixed{worst_idx}.dropped_edges(i,1), results_fixed{worst_idx}.dropped_edges(i,2));
        if i < size(results_fixed{worst_idx}.dropped_edges, 1)
            fprintf(', ');
        end
    end
    fprintf('\n');
end
function f = eval_cost(xfw, odom_edges, lc_edges,mac_def)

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