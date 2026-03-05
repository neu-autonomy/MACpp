clear all, close all;
addpath('fw')
addpath('utils')
addpath('utils/rounding/')
addpath('')

%% Read File
data_dir = 'data/short_bridge/';
paths = {'pose_graph_19700101_001041_454.g2o'};

keep_edges_fixed = false;

%% Configuration: Number of edges to drop and random sampling
num_edges_to_drop = 2;  % Set to 1, 2, 3, etc. to drop that many edges at once
total_trials = 100;  % Number of random combinations to test (instead of exhaustive search)
% Note: For reference, exhaustive search would test C(n,k) combinations
% Examples: C(25,1)=25, C(25,2)=300, C(25,3)=2,300, C(25,4)=12,650

for path_idx = 1:length(paths)
    path = paths{path_idx};    
    fprintf('Processing: %s\n', path);
    
    % Read g2o file with full measurement data
    [odom_edges, lc_edges, num_nodes, vertices, odom_measurements, lc_measurements] = ...
        read_g2o_file_full(strcat(data_dir, path));
    
    % Convert to SE-Sync measurements format
    measurements = convert_to_sesync_format(odom_measurements, lc_measurements);
    
    num_poses = max(max(measurements.edges));  % Must match what chordal_initialization uses
    num_measurements = length(measurements.kappa);
    d = length(measurements.t{1});
    fprintf('Processed input file %s\n', strcat(data_dir, path));
    fprintf('Number of poses: %d\n', num_poses);
    fprintf('Number of nodes (from file): %d\n', num_nodes);
    fprintf('Number of measurements: %d\n', num_measurements);
    
    % Check graph connectivity
    fprintf('\nChecking graph connectivity...\n');
    G = graph(measurements.edges(:,1), measurements.edges(:,2));
    bins = conncomp(G);
    num_components = max(bins);
    fprintf('Number of connected components: %d\n', num_components);
    if num_components > 1
        warning('Graph is not fully connected! This will cause SE-Sync to fail.');
        for comp_id = 1:num_components
            comp_nodes = find(bins == comp_id);
            fprintf('  Component %d: %d nodes\n', comp_id, length(comp_nodes));
        end
    end
    
    %% Set Manopt options (if desired)
    Manopt_opts.tolgradnorm = 1e-2;  % Stopping tolerance for norm of Riemannian gradient
    Manopt_opts.rel_func_tol = 1e-5;  % Additional stopping criterion for Manopt: stop if the relative function decrease between two successive accepted iterates is less than this value
    Manopt_opts.miniter = 1;  % Minimum number of outer iterations (i.e. accepted update steps) to perform
    Manopt_opts.maxiter = 300;  % Maximum number of outer iterations (i.e. accepted update steps) to perform
    Manopt_opts.maxinner = 500;  % Maximum number of iterations for the conjugate-gradient method used to compute approximate Newton steps
    %manopt_options.maxtime = 60*60;  % Maximum computation time to allow, in seconds
    %manopt_options.solver = @steepestdescent;  % Select Manopt solver to use: {trustregions (default), conjugategradient, steepestdescent}
    
    
    %% Set SE-Sync options (if desired)
    SE_Sync_opts.r0 = 5;  % Initial maximum-rank parameter at which to start the Riemannian Staircase
    SE_Sync_opts.rmax = 10;  % Maximum maximum-rank parameter at which to terminate the Riemannian Staircase
    SE_Sync_opts.eig_comp_rel_tol = 1e-4;  % Relative tolerance for the minimum-eigenvalue computation used to test for second-order optimality with MATLAB's eigs() function
    SE_Sync_opts.min_eig_lower_bound = -1e-3;  % Minimum eigenvalue threshold for accepting a maxtrix as numerically positive-semidefinite
    SE_Sync_opts.Cholesky = false;  % Select whether to use Cholesky or QR decomposition to compute orthogonal projections
    
    use_chordal_initialization = true;  % Select whether to use the chordal initialization, or a random starting point
    
    %% Identify loop closure edges
    % We already have them separated from read_g2o_file_full
    num_odom = size(odom_edges, 1);
    num_lc = size(lc_edges, 1);
    
    % LC indices in the measurements array (odom comes first, then LC)
    lc_indices = (num_odom + 1):(num_odom + num_lc);
    
    fprintf('Total measurements: %d\n', num_measurements);
    fprintf('Odometry edges: %d\n', num_odom);
    fprintf('Loop closure edges: %d\n', num_lc);
    fprintf('LC indices in measurements array: [%d, %d]\n', min(lc_indices), max(lc_indices));
    
    % Verify we're not including any odometry edges
    assert(min(lc_indices) == num_odom + 1, 'LC indices should start after odometry!');
    assert(max(lc_indices) == num_odom + num_lc, 'LC indices should end at total measurements!');
    assert(length(lc_indices) == num_lc, 'Number of LC indices should match num_lc!');
    
    fprintf('\n');
    
    %% Run SE-Sync baseline with ALL edges kept
    fprintf('===== BASELINE: Running SE-Sync with ALL edges =====\n');
    fprintf('Running SE-Sync with %d measurements (all edges)...\n', num_measurements);
    
    % Compute chordal initialization
    fprintf('Computing chordal initialization...\n');
    R_baseline = chordal_initialization(measurements);
    Y0_baseline = vertcat(R_baseline, zeros(SE_Sync_opts.r0 - d, num_poses*d));
    
    % Run SE-Sync with all edges
    tic;
    [SDPval_baseline, Yopt_baseline, xhat_baseline, Fxhat_baseline, SE_Sync_info_baseline, problem_data_baseline] = ...
        SE_Sync(measurements, Manopt_opts, SE_Sync_opts, Y0_baseline);
    elapsed_time_baseline = toc;
    
    % Store baseline results
    baseline_result = struct();
    baseline_result.description = 'All edges (baseline)';
    baseline_result.num_measurements = num_measurements;
    baseline_result.SDPval = SDPval_baseline;
    baseline_result.Yopt = Yopt_baseline;
    baseline_result.xhat = xhat_baseline;
    baseline_result.Fxhat = Fxhat_baseline;
    baseline_result.SE_Sync_info = SE_Sync_info_baseline;
    baseline_result.problem_data = problem_data_baseline;
    baseline_result.elapsed_time = elapsed_time_baseline;
    
    fprintf('Baseline completed in %.2f seconds. SDPval = %.6f, Fxhat = %.6f\n', ...
        elapsed_time_baseline, SDPval_baseline, Fxhat_baseline);
    fprintf('\n');
    
    %% Generate random combinations of loop closures to drop
    if num_edges_to_drop > num_lc
        error('Cannot drop %d edges when there are only %d loop closures', num_edges_to_drop, num_lc);
    end
    
    fprintf('===== RANDOM SEARCH: Dropping %d edge(s) at a time =====\n', num_edges_to_drop);
    
    % Calculate total possible combinations for reference
    total_possible = nchoosek(num_lc, num_edges_to_drop);
    fprintf('Total possible combinations: %d (C(%d,%d))\n', total_possible, num_lc, num_edges_to_drop);
    
    % Determine number of trials
    if total_trials >= total_possible
        fprintf('Note: total_trials (%d) >= total_possible (%d)\n', total_trials, total_possible);
        fprintf('Will test all possible combinations instead.\n');
        num_trials = total_possible;
        use_exhaustive = true;
    else
        num_trials = total_trials;
        use_exhaustive = false;
        fprintf('Will randomly sample %d combinations (%.1f%% of all possible)\n', ...
            num_trials, 100 * num_trials / total_possible);
    end
    
    fprintf('Estimated time: ~%.1f minutes (at 10s per run)\n\n', num_trials * 10 / 60);
    
    %% Generate combinations (either all or random sampling)
    if use_exhaustive
        % Generate all combinations
        combinations = nchoosek(1:num_lc, num_edges_to_drop);
    else
        % Generate random unique combinations
        combinations = zeros(num_trials, num_edges_to_drop);
        combinations_set = cell(num_trials, 1);  % To track unique combinations
        
        fprintf('Generating %d random unique combinations...\n', num_trials);
        rng(42);  % Set seed for reproducibility
        
        trial_idx = 0;
        attempts = 0;
        max_attempts = num_trials * 100;  % Prevent infinite loops
        
        while trial_idx < num_trials && attempts < max_attempts
            attempts = attempts + 1;
            
            % Generate a random combination
            combo = sort(randperm(num_lc, num_edges_to_drop));
            combo_key = mat2str(combo);
            
            % Check if this combination is unique
            is_unique = true;
            for i = 1:trial_idx
                if strcmp(combinations_set{i}, combo_key)
                    is_unique = false;
                    break;
                end
            end
            
            if is_unique
                trial_idx = trial_idx + 1;
                combinations(trial_idx, :) = combo;
                combinations_set{trial_idx} = combo_key;
            end
        end
        
        if attempts >= max_attempts
            warning('Reached maximum attempts. Only generated %d unique combinations.', trial_idx);
            combinations = combinations(1:trial_idx, :);
            num_trials = trial_idx;
        end
        
        fprintf('Successfully generated %d unique combinations.\n\n', num_trials);
    end
    
    %% Run SE-Sync for each combination
    results = cell(num_trials, 1);
    
    for combo_idx = 1:num_trials
        % Get the indices of loop closures to drop for this combination
        lc_to_drop = combinations(combo_idx, :);
        lc_indices_to_drop = lc_indices(lc_to_drop);
        
        % Verify we're only dropping LC edges, not odometry
        assert(all(lc_indices_to_drop > num_odom), ...
            'ERROR: Attempting to drop odometry edges! lc_indices_to_drop contains indices <= num_odom');
        assert(all(lc_indices_to_drop <= num_odom + num_lc), ...
            'ERROR: lc_indices_to_drop contains indices beyond LC range');
        
        % Create edge description string
        if num_edges_to_drop == 1
            edge_desc = sprintf('edge %d (%d->%d)', lc_indices_to_drop(1), ...
                measurements.edges(lc_indices_to_drop(1), 1), ...
                measurements.edges(lc_indices_to_drop(1), 2));
        else
            edge_desc = sprintf('%d edges: ', num_edges_to_drop);
            for i = 1:num_edges_to_drop
                edge_desc = [edge_desc, sprintf('%d->%d', ...
                    measurements.edges(lc_indices_to_drop(i), 1), ...
                    measurements.edges(lc_indices_to_drop(i), 2))];
                if i < num_edges_to_drop
                    edge_desc = [edge_desc, ', '];
                end
            end
        end
        
        fprintf('===== Trial %d/%d: Dropping %s =====\n', ...
            combo_idx, num_trials, edge_desc);
        
        % Create a copy of measurements with selected loop closures dropped
        measurements_reduced = measurements;
        
        % Get all indices except the loop closures to drop
        keep_indices = true(num_measurements, 1);
        keep_indices(lc_indices_to_drop) = false;
        
        % Update all fields in measurements structure
        measurements_reduced.edges = measurements.edges(keep_indices, :);
        measurements_reduced.R = measurements.R(keep_indices);
        measurements_reduced.t = measurements.t(keep_indices);
        measurements_reduced.kappa = measurements.kappa(keep_indices);
        measurements_reduced.tau = measurements.tau(keep_indices);
        
        fprintf('Running SE-Sync with %d measurements (%d LC(s) dropped)...\n', sum(keep_indices), num_edges_to_drop);
        
        % Compute chordal initialization for this reduced measurement set
        fprintf('Computing chordal initialization...\n');
        R_reduced = chordal_initialization(measurements_reduced);
        Y0_reduced = vertcat(R_reduced, zeros(SE_Sync_opts.r0 - d, num_poses*d));
        
        % Run SE-Sync
        tic;
        [SDPval, Yopt, xhat, Fxhat, SE_Sync_info, problem_data] = ...
            SE_Sync(measurements_reduced, Manopt_opts, SE_Sync_opts, Y0_reduced);
        elapsed_time = toc;
        
        % Store results
        results{combo_idx}.num_edges_dropped = num_edges_to_drop;
        results{combo_idx}.dropped_lc_local_indices = lc_to_drop;  % Indices in lc_indices array
        results{combo_idx}.dropped_lc_indices = lc_indices_to_drop;  % Indices in measurements array
        results{combo_idx}.dropped_edges = measurements.edges(lc_indices_to_drop, :);
        results{combo_idx}.SDPval = SDPval;
        results{combo_idx}.Yopt = Yopt;
        results{combo_idx}.xhat = xhat;
        results{combo_idx}.Fxhat = Fxhat;
        results{combo_idx}.SE_Sync_info = SE_Sync_info;
        results{combo_idx}.problem_data = problem_data;
        results{combo_idx}.elapsed_time = elapsed_time;
        
        fprintf('Trial %d completed in %.2f seconds. SDPval = %.6f, Fxhat = %.6f\n', ...
            combo_idx, elapsed_time, SDPval, Fxhat);
        fprintf('\n');
    end
    
    %% Save results
    if use_exhaustive
        results_filename = sprintf('sesync_exhaustive_results_%ddrop_%s.mat', ...
            num_edges_to_drop, strrep(path, '.g2o', ''));
    else
        results_filename = sprintf('sesync_random_results_%ddrop_%dtrials_%s.mat', ...
            num_edges_to_drop, num_trials, strrep(path, '.g2o', ''));
    end
    save(fullfile(data_dir, results_filename), 'results', 'baseline_result', 'measurements', ...
        'lc_indices', 'num_lc', 'num_measurements', 'num_edges_to_drop', 'num_trials', ...
        'total_possible', 'use_exhaustive');
    fprintf('Results saved to: %s\n', fullfile(data_dir, results_filename));
    
    %% Display summary
    fprintf('\n===== RANDOM SEARCH SUMMARY =====\n');
    fprintf('Configuration: Dropping %d edge(s) at a time\n', num_edges_to_drop);
    if use_exhaustive
        fprintf('Method: Exhaustive (tested all %d combinations)\n', num_trials);
    else
        fprintf('Method: Random sampling (%d trials out of %d possible, %.1f%%)\n', ...
            num_trials, total_possible, 100 * num_trials / total_possible);
    end
    fprintf('\nBaseline (all edges): Fxhat = %.6f, SDPval = %.6f, Time = %.2fs\n', ...
        baseline_result.Fxhat, baseline_result.SDPval, baseline_result.elapsed_time);
    
    % Find best result (lowest cost) among all combinations
    all_costs = cellfun(@(x) x.Fxhat, results);
    [min_cost, best_idx] = min(all_costs);
    [max_cost, worst_idx] = max(all_costs);
    
    fprintf('\nBest result (lowest cost):\n');
    fprintf('  Combination %d: Fxhat = %.6f\n', best_idx, min_cost);
    fprintf('  Dropped edges: ');
    for i = 1:size(results{best_idx}.dropped_edges, 1)
        fprintf('%d->%d', results{best_idx}.dropped_edges(i, 1), results{best_idx}.dropped_edges(i, 2));
        if i < size(results{best_idx}.dropped_edges, 1)
            fprintf(', ');
        end
    end
    fprintf('\n');
    
    fprintf('\nWorst result (highest cost):\n');
    fprintf('  Combination %d: Fxhat = %.6f\n', worst_idx, max_cost);
    fprintf('  Dropped edges: ');
    for i = 1:size(results{worst_idx}.dropped_edges, 1)
        fprintf('%d->%d', results{worst_idx}.dropped_edges(i, 1), results{worst_idx}.dropped_edges(i, 2));
        if i < size(results{worst_idx}.dropped_edges, 1)
            fprintf(', ');
        end
    end
    fprintf('\n');
    
    % Compare to baseline
    fprintf('\nComparison to baseline:\n');
    fprintf('  Baseline Fxhat: %.6f\n', baseline_result.Fxhat);
    fprintf('  Best dropped Fxhat: %.6f (Δ = %.6f, %.2f%%)\n', ...
        min_cost, min_cost - baseline_result.Fxhat, ...
        100 * (min_cost - baseline_result.Fxhat) / baseline_result.Fxhat);
    fprintf('  Worst dropped Fxhat: %.6f (Δ = %.6f, %.2f%%)\n', ...
        max_cost, max_cost - baseline_result.Fxhat, ...
        100 * (max_cost - baseline_result.Fxhat) / baseline_result.Fxhat);
    
    % Display top 5 and bottom 5 results (if there are enough)
    if num_trials >= 10
        [sorted_costs, sort_idx] = sort(all_costs);
        
        fprintf('\nTop 5 best combinations (lowest cost):\n');
        for i = 1:min(5, num_trials)
            idx = sort_idx(i);
            fprintf('  %d. Trial %d: Fxhat = %.6f, Edges: ', i, idx, sorted_costs(i));
            for j = 1:size(results{idx}.dropped_edges, 1)
                fprintf('%d->%d', results{idx}.dropped_edges(j, 1), results{idx}.dropped_edges(j, 2));
                if j < size(results{idx}.dropped_edges, 1)
                    fprintf(', ');
                end
            end
            fprintf('\n');
        end
        
        fprintf('\nTop 5 worst combinations (highest cost):\n');
        for i = 1:min(5, num_trials)
            idx = sort_idx(end - i + 1);
            fprintf('  %d. Trial %d: Fxhat = %.6f, Edges: ', i, idx, all_costs(idx));
            for j = 1:size(results{idx}.dropped_edges, 1)
                fprintf('%d->%d', results{idx}.dropped_edges(j, 1), results{idx}.dropped_edges(j, 2));
                if j < size(results{idx}.dropped_edges, 1)
                    fprintf(', ');
                end
            end
            fprintf('\n');
        end
    end
    
    % Total runtime
    total_time = baseline_result.elapsed_time + sum(cellfun(@(x) x.elapsed_time, results));
    fprintf('\nTotal runtime: %.2f seconds (%.2f minutes)\n', total_time, total_time / 60);
end

fprintf('\nAll pose graphs processed successfully!\n');