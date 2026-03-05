clear all, close all;
addpath('fw')
addpath('utils')
addpath('utils/rounding/')
addpath('')

%% Configuration
data_dir = 'data/short_bridge/';
paths = {'pose_graph_19700101_001041_454.g2o'};

num_edges_to_remove =  1;  % Number of loop closure edges to remove
num_madow_trials = 1;  % Number of Madow rounding trials for MAC
num_random_trials = 165;   % Number of random edge removal trials

for path_idx = 1:length(paths)
    path = paths{path_idx};
    fprintf('=========================================\n');
    fprintf('Processing: %s\n', path);
    fprintf('=========================================\n\n');
    
    %% Read g2o file
    [odom_edges, lc_edges, num_nodes, vertices, odom_measurements, lc_measurements] = ...
        read_g2o_file_full(strcat(data_dir, path));
    
    % INTENTIONALLY MAKE ONE EDGE UNIMPORTANT (clear candidate for removal)
    % best_edge = round(rand(1) * size(lc_edges, 1));
    best_edge = 2;
    if best_edge == 0
        best_edge = 1;  % Avoid zero index
    end
    
    fprintf('Intentionally weakening edge %d to make it candidate for removal\n', best_edge);
    
    % Make this edge have very low confidence (weak information)
    weight_reduction_factor = 0.0000001;  % Make it 1 millionth as important
    
    % Update the information matrix (make it much smaller = less confident)
    lc_measurements{best_edge}.info_matrix = lc_measurements{best_edge}.info_matrix * weight_reduction_factor;
    lc_measurements{best_edge}.weight = lc_measurements{best_edge}.weight * weight_reduction_factor;
    
    % Update lc_edges weight column for consistency
    lc_edges(best_edge, 3) = lc_edges(best_edge, 3) * weight_reduction_factor;
    
    fprintf('Edge %d (%d->%d) weakened by factor of %e\n', ...
        best_edge, lc_edges(best_edge, 1), lc_edges(best_edge, 2), weight_reduction_factor);
    fprintf('Original info matrix trace: Check lc_measurements for actual values\n');
    fprintf('Modified edge should appear with very low xfw and low RMSE impact\n\n');

    num_lc = size(lc_edges, 1);
    fprintf('Total loop closure edges: %d\n', num_lc);
    fprintf('Total odometry edges: %d\n', size(odom_edges, 1));
    fprintf('\n');  
    
    %% Step 1: Run MAC to get edge priorities
    fprintf('===== STEP 1: Running MAC to prioritize edges =====\n');
    parameter_set = struct('name', 'FW chol shift-invert', ...
                          'alg', @frank_wolfe, ...
                          'eigsolver', 'krylove-chol', ...
                          'rounding', 'madow');
    parameter_sets = {parameter_set};
    
    % Run MAC with all edges to get baseline priorities
    pct = [(size(lc_edges,1) - num_edges_to_remove) / size(lc_edges,1)];
    mac_results = solve_mac(true, pct, odom_edges, lc_edges, num_nodes, parameter_sets);
    
    % Get edge priorities from MAC (xfw values)
    xfw_baseline = mac_results.xfw{1};
    edge_mapping = mac_results.edge_mapping{1};
    
    % Sort edges by xfw (lowest = least important according to MAC)
    % [sorted_xfw, mac_priority_indices] = sort(xfw_baseline, 'ascend');
    
    fprintf('MAC baseline Fiedler value: %.6f\n', mac_results.f_cost(1));
    fprintf('Edge priority range (xfw): [%.4f, %.4f]\n', min(xfw_baseline), max(xfw_baseline));
    fprintf('\n');
    
    %% Step 2: Solve baseline PGO with all edges
    fprintf('===== STEP 2: Solving baseline PGO with all edges =====\n');
    
    % Convert to SE-Sync format
    measurements_full = convert_to_sesync_format(odom_measurements, lc_measurements);
    
    % SE-Sync options
    Manopt_opts.tolgradnorm = 1e-2;
    Manopt_opts.rel_func_tol = 1e-5;
    Manopt_opts.miniter = 1;
    Manopt_opts.maxiter = 300;
    Manopt_opts.maxinner = 500;
    
    SE_Sync_opts.r0 = 5;
    SE_Sync_opts.rmax = 10;
    SE_Sync_opts.eig_comp_rel_tol = 1e-4;
    SE_Sync_opts.min_eig_lower_bound = -1e-3;
    SE_Sync_opts.Cholesky = false;
    
    % Solve baseline
    R_baseline = chordal_initialization(measurements_full);
    num_poses = max(max(measurements_full.edges));
    d = length(measurements_full.t{1});
    Y0_baseline = vertcat(R_baseline, zeros(SE_Sync_opts.r0 - d, num_poses*d));
    
    tic;
    [~, ~, xhat_baseline, Fxhat_baseline, ~, ~] = ...
        SE_Sync(measurements_full, Manopt_opts, SE_Sync_opts, Y0_baseline);
    baseline_time = toc;
    
    fprintf('Baseline PGO cost (Fxhat): %.6f\n', Fxhat_baseline);
    fprintf('Baseline solve time: %.2f seconds\n', baseline_time);
    fprintf('\n');
    
    %% Prepare storage for results
    num_odom = size(odom_edges, 1);
    lc_indices = (num_odom + 1):(num_odom + num_lc);
    
    mac_removal_results = struct();
    mac_removal_results.cost_increase = [];
    mac_removal_results.trajectory_error = [];
    mac_removal_results.num_edges_removed = [];
    mac_removal_results.removed_xfw_sum = [];
    
    random_removal_results = struct();
    random_removal_results.cost_increase = [];
    random_removal_results.trajectory_error = [];
    random_removal_results.num_edges_removed = [];
    random_removal_results.removed_edges_local = {};  % Store which LC edges were removed in each trial
    
    %% Step 3: Use Madow rounding to generate MAC-based edge configurations
    fprintf('===== STEP 3: Applying Madow rounding to MAC priorities =====\n');
    
    % Scale xfw to match desired number of edges to keep
    % xfw should sum to the number of edges we want to keep
    num_edges_to_keep = num_lc - num_edges_to_remove;
    % xfw_scaled = xfw_baseline * (num_edges_to_keep / sum(xfw_baseline));
    xfw_scaled = xfw_baseline;

    fprintf('Target: Keep %d edges, remove %d edges (out of %d LC edges)\n', ...
        num_edges_to_keep, num_edges_to_remove, num_lc);
    fprintf('Scaled xfw sum: %.2f\n', sum(xfw_scaled));
    
    % Run Madow rounding multiple times to get different configurations
    rng(42);  % For reproducibility
    for trial_idx = 1:num_madow_trials
        % Apply Madow rounding
        xfw_rounded = round_madow(xfw_scaled, num_edges_to_keep);
        
        % Find which edges are kept (xfw_rounded = 1) and removed (xfw_rounded = 0)
        edges_kept_local = find(xfw_rounded > 0.5);
        edges_removed_local = find(xfw_rounded < 0.5);
        edges_removed_global = lc_indices(edges_removed_local);
        
        % Verify we're only removing LC edges
        assert(all(edges_removed_global >= num_odom + 1), 'ERROR: MAC trying to remove odometry edge!');
        assert(all(edges_removed_global <= num_odom + num_lc), 'ERROR: MAC edge index out of range!');
        
        fprintf('MAC-Madow Trial %d/%d: Keeping %d edges, removing %d edges (indices: %d-%d)\n', ...
            trial_idx, num_madow_trials, length(edges_kept_local), length(edges_removed_local), ...
            min(edges_removed_global), max(edges_removed_global));
        
        % Create reduced measurements
        keep_indices = true(length(measurements_full.edges(:,1)), 1);
        keep_indices(edges_removed_global) = false;
        
        measurements_reduced = struct();
        measurements_reduced.edges = measurements_full.edges(keep_indices, :);
        measurements_reduced.R = measurements_full.R(keep_indices);
        measurements_reduced.t = measurements_full.t(keep_indices);
        measurements_reduced.kappa = measurements_full.kappa(keep_indices);
        measurements_reduced.tau = measurements_full.tau(keep_indices);
        
        % Check connectivity
        G_reduced = graph(measurements_reduced.edges(:,1), measurements_reduced.edges(:,2));
        bins = conncomp(G_reduced);
        if max(bins) > 1
            fprintf('  SKIPPED: Graph disconnected (%d components)\n', max(bins));
            continue;
        end
        
        % Solve PGO with reduced measurements
        try
            R_reduced = chordal_initialization(measurements_reduced);
            Y0_reduced = vertcat(R_reduced, zeros(SE_Sync_opts.r0 - d, num_poses*d));
            
            [~, ~, xhat_reduced, Fxhat_reduced, ~, ~] = ...
                SE_Sync(measurements_reduced, Manopt_opts, SE_Sync_opts, Y0_reduced);
            
            % Compute metrics
            cost_increase = Fxhat_reduced - Fxhat_baseline;
            trajectory_error = compute_trajectory_rmse(xhat_baseline, xhat_reduced);
            
            % Store results
            mac_removal_results.cost_increase(end+1) = cost_increase;
            mac_removal_results.trajectory_error(end+1) = trajectory_error;
            mac_removal_results.num_edges_removed(end+1) = length(edges_removed_local);
            mac_removal_results.removed_xfw_sum(end+1) = sum(xfw_baseline(edges_removed_local));
            
            fprintf('  Cost increase: %.6f, Trajectory RMSE: %.6f\n', cost_increase, trajectory_error);
        catch ME
            fprintf('  FAILED: %s\n', ME.message);
        end
    end
    
    fprintf('\nMAC-Madow removal completed: %d successful trials\n\n', length(mac_removal_results.cost_increase));
    
    %% Step 4: Remove random edges (matching the same number removed by MAC)
    fprintf('===== STEP 4: Removing random edges =====\n');
    fprintf('Target edges to remove: %d (out of %d LC edges)\n', num_edges_to_remove, num_lc);
    
    rng(43);  % Different seed from MAC trials
    
    for trial_idx = 1:num_random_trials
        % Randomly select LC edges to remove (from local LC indices, not global)
        % random_lc_local_indices = randperm(num_lc, num_edges_to_remove);
        % % Convert to global measurement indices
        % edges_removed_global = lc_indices(random_lc_local_indices);
        random_lc_local_indices = trial_idx;
        edges_removed_global = lc_indices(random_lc_local_indices);

        % Verify we're only removing LC edges (should be between num_odom+1 and num_odom+num_lc)
        assert(all(edges_removed_global >= num_odom + 1), 'ERROR: Trying to remove odometry edge!');
        assert(all(edges_removed_global <= num_odom + num_lc), 'ERROR: Edge index out of range!');
        
        fprintf('Random Trial %d/%d: Removing %d random LC edges (indices: %d-%d)\n', ...
            trial_idx, num_random_trials, num_edges_to_remove, ...
            min(edges_removed_global), max(edges_removed_global));
        
        % Create reduced measurements
        keep_indices = true(length(measurements_full.edges(:,1)), 1);
        keep_indices(edges_removed_global) = false;
        
        measurements_reduced = struct();
        measurements_reduced.edges = measurements_full.edges(keep_indices, :);
        measurements_reduced.R = measurements_full.R(keep_indices);
        measurements_reduced.t = measurements_full.t(keep_indices);
        measurements_reduced.kappa = measurements_full.kappa(keep_indices);
        measurements_reduced.tau = measurements_full.tau(keep_indices);
        
        % Check connectivity
        G_reduced = graph(measurements_reduced.edges(:,1), measurements_reduced.edges(:,2));
        bins = conncomp(G_reduced);
        if max(bins) > 1
            fprintf('  SKIPPED: Graph disconnected (%d components)\n', max(bins));
            continue;
        end
        
        % Solve PGO with reduced measurements
        try
            R_reduced = chordal_initialization(measurements_reduced);
            Y0_reduced = vertcat(R_reduced, zeros(SE_Sync_opts.r0 - d, num_poses*d));
            
            [~, ~, xhat_reduced, Fxhat_reduced, ~, ~] = ...
                SE_Sync(measurements_reduced, Manopt_opts, SE_Sync_opts, Y0_reduced);
            
            % Compute metrics
            cost_increase = Fxhat_reduced - Fxhat_baseline;
            trajectory_error = compute_trajectory_rmse(xhat_baseline, xhat_reduced);
            
            % Store results
            random_removal_results.cost_increase(end+1) = cost_increase;
            random_removal_results.trajectory_error(end+1) = trajectory_error;
            random_removal_results.num_edges_removed(end+1) = num_edges_to_remove;
            random_removal_results.removed_edges_local{end+1} = random_lc_local_indices;  % Store local LC indices
            
            fprintf('  Cost increase: %.6f, Trajectory RMSE: %.6f\n', cost_increase, trajectory_error);
        catch ME
            fprintf('  FAILED: %s\n', ME.message);
        end
    end
    
    fprintf('\nRandom removal completed: %d successful trials\n\n', length(random_removal_results.cost_increase));
    
    %% Step 5: Compute edge importance metrics
    fprintf('===== STEP 5: Computing edge importance metrics =====\n');
    
    % Compute average RMSE per edge for random removal
    edge_rmse_sum = zeros(num_lc, 1);
    edge_rmse_count = zeros(num_lc, 1);
    
    edge_cost_increase = zeros(num_lc, 1);
    for trial_idx = 1:length(random_removal_results.removed_edges_local)
        removed_edges = random_removal_results.removed_edges_local{trial_idx};
        rmse_value = random_removal_results.trajectory_error(trial_idx);
        edge_cost = random_removal_results.cost_increase(trial_idx);

        for edge_idx = removed_edges
            edge_rmse_sum(edge_idx) = edge_rmse_sum(edge_idx) + rmse_value;
            edge_rmse_count(edge_idx) = edge_rmse_count(edge_idx) + 1;
            edge_cost_increase(edge_idx) = edge_cost_increase(edge_idx)+edge_cost;
        end
    end
    
    % Average RMSE for each edge
    edge_rmse_avg = zeros(num_lc, 1);
    edge_avg_cost_increase = zeros(num_lc,1);
    for i = 1:num_lc
        if edge_rmse_count(i) > 0
            edge_rmse_avg(i) = edge_rmse_sum(i) / edge_rmse_count(i);
            edge_avg_cost_increase(i) = edge_cost_increase(i) / edge_rmse_count(i);
        end
    end
    
    
    fprintf('Computed average RMSE for %d/%d LC edges\n', sum(edge_rmse_count > 0), num_lc);
    
    % DEBUG: Check the intentionally weakened edge
    fprintf('\n===== DEBUG: Checking weakened edge %d =====\n', best_edge);
    fprintf('MAC xfw value for edge %d: %.6f (rank: %d/%d when sorted ascending)\n', ...
        best_edge, xfw_baseline(best_edge), ...
        sum(xfw_baseline < xfw_baseline(best_edge)) + 1, num_lc);
    
    if edge_rmse_count(best_edge) > 0
        fprintf('Random trials: Edge %d was removed %d times\n', best_edge, edge_rmse_count(best_edge));
        fprintf('Avg RMSE when edge %d removed: %.6f\n', best_edge, edge_rmse_avg(best_edge));
        
        % Find rank among tested edges
        tested_edges = find(edge_rmse_count > 0);
        rmse_of_tested = edge_rmse_avg(tested_edges);
        [~, sort_idx] = sort(rmse_of_tested, 'ascend');
        rank_in_tested = find(tested_edges(sort_idx) == best_edge);
        
        fprintf('Rank among %d tested edges: %d (sorted ascending by RMSE)\n', ...
            length(tested_edges), rank_in_tested);
        
        if rank_in_tested <= num_edges_to_remove
            fprintf('✓ Edge %d IS in the bottom %d edges by RMSE\n', best_edge, num_edges_to_remove);
        else
            fprintf('✗ Edge %d is NOT in the bottom %d edges by RMSE\n', best_edge, num_edges_to_remove);
        end
    else
        fprintf('✗ Edge %d was NEVER removed in random trials (bad luck!)\n', best_edge);
        fprintf('   With %d trials removing %d edges each, probability of missing: %.2f%%\n', ...
            num_random_trials, num_edges_to_remove, ...
            100 * (1 - num_edges_to_remove/num_lc)^num_random_trials);
    end
    fprintf('Expected: Rank close to 1 (lowest RMSE = least impact)\n');
    fprintf('============================================\n\n');
    
    fprintf('\n');
    
    %% Step 6: Save results
    results_filename = sprintf('edge_removal_comparison_%s.mat', strrep(path, '.g2o', ''));
    save(fullfile(data_dir, results_filename), ...
        'mac_removal_results', 'random_removal_results', ...
        'Fxhat_baseline', 'xhat_baseline', 'num_edges_to_remove', 'xfw_baseline', ...
        'lc_edges', 'edge_rmse_avg', 'edge_rmse_count');
    fprintf('Results saved to: %s\n\n', fullfile(data_dir, results_filename));
    
    %% Step 7: Generate visualizations
    fprintf('===== STEP 7: Generating visualizations =====\n');
    
    % Figure 1: Cost increase histograms
    figure('Position', [100, 100, 1200, 500]);
    
    subplot(1, 2, 1);
    histogram(mac_removal_results.cost_increase, 20, 'FaceColor', [0.2, 0.6, 0.8], 'EdgeColor', 'none');
    hold on;
    xline(median(mac_removal_results.cost_increase), 'r--', 'LineWidth', 2);
    xlabel('Cost Increase (Fxhat)', 'FontSize', 12);
    ylabel('Frequency', 'FontSize', 12);
    title('MAC-Madow Edge Selection', 'FontSize', 14);
    legend({'Distribution', sprintf('Median: %.4f', median(mac_removal_results.cost_increase))}, ...
        'Location', 'best');
    grid on;
    
    subplot(1, 2, 2);
    histogram(random_removal_results.cost_increase, 20, 'FaceColor', [0.8, 0.4, 0.2], 'EdgeColor', 'none');
    hold on;
    xline(median(random_removal_results.cost_increase), 'r--', 'LineWidth', 2);
    xlabel('Cost Increase (Fxhat)', 'FontSize', 12);
    ylabel('Frequency', 'FontSize', 12);
    title('Random Edge Removal', 'FontSize', 14);
    legend({'Distribution', sprintf('Median: %.4f', median(random_removal_results.cost_increase))}, ...
        'Location', 'best');
    grid on;
    
    sgtitle('Comparison of Cost Increase: MAC vs Random Edge Removal', 'FontSize', 16, 'FontWeight', 'bold');
    
    % Save figure
    saveas(gcf, fullfile(data_dir, sprintf('cost_increase_comparison_%s.png', strrep(path, '.g2o', ''))));
    
    % Figure 2: Trajectory error histograms
    figure('Position', [100, 100, 1200, 500]);
    
    subplot(1, 2, 1);
    histogram(mac_removal_results.trajectory_error, 20, 'FaceColor', [0.2, 0.6, 0.8], 'EdgeColor', 'none');
    hold on;
    mac_traj_error = mac_removal_results.trajectory_error;
    mac_median = median(mac_traj_error(~isnan(mac_traj_error)));
    xline(mac_median, 'r--', 'LineWidth', 2);
    xlabel('Trajectory RMSE vs Baseline', 'FontSize', 12);
    ylabel('Frequency', 'FontSize', 12);
    title('MAC-Madow Edge Selection', 'FontSize', 14);
    legend({'Distribution', sprintf('Median: %.4f', mac_median)}, ...
        'Location', 'best');
    grid on;
    
    subplot(1, 2, 2);
    histogram(random_removal_results.trajectory_error, 20, 'FaceColor', [0.8, 0.4, 0.2], 'EdgeColor', 'none');
    hold on;
    rng_traj_error = random_removal_results.trajectory_error;
    rng_median = median(rng_traj_error(~isnan(rng_traj_error)));
    xline(rng_median, 'r--', 'LineWidth', 2);
    xlabel('Trajectory RMSE vs Baseline', 'FontSize', 12);
    ylabel('Frequency', 'FontSize', 12);
    title('Random Edge Removal', 'FontSize', 14);
    legend({'Distribution', sprintf('Median: %.4f', rng_median)}, ...
        'Location', 'best');
    grid on;
    
    sgtitle('Comparison of Trajectory Error: MAC vs Random Edge Removal', 'FontSize', 16, 'FontWeight', 'bold');
    
    % Save figure
    saveas(gcf, fullfile(data_dir, sprintf('trajectory_error_comparison_%s.png', strrep(path, '.g2o', ''))));
    
    % Figure 3: Combined box plots
    % figure('Position', [100, 100, 1200, 500]);
    % 
    % subplot(1, 2, 1);
    % data_cost = [mac_removal_results.cost_increase', random_removal_results.cost_increase'];
    % boxplot(data_cost, {'MAC-Madow', 'Random'});
    % ylabel('Cost Increase (Fxhat)', 'FontSize', 12);
    % title('Cost Increase Comparison', 'FontSize', 14);
    % grid on;
    % 
    % subplot(1, 2, 2);
    % data_traj = [mac_removal_results.trajectory_error', random_removal_results.trajectory_error'];
    % boxplot(data_traj, {'MAC-Madow', 'Random'});
    % ylabel('Trajectory RMSE', 'FontSize', 12);
    % title('Trajectory Error Comparison', 'FontSize', 14);
    % grid on;
    % 
    % sgtitle('Statistical Comparison: MAC vs Random Edge Removal', 'FontSize', 16, 'FontWeight', 'bold');
    % 
    % % Save figure
    % saveas(gcf, fullfile(data_dir, sprintf('boxplot_comparison_%s.png', strrep(path, '.g2o', ''))));
    
    % Figure 4: Edge Importance Matrices
    fprintf('Creating edge importance matrices...\n');
    
    % Create adjacency-style matrices for visualization
    % For MAC: use unrounded xfw values
    % For Random: use precomputed average RMSE (from Step 5)
    
    % Configuration: only show edges that would be removed (least important)
    num_edges_to_show = num_edges_to_remove;
    
    % Find the bottom num_edges_to_remove least important edges for MAC (lowest xfw)
    [~, mac_sorted_indices] = sort(xfw_baseline, 'ascend');  % Sort ascending (lowest first)
    mac_bottom_edges = mac_sorted_indices(1:min(num_edges_to_show, num_lc));
    
    % Find the bottom num_edges_to_remove least important edges for Random (lowest avg RMSE)
    % [sorted_rmse, random_sorted_indices] = sort(edge_rmse_avg, 'ascend');  % Sort ascending (lowest first)
    [sorted_rmse, random_sorted_indices] = sort(edge_avg_cost_increase, 'ascend');  % Sort ascending (lowest first)

    % Only consider edges that were tested
    tested_indices = find(edge_rmse_count > 0);
    random_sorted_tested = random_sorted_indices(ismember(random_sorted_indices, tested_indices));
    random_bottom_edges = random_sorted_tested(1:min(num_edges_to_show, length(random_sorted_tested)));
    
    % DEBUG: Check if weakened edge is in the bottom list
    fprintf('DEBUG: Weakened edge %d in random bottom list? %s\n', ...
        best_edge, mat2str(ismember(best_edge, random_bottom_edges)));
    fprintf('DEBUG: First 5 bottom edges by RMSE: ');
    for i = 1:min(5, length(random_bottom_edges))
        edge_idx = random_bottom_edges(i);
        fprintf('%d (RMSE=%.6f) ', edge_idx, edge_rmse_avg(edge_idx));
    end
    fprintf('\n');
    
    % Create matrices showing edge importance (only for edges to be removed)
    % Each LC edge connects two nodes, so we'll create a sparse matrix
    mac_edge_matrix = sparse(num_nodes, num_nodes);
    random_edge_matrix = sparse(num_nodes, num_nodes);

    % Only populate matrices with least important edges (candidates for removal)
    for i = mac_bottom_edges'
        from_node = lc_edges(i, 1);
        to_node = lc_edges(i, 2);
        
        % MAC importance: xfw value (lower = less important, candidate for removal)
        mac_edge_matrix(from_node, to_node) = 1;
        mac_edge_matrix(to_node, from_node) = 1;  % Symmetric
    end
    
    for i = random_bottom_edges'
        from_node = lc_edges(i, 1);
        to_node = lc_edges(i, 2);
        
        % Random importance: average RMSE when removed (lower = less impact when removed)
        random_edge_matrix(from_node, to_node) = 1;
        random_edge_matrix(to_node, from_node) = 1;  % Symmetric
    end
    
    fprintf('  MAC: Showing bottom %d/%d edges (lowest xfw - candidates for removal)\n', length(mac_bottom_edges), num_lc);
    fprintf('  Random: Showing bottom %d/%d edges (lowest avg RMSE - least impact when removed)\n', length(random_bottom_edges), num_lc);
    
    % Plot the matrices
    figure('Position', [100, 100, 1400, 600]);
    
    subplot(1, 2, 1);
    imagesc(full(mac_edge_matrix));
    colorbar;
    colormap('hot');
    xlabel('Node ID', 'FontSize', 12);
    ylabel('Node ID', 'FontSize', 12);
    title(sprintf('MAC: %d Least Important Edges (lowest xfw)', length(mac_bottom_edges)), 'FontSize', 14);
    axis square;
    set(gca, 'FontSize', 10);
    
    subplot(1, 2, 2);
    imagesc(full(random_edge_matrix));
    colorbar;
    colormap('hot');
    xlabel('Node ID', 'FontSize', 12);
    ylabel('Node ID', 'FontSize', 12);
    title(sprintf('Random: %d Least Important Edges (lowest Avg RMSE)', length(random_bottom_edges)), 'FontSize', 14);
    axis square;
    set(gca, 'FontSize', 10);
    
    sgtitle('Edges Candidates for Removal: MAC vs Random (Least Important Only)', 'FontSize', 16, 'FontWeight', 'bold');
    
    % Save figure
    saveas(gcf, fullfile(data_dir, sprintf('edge_importance_matrices_%s.png', strrep(path, '.g2o', ''))));
    
    % Figure 5: Edge importance comparison as scatter plot
    % Compare MAC xfw vs Random average RMSE for each edge
    figure('Position', [100, 100, 800, 600]);
    
    % Filter out edges that were never removed in random trials
    edges_tested = edge_rmse_count > 0;
    
    scatter(xfw_baseline(edges_tested), edge_rmse_avg(edges_tested), 50, 'filled', 'MarkerFaceAlpha', 0.6);
    xlabel('MAC Edge Priority (xfw)', 'FontSize', 12);
    ylabel('Avg RMSE when Edge Removed (Random trials)', 'FontSize', 12);
    title('MAC Priority vs Empirical Importance', 'FontSize', 14);
    grid on;
    
    % Add correlation if we have enough data points
    if sum(edges_tested) > 2
        valid_xfw = xfw_baseline(edges_tested);
        valid_rmse = edge_rmse_avg(edges_tested);
        corr_val = corr(valid_xfw, valid_rmse);
        text(0.05, 0.95, sprintf('Correlation: %.4f\nEdges tested: %d/%d', corr_val, sum(edges_tested), num_lc), ...
            'Units', 'normalized', 'FontSize', 12, 'BackgroundColor', 'white', 'VerticalAlignment', 'top');
    end
    
    % Save figure
    saveas(gcf, fullfile(data_dir, sprintf('edge_priority_correlation_%s.png', strrep(path, '.g2o', ''))));
    
    fprintf('Edge importance analysis complete.\n\n');
    
    %% Print summary statistics
    fprintf('\n===== SUMMARY STATISTICS =====\n');
    fprintf('\nMAC-Madow Removal (n=%d trials, removing %d/%d LC edges):\n', ...
        length(mac_removal_results.cost_increase), num_edges_to_remove, num_lc);
    fprintf('  Cost Increase: Mean=%.6f, Median=%.6f, Std=%.6f\n', ...
        mean(mac_removal_results.cost_increase), ...
        median(mac_removal_results.cost_increase), ...
        std(mac_removal_results.cost_increase));
    fprintf('  Trajectory RMSE: Mean=%.6f, Median=%.6f, Std=%.6f\n', ...
        mean(mac_removal_results.trajectory_error), ...
        median(mac_removal_results.trajectory_error), ...
        std(mac_removal_results.trajectory_error));
    
    fprintf('\nRandom Removal (n=%d trials, removing %d/%d LC edges):\n', ...
        length(random_removal_results.cost_increase), num_edges_to_remove, num_lc);
    fprintf('  Cost Increase: Mean=%.6f, Median=%.6f, Std=%.6f\n', ...
        mean(random_removal_results.cost_increase), ...
        median(random_removal_results.cost_increase), ...
        std(random_removal_results.cost_increase));
    fprintf('  Trajectory RMSE: Mean=%.6f, Median=%.6f, Std=%.6f\n', ...
        mean(random_removal_results.trajectory_error), ...
        median(random_removal_results.trajectory_error), ...
        std(random_removal_results.trajectory_error));
    
    fprintf('\nRelative Performance:\n');
    cost_ratio = median(mac_removal_results.cost_increase) / median(random_removal_results.cost_increase);
    traj_ratio = median(mac_removal_results.trajectory_error) / median(random_removal_results.trajectory_error);
    fprintf('  MAC/Random Cost Ratio: %.4f (%.1f%% %s)\n', ...
        cost_ratio, abs(1-cost_ratio)*100, ternary(cost_ratio < 1, 'lower', 'higher'));
    fprintf('  MAC/Random Trajectory Ratio: %.4f (%.1f%% %s)\n', ...
        traj_ratio, abs(1-traj_ratio)*100, ternary(traj_ratio < 1, 'lower', 'higher'));
    
    fprintf('\n');
end

fprintf('All datasets processed successfully!\n');

%% Helper Functions

function rmse = compute_trajectory_rmse(xhat_baseline, xhat_reduced)
    % Compute RMSE between two trajectory estimates
    % Combines both translation and rotation differences
    
    t_baseline = xhat_baseline.t;
    t_reduced = xhat_reduced.t;
    R_baseline = xhat_baseline.R;
    R_reduced = xhat_reduced.R;
    
    num_poses = size(t_baseline, 2);
    
    % Translation RMSE
    t_diff_squared = sum(sum((t_baseline - t_reduced).^2));
    t_rmse = sqrt(t_diff_squared / (size(t_baseline, 1) * num_poses));
    
    % Rotation RMSE (Frobenius norm)
    r_diff_squared = 0;
    for i = 1:num_poses
        R_base_i = R_baseline(:, 3*(i-1)+1:3*i);
        R_red_i = R_reduced(:, 3*(i-1)+1:3*i);
        r_diff_squared = r_diff_squared + sum(sum((R_base_i - R_red_i).^2));
    end
    r_rmse = sqrt(r_diff_squared / (num_poses * 9));
    
    % Combined RMSE
    rmse = t_rmse + r_rmse;
end

function result = ternary(condition, true_val, false_val)
    % Simple ternary operator
    if condition
        result = true_val;
    else
        result = false_val;
    end
end
