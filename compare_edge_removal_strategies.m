clear all, close all;
addpath('fw')
addpath('utils')
addpath('utils/rounding/')
addpath('')

%% Configuration
% data_dir = 'data/short_bridge/';
% paths = {'pose_graph_19700101_001041_454.g2o'};
data_dir = 'data/mit/';
paths = {'MIT.g2o'};
% data_dir = 'data/Intel/';
% paths = {'intel.g2o'};
% data_dir = 'data/CSAIL/';
% paths = {'CSAIL.g2o'};
% Simplified: Always remove 1 edge at a time and sweep through all edges
num_edges_to_remove = 1;  % Fixed: always remove 1 edge at a time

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
    best_edge = 1;
    if best_edge == 0
        best_edge = 1;  % Avoid zero index
    end
    
    fprintf('Intentionally weakening edge %d to make it candidate for removal\n', best_edge);
    
    % Make this edge have very low confidence (weak information)
    weight_reduction_factor = 1e-5;  % Make it 1 millionth as important
    
    % Update the information matrix (make it much smaller = less confident)
    % lc_measurements{best_edge}.info_matrix = lc_measurements{best_edge}.info_matrix * weight_reduction_factor;
    % lc_measurements{best_edge}.weight = lc_measurements{best_edge}.weight * weight_reduction_factor;
    % lc_measurements{best_edge}.trans_precision = lc_measurements{best_edge}.trans_precision  * weight_reduction_factor;
    % lc_measurements{best_edge}.rot_precision = lc_measurements{best_edge}.rot_precision  * weight_reduction_factor;
    
    for i = 1:length(lc_measurements)
        if i ~= best_edge
            lc_measurements{i}.trans_precision =   1;
            lc_measurements{i}.rot_precision = 1;
        else
            lc_measurements{i}.trans_precision =  weight_reduction_factor;
            lc_measurements{i}.rot_precision = weight_reduction_factor;
        end
    end
    % Update lc_edges weight column for consistency
    lc_edges(:, 3) =  1;
    lc_edges(best_edge, 3) = weight_reduction_factor;
    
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
    % pct = [(size(lc_edges,1) - num_edges_to_remove) / size(lc_edges,1)];
    mac_results = solve_mac(true, num_edges_to_remove, odom_edges, lc_edges, num_nodes, parameter_sets);
    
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
    
    % Construct L(G^rho) for the full measurement set to evaluate rotation objectives
    fprintf('Constructing rotation graph Laplacian (LGrho) for full measurements...\n');
    LGrho_full = construct_LGrho(measurements_full);
    
    % Evaluate baseline rotation objective
    R_baseline_mat = xhat_baseline.R;  % This is already the rotation block
    rot_cost_baseline = evaluate_sesync_rotation_objective(LGrho_full, R_baseline_mat);
    fprintf('Baseline rotation objective: %.6f\n', rot_cost_baseline);
    
    % Compute baseline covariance trace
    fprintf('Computing baseline covariance trace...\n');
    cov_trace_baseline = compute_covariance_trace(measurements_full);
    fprintf('Baseline covariance trace: %.6f\n', cov_trace_baseline);
    fprintf('\n');
    
    %% Prepare storage for results
    num_odom = size(odom_edges, 1);
    lc_indices = (num_odom + 1):(num_odom + num_lc);
    
    % Store results for each edge removal
    exhaustive_removal_results = struct();
    exhaustive_removal_results.edge_idx = [];  % Which LC edge was removed (1 to num_lc)
    exhaustive_removal_results.cost_increase = [];
    exhaustive_removal_results.trajectory_error = [];
    exhaustive_removal_results.xfw_value = [];  % MAC priority for this edge
    exhaustive_removal_results.rot_cost = [];  % SE-Sync rotation objective
    exhaustive_removal_results.cov_trace = [];  % Covariance trace
    
    %% Step 3: Exhaustively remove each edge one at a time
    fprintf('===== STEP 3: Exhaustively removing each LC edge one at a time =====\n');
    fprintf('Testing %d loop closure edges\n\n', num_lc);
    
    for edge_idx = 1:num_lc
        % Remove this specific LC edge
        edge_removed_global = lc_indices(edge_idx);
        
        fprintf('Trial %d/%d: Removing LC edge %d (nodes %d->%d, global index %d)\n', ...
            edge_idx, num_lc, edge_idx, ...
            lc_edges(edge_idx, 1), lc_edges(edge_idx, 2), edge_removed_global);
        
        % Create reduced measurements
        keep_indices = true(length(measurements_full.edges(:,1)), 1);
        keep_indices(edge_removed_global) = false;
        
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
            
            % Evaluate rotation objective using the FULL LGrho matrix
            R_reduced_mat = xhat_reduced.R;
            rot_cost_reduced = evaluate_sesync_rotation_objective(LGrho_full, R_reduced_mat);
            
            % Compute covariance trace for reduced measurements
            cov_trace_reduced = compute_covariance_trace(measurements_reduced);
            
            % Store results
            exhaustive_removal_results.edge_idx(end+1) = edge_idx;
            exhaustive_removal_results.cost_increase(end+1) = cost_increase;
            exhaustive_removal_results.trajectory_error(end+1) = trajectory_error;
            exhaustive_removal_results.xfw_value(end+1) = xfw_baseline(edge_idx);
            exhaustive_removal_results.rot_cost(end+1) = rot_cost_reduced;
            exhaustive_removal_results.cov_trace(end+1) = cov_trace_reduced;
            
            fprintf('  Cost: %.6f, RMSE: %.6f, Rot: %.6f, Cov: %.6f, xfw: %.6f\n', ...
                cost_increase, trajectory_error, rot_cost_reduced, cov_trace_reduced, xfw_baseline(edge_idx));
        catch ME
            fprintf('  FAILED: %s\n', ME.message);
        end
    end
    
    fprintf('\nExhaustive removal completed: %d/%d successful trials\n\n', ...
        length(exhaustive_removal_results.edge_idx), num_lc);
    
    %% Step 4: Compute edge importance metrics (already have all data!)
    fprintf('===== STEP 4: Computing edge importance metrics =====\n');
    
    % Create per-edge arrays for easier analysis
    % Initialize with NaN for edges that caused disconnected graphs
    edge_rmse = nan(num_lc, 1);
    edge_cost_increase = nan(num_lc, 1);
    edge_rot_cost = nan(num_lc, 1);
    edge_cov_trace = nan(num_lc, 1);
    
    % Fill in data for successfully tested edges
    for i = 1:length(exhaustive_removal_results.edge_idx)
        edge_idx = exhaustive_removal_results.edge_idx(i);
        edge_rmse(edge_idx) = exhaustive_removal_results.trajectory_error(i);
        edge_cost_increase(edge_idx) = exhaustive_removal_results.cost_increase(i);
        edge_rot_cost(edge_idx) = exhaustive_removal_results.rot_cost(i);
        edge_cov_trace(edge_idx) = exhaustive_removal_results.cov_trace(i);
    end
    
    % Compute covariance reduction for each edge
    % Lower cov_trace = better (tighter uncertainty)
    % So edges that increase cov_trace the most when removed are most important
    edge_cov_increase = edge_cov_trace - cov_trace_baseline;
    
    num_successful = sum(~isnan(edge_rot_cost));
    num_failed = num_lc - num_successful;
    
    fprintf('Successfully tested: %d/%d edges\n', num_successful, num_lc);
    fprintf('Failed (disconnected): %d/%d edges\n', num_failed, num_lc);
    
    % DEBUG: Check the intentionally weakened edge
    fprintf('\n===== DEBUG: Checking weakened edge %d =====\n', best_edge);
    fprintf('MAC xfw value for edge %d: %.6f (rank: %d/%d when sorted ascending)\n', ...
        best_edge, xfw_baseline(best_edge), ...
        sum(xfw_baseline < xfw_baseline(best_edge)) + 1, num_lc);
    
    if ~isnan(edge_rot_cost(best_edge))
        fprintf('Empirical rotation cost when edge %d removed: %.6f\n', best_edge, edge_rot_cost(best_edge));
        fprintf('Empirical cost increase (Fxhat) when edge %d removed: %.6f\n', best_edge, edge_cost_increase(best_edge));
        
        % Find rank among tested edges by rotation cost
        tested_edges = find(~isnan(edge_rot_cost));
        rot_cost_of_tested = edge_rot_cost(tested_edges);
        [~, sort_idx] = sort(rot_cost_of_tested, 'ascend');
        rank_in_tested = find(tested_edges(sort_idx) == best_edge);
        
        fprintf('Rank among %d tested edges: %d (sorted ascending by rotation cost)\n', ...
            length(tested_edges), rank_in_tested);
        
        if rank_in_tested <= num_edges_to_remove
            fprintf('✓ Edge %d IS in the bottom %d edges by rotation cost\n', best_edge, num_edges_to_remove);
        else
            fprintf('✗ Edge %d is NOT in the bottom %d edges by rotation cost\n', best_edge, num_edges_to_remove);
        end
    else
        fprintf('✗ Edge %d removal caused disconnected graph!\n', best_edge);
    end
    fprintf('Expected: Rank close to 1 (lowest rotation cost = least impact)\n');
    fprintf('============================================\n\n');
    
    fprintf('\n');
    
    %% Step 5: Save results
    results_filename = sprintf('edge_removal_exhaustive_%s.mat', strrep(path, '.g2o', ''));
    save(fullfile(data_dir, results_filename), ...
        'exhaustive_removal_results', ...
        'Fxhat_baseline', 'xhat_baseline', 'rot_cost_baseline', 'cov_trace_baseline', ...
        'num_edges_to_remove', 'xfw_baseline', ...
        'lc_edges', 'edge_rmse', 'edge_cost_increase', 'edge_rot_cost', 'edge_cov_trace', 'edge_cov_increase', ...
        'LGrho_full');
    fprintf('Results saved to: %s\n\n', fullfile(data_dir, results_filename));
    
    %% Step 6: Generate visualizations
    fprintf('===== STEP 6: Generating visualizations =====\n');
    
    % Filter to only successfully tested edges (non-NaN)
    valid_idx = ~isnan(edge_rot_cost);
    valid_xfw = xfw_baseline(valid_idx);
    valid_rmse = edge_rmse(valid_idx);
    valid_cost = edge_cost_increase(valid_idx);
    valid_rot_cost = edge_rot_cost(valid_idx);
    valid_edge_nums = find(valid_idx);
    
    fprintf('Plotting data for %d/%d successfully tested edges\n', sum(valid_idx), num_lc);
    
    % Figure 1: Correlation plot - xfw vs rotation cost (primary metric)
    figure('Position', [100, 100, 1000, 1200]);
    
    subplot(3, 1, 1);
    scatter(valid_xfw, valid_rot_cost, 50, 'filled', 'MarkerFaceAlpha', 0.6);
    xlabel('MAC Edge Priority (xfw)', 'FontSize', 12);
    ylabel('Rotation Cost when Edge Removed', 'FontSize', 12);
    title('MAC Priority vs SE-Sync Rotation Objective', 'FontSize', 14);
    grid on;
    
    % Add correlation coefficient
    if length(valid_xfw) > 2
        corr_val_rot = corr(valid_xfw, valid_rot_cost);
        text(0.05, 0.95, sprintf('Correlation: %.4f\nEdges tested: %d/%d', corr_val_rot, sum(valid_idx), num_lc), ...
            'Units', 'normalized', 'FontSize', 12, 'BackgroundColor', 'white', 'VerticalAlignment', 'top');
    end
    
    % Highlight weakened edge if it was tested
    if ~isnan(edge_rot_cost(best_edge))
        hold on;
        scatter(xfw_baseline(best_edge), edge_rot_cost(best_edge), 200, 'r', 'p', 'filled', 'LineWidth', 2);
        legend('All edges', sprintf('Weakened edge %d', best_edge), 'Location', 'best');
    end
    
    subplot(3, 1, 2);
    scatter(valid_xfw, valid_cost, 50, 'filled', 'MarkerFaceAlpha', 0.6, 'MarkerFaceColor', [0.8, 0.4, 0.2]);
    xlabel('MAC Edge Priority (xfw)', 'FontSize', 12);
    ylabel('Cost Increase (Fxhat) when Edge Removed', 'FontSize', 12);
    title('MAC Priority vs Empirical Cost Impact', 'FontSize', 14);
    grid on;
    
    % Add correlation coefficient
    if length(valid_xfw) > 2
        corr_val = corr(valid_xfw, valid_cost);
        text(0.05, 0.95, sprintf('Correlation: %.4f', corr_val), ...
            'Units', 'normalized', 'FontSize', 12, 'BackgroundColor', 'white', 'VerticalAlignment', 'top');
    end
    
    % Highlight weakened edge if it was tested
    if ~isnan(edge_cost_increase(best_edge))
        hold on;
        scatter(xfw_baseline(best_edge), edge_cost_increase(best_edge), 200, 'r', 'p', 'filled', 'LineWidth', 2);
        legend('All edges', sprintf('Weakened edge %d', best_edge), 'Location', 'best');
    end
    
    subplot(3, 1, 3);
    scatter(valid_xfw, valid_rmse, 50, 'filled', 'MarkerFaceAlpha', 0.6, 'MarkerFaceColor', [0.4, 0.7, 0.4]);
    xlabel('MAC Edge Priority (xfw)', 'FontSize', 12);
    ylabel('Trajectory RMSE when Edge Removed', 'FontSize', 12);
    title('MAC Priority vs Empirical Trajectory Impact', 'FontSize', 14);
    grid on;
    
    % Add correlation coefficient
    if length(valid_xfw) > 2
        corr_val_rmse = corr(valid_xfw, valid_rmse);
        text(0.05, 0.95, sprintf('Correlation: %.4f', corr_val_rmse), ...
            'Units', 'normalized', 'FontSize', 12, 'BackgroundColor', 'white', 'VerticalAlignment', 'top');
    end
    
    % Highlight weakened edge if it was tested
    if ~isnan(edge_rmse(best_edge))
        hold on;
        scatter(xfw_baseline(best_edge), edge_rmse(best_edge), 200, 'r', 'p', 'filled', 'LineWidth', 2);
        legend('All edges', sprintf('Weakened edge %d', best_edge), 'Location', 'best');
    end
    
    sgtitle('Exhaustive Edge Removal: MAC Predictions vs Empirical Measurements', 'FontSize', 16, 'FontWeight', 'bold');
    
    % Save figure
    saveas(gcf, fullfile(data_dir, sprintf('exhaustive_correlation_%s.png', strrep(path, '.g2o', ''))));
    
    % Figure 2: Edge importance matrices
    fprintf('Creating edge importance matrices...\n');
    
    % Configuration: show least important edges (candidates for removal)
    num_edges_to_show = 1; 
    
    % Find bottom edges by MAC (lowest xfw)
    [~, mac_sorted_indices] = sort(xfw_baseline, 'ascend');
    mac_bottom_edges = mac_sorted_indices(1:num_edges_to_show);
    
    % Find bottom edges by empirical rotation cost (lowest rot cost = least impact)
    [~, emp_sorted_indices] = sort(edge_rot_cost, 'ascend', 'MissingPlacement', 'last');
    emp_tested_indices = emp_sorted_indices(~isnan(edge_rot_cost(emp_sorted_indices)));
    emp_bottom_edges = emp_tested_indices(1:min(num_edges_to_show, length(emp_tested_indices)));
    
    % Create sparse adjacency matrices
    mac_edge_matrix = sparse(num_nodes, num_nodes);
    emp_edge_matrix = sparse(num_nodes, num_nodes);
    
    for i = mac_bottom_edges'
        from_node = lc_edges(i, 1);
        to_node = lc_edges(i, 2);
        mac_edge_matrix(from_node, to_node) = 1;
        mac_edge_matrix(to_node, from_node) = 1;
    end
    
    for i = emp_bottom_edges'
        from_node = lc_edges(i, 1);
        to_node = lc_edges(i, 2);
        emp_edge_matrix(from_node, to_node) = 1;
        emp_edge_matrix(to_node, from_node) = 1;
    end
    
    fprintf('  MAC: Showing bottom %d edges (lowest xfw)\n', length(mac_bottom_edges));
    fprintf('  Empirical: Showing bottom %d edges (lowest rotation cost)\n', length(emp_bottom_edges));
    
    % Check overlap
    overlap = intersect(mac_bottom_edges, emp_bottom_edges);
    fprintf('  Overlap: %d/%d edges agree\n', length(overlap), num_edges_to_show);
    
    % Plot matrices
    figure('Position', [100, 100, 1400, 600]);
    
    subplot(1, 2, 1);
    imagesc(full(mac_edge_matrix));
    colorbar;
    colormap('hot');
    xlabel('Node ID', 'FontSize', 12);
    ylabel('Node ID', 'FontSize', 12);
    title(sprintf('MAC: %d Least Important Edges (lowest xfw)', length(mac_bottom_edges)), 'FontSize', 14);
    axis square;
    
    subplot(1, 2, 2);
    imagesc(full(emp_edge_matrix));
    colorbar;
    colormap('hot');
    xlabel('Node ID', 'FontSize', 12);
    ylabel('Node ID', 'FontSize', 12);
    title(sprintf('Empirical: %d Least Important Edges (lowest rotation cost)', length(emp_bottom_edges)), 'FontSize', 14);
    axis square;
    
    sgtitle(sprintf('Edge Removal Candidates (Overlap: %d/%d agree)', length(overlap), num_edges_to_show), ...
        'FontSize', 16, 'FontWeight', 'bold');
    
    % Save figure
    saveas(gcf, fullfile(data_dir, sprintf('edge_matrices_%s.png', strrep(path, '.g2o', ''))));
    
    % Figure 3: Covariance reduction matrix
    fprintf('Creating covariance reduction matrix...\n');
    
    % Configuration: show edges that most reduce covariance (highest cov_increase)
    num_edges_to_show_cov = 1;
    
    % Find top edges by MAC (highest xfw = most important for connectivity)
    [~, mac_sorted_desc] = sort(xfw_baseline, 'descend');
    mac_top_edges = mac_sorted_desc(1:num_edges_to_show_cov);
    
    % Find top edges by covariance increase (highest cov_increase = most reduce uncertainty)
    % These are edges whose removal increases covariance the most
    [~, cov_sorted_indices] = sort(edge_cov_increase, 'descend', 'MissingPlacement', 'last');
    cov_tested_indices = cov_sorted_indices(~isnan(edge_cov_increase(cov_sorted_indices)));
    cov_top_edges = cov_tested_indices(1:min(num_edges_to_show_cov, length(cov_tested_indices)));
    
    % Create sparse adjacency matrices
    mac_cov_matrix = sparse(num_nodes, num_nodes);
    emp_cov_matrix = sparse(num_nodes, num_nodes);
    
    for i = mac_top_edges'
        from_node = lc_edges(i, 1);
        to_node = lc_edges(i, 2);
        mac_cov_matrix(from_node, to_node) = 1;
        mac_cov_matrix(to_node, from_node) = 1;
    end
    
    for i = cov_top_edges'
        from_node = lc_edges(i, 1);
        to_node = lc_edges(i, 2);
        emp_cov_matrix(from_node, to_node) = 1;
        emp_cov_matrix(to_node, from_node) = 1;
    end
    
    fprintf('  MAC: Showing top %d edges (highest xfw = most important)\n', length(mac_top_edges));
    fprintf('  Empirical: Showing top %d edges (highest cov increase = most reduce uncertainty)\n', length(cov_top_edges));
    
    % Check overlap
    overlap_cov = intersect(mac_top_edges, cov_top_edges);
    fprintf('  Overlap: %d/%d edges agree\n', length(overlap_cov), num_edges_to_show_cov);
    
    % Plot matrices
    figure('Position', [100, 100, 1400, 600]);
    
    subplot(1, 2, 1);
    imagesc(full(mac_cov_matrix));
    colorbar;
    colormap('hot');
    xlabel('Node ID', 'FontSize', 12);
    ylabel('Node ID', 'FontSize', 12);
    title(sprintf('MAC: %d Most Important Edges (highest xfw)', length(mac_top_edges)), 'FontSize', 14);
    axis square;
    
    subplot(1, 2, 2);
    imagesc(full(emp_cov_matrix));
    colorbar;
    colormap('hot');
    xlabel('Node ID', 'FontSize', 12);
    ylabel('Node ID', 'FontSize', 12);
    title(sprintf('Empirical: %d Edges Most Reducing Uncertainty (highest cov increase)', length(cov_top_edges)), 'FontSize', 14);
    axis square;
    
    sgtitle(sprintf('Edges That Most Reduce Covariance (Overlap: %d/%d agree)', length(overlap_cov), num_edges_to_show_cov), ...
        'FontSize', 16, 'FontWeight', 'bold');
    
    % Save figure
    saveas(gcf, fullfile(data_dir, sprintf('covariance_matrices_%s.png', strrep(path, '.g2o', ''))));
    
    fprintf('Visualization complete.\n\n');
    
    %% Print summary statistics
    fprintf('\n===== SUMMARY STATISTICS =====\n');
    fprintf('\nExhaustive Edge Removal (removing 1 edge at a time):\n');
    fprintf('  Total LC edges: %d\n', num_lc);
    fprintf('  Successfully tested: %d\n', num_successful);
    fprintf('  Failed (disconnected graph): %d\n', num_failed);
    
    if num_successful > 0
        fprintf('\nRotation cost when removing edges:\n');
        fprintf('  Baseline rotation cost: %.6f\n', rot_cost_baseline);
        fprintf('  Mean: %.6f\n', mean(edge_rot_cost(valid_idx)));
        fprintf('  Median: %.6f\n', median(edge_rot_cost(valid_idx)));
        fprintf('  Std: %.6f\n', std(edge_rot_cost(valid_idx)));
        fprintf('  Min: %.6f (edge %d)\n', min(edge_rot_cost(valid_idx)), find(edge_rot_cost == min(edge_rot_cost(valid_idx)), 1));
        fprintf('  Max: %.6f (edge %d)\n', max(edge_rot_cost(valid_idx)), find(edge_rot_cost == max(edge_rot_cost(valid_idx)), 1));
        
        fprintf('\nCost increase (Fxhat) when removing edges:\n');
        fprintf('  Mean: %.6f\n', mean(edge_cost_increase(valid_idx)));
        fprintf('  Median: %.6f\n', median(edge_cost_increase(valid_idx)));
        fprintf('  Std: %.6f\n', std(edge_cost_increase(valid_idx)));
        fprintf('  Min: %.6f (edge %d)\n', min(edge_cost_increase(valid_idx)), find(edge_cost_increase == min(edge_cost_increase(valid_idx)), 1));
        fprintf('  Max: %.6f (edge %d)\n', max(edge_cost_increase(valid_idx)), find(edge_cost_increase == max(edge_cost_increase(valid_idx)), 1));
        
        fprintf('\nTrajectory RMSE when removing edges:\n');
        fprintf('  Mean: %.6f\n', mean(edge_rmse(valid_idx)));
        fprintf('  Median: %.6f\n', median(edge_rmse(valid_idx)));
        fprintf('  Std: %.6f\n', std(edge_rmse(valid_idx)));
        fprintf('  Min: %.6f (edge %d)\n', min(edge_rmse(valid_idx)), find(edge_rmse == min(edge_rmse(valid_idx)), 1));
        fprintf('  Max: %.6f (edge %d)\n', max(edge_rmse(valid_idx)), find(edge_rmse == max(edge_rmse(valid_idx)), 1));
        
        fprintf('\nCovariance increase when removing edges:\n');
        fprintf('  Baseline covariance trace: %.6f\n', cov_trace_baseline);
        valid_cov_increase = edge_cov_increase(valid_idx);
        fprintf('  Mean increase: %.6f\n', mean(valid_cov_increase));
        fprintf('  Median increase: %.6f\n', median(valid_cov_increase));
        fprintf('  Std: %.6f\n', std(valid_cov_increase));
        fprintf('  Min increase: %.6f (edge %d) - least impact\n', min(valid_cov_increase), find(edge_cov_increase == min(valid_cov_increase), 1));
        fprintf('  Max increase: %.6f (edge %d) - most reduces uncertainty\n', max(valid_cov_increase), find(edge_cov_increase == max(valid_cov_increase), 1));
        
        fprintf('\nCorrelation between MAC xfw and empirical measurements:\n');
        if length(valid_xfw) > 2
            fprintf('  xfw vs Rotation Cost: %.4f\n', corr(valid_xfw, valid_rot_cost));
            fprintf('  xfw vs Cost (Fxhat): %.4f\n', corr(valid_xfw, valid_cost));
            fprintf('  xfw vs RMSE: %.4f\n', corr(valid_xfw, valid_rmse));
            fprintf('  xfw vs Covariance Increase: %.4f\n', corr(valid_xfw, valid_cov_increase));
        else
            fprintf('  Not enough data points for correlation\n');
        end
    end
    
    fprintf('\n');
end

fprintf('All datasets processed successfully!\n');

%% Helper Functions

function LGrho = construct_LGrho(measurements)
    % Construct the rotation graph Laplacian matrix L(G^rho)
    % Based on the Python implementation in g2o_experiment.py
    
    if isempty(measurements.edges)
        LGrho = [];
        return;
    end
    
    d = length(measurements.t{1});  % Dimension (2D or 3D)
    num_poses = max(max(measurements.edges));
    
    % Build empty rotation graph Laplacian matrix
    LGrho = zeros(d * num_poses, d * num_poses);
    
    % Populate L(G^rho) from measurements
    for idx = 1:length(measurements.edges(:,1))
        i = measurements.edges(idx, 1);
        j = measurements.edges(idx, 2);
        kappa = measurements.kappa{idx};
        R_ij = measurements.R{idx};
        
        % Add elements for L(G^rho)
        % Elements of ith block-diagonal
        for k = 1:d
            LGrho(d * (i-1) + k, d * (i-1) + k) = LGrho(d * (i-1) + k, d * (i-1) + k) + kappa;
        end
        
        % Elements of jth block-diagonal
        for k = 1:d
            LGrho(d * (j-1) + k, d * (j-1) + k) = LGrho(d * (j-1) + k, d * (j-1) + k) + kappa;
        end
        
        % Elements of ij block
        for r = 1:d
            for c = 1:d
                LGrho(d * (i-1) + r, d * (j-1) + c) = LGrho(d * (i-1) + r, d * (j-1) + c) - kappa * R_ij(r, c);
            end
        end
        
        % Elements of ji block (transpose)
        for r = 1:d
            for c = 1:d
                LGrho(d * (j-1) + r, d * (i-1) + c) = LGrho(d * (j-1) + r, d * (i-1) + c) - kappa * R_ij(c, r);
            end
        end
    end
end

function rot_cost = evaluate_sesync_rotation_objective(LGrho, R)
    % Evaluate the SE-Sync rotation objective: trace(R * LGrho * R')
    % where R is the rotation block from xhat
    rot_cost = trace(R * LGrho * R');
end

function cov_trace = compute_covariance_trace(measurements)
    % Compute the trace of the covariance matrix for the pose graph
    % The information matrix is built from the measurement precisions
    % Covariance = inv(Information), so we compute trace(inv(Information))
    
    if isempty(measurements.edges)
        cov_trace = inf;
        return;
    end
    
    num_poses = max(max(measurements.edges));
    
    % Build the translation information matrix (similar to L(G^tau))
    % This is a simplified approach: we use the graph Laplacian weighted by tau
    % The actual covariance would require the full Hessian, but this gives a good proxy
    L_tau = zeros(num_poses, num_poses);
    
    for idx = 1:length(measurements.edges(:,1))
        i = measurements.edges(idx, 1);
        j = measurements.edges(idx, 2);
        tau = measurements.tau{idx};
        
        % Add elements for graph Laplacian
        L_tau(i, i) = L_tau(i, i) + tau;
        L_tau(j, j) = L_tau(j, j) + tau;
        L_tau(i, j) = L_tau(i, j) - tau;
        L_tau(j, i) = L_tau(j, i) - tau;
    end
    
    % The Laplacian has a null space (constant vectors), so we need to handle this
    % We can use the pseudo-inverse or fix one pose
    % For simplicity, fix the first pose (remove first row/column)
    if num_poses > 1
        L_tau_reduced = L_tau(2:end, 2:end);
        
        % Check if matrix is singular
        if rcond(L_tau_reduced) < 1e-10
            % Matrix is nearly singular, use pseudo-inverse
            cov_trace = trace(pinv(L_tau_reduced));
        else
            % Compute trace of inverse (covariance trace)
            cov_trace = trace(inv(L_tau_reduced));
        end
    else
        cov_trace = inf;
    end
end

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
    d = size(R_baseline,1);
    for i = 1:num_poses
        R_base_i = R_baseline(:, d*(i-1)+1:d*i);
        R_red_i = R_reduced(:, d*(i-1)+1:d*i);
        r_diff_squared = r_diff_squared + sum(sum((R_base_i - R_red_i).^2));
    end
    r_rmse = sqrt(r_diff_squared / (num_poses * d^2));
    
    % Combined RMSE
    rmse = t_rmse + r_rmse;
end
