clear all, close all;
addpath('fw')
addpath('utils')
addpath('utils/rounding/')
addpath('')

%% Read File
load('data/short_bridge/sesync_exhaustive_results_pose_graph_19700101_001041_454.mat')
load('data/short_bridge/mac_results_pose_graph_19700101_001041_454.g2o.mat')

%% Configuration: Number of edges to display
% Set to 'all' to display all loop closures, or a number (e.g., 10) to display
% only the top N most important edges (highest cost when dropped)
num_edges_to_display = 20;  % Options: 'all' or a positive integer (e.g., 10, 20)

%% Extract quality metrics for each loop closure
num_lc = length(results);
lc_costs = zeros(num_lc, 1);
lc_edges = zeros(num_lc, 2);

% Get baseline poses for comparison
baseline_t = baseline_result.xhat.t;
baseline_R = baseline_result.xhat.R;
num_poses = size(baseline_t, 2);

total_time_taken = 0;
for i = 1:num_lc
    % Compute RMSE between trial poses and baseline poses
    trial_t = results{i}.xhat.t;
    trial_R = results{i}.xhat.R;
    
    % Translation RMSE: sqrt of mean squared differences across all poses and dimensions
    t_squared_error = sum(sum((trial_t - baseline_t).^2));
    t_rmse = sqrt(t_squared_error / (size(baseline_t, 1) * size(baseline_t, 2)));
    
    % Rotation RMSE: sqrt of mean squared Frobenius norm differences across all poses
    r_squared_error = 0;
    for j = 1:num_poses
        baseline_R_j = baseline_R(:, 3*(j-1)+1:3*j);
        trial_R_j = trial_R(:, 3*(j-1)+1:3*j);
        r_squared_error = r_squared_error + sum(sum((baseline_R_j - trial_R_j).^2));
    end
    r_rmse = sqrt(r_squared_error / (num_poses * 9));  % 9 = 3x3 rotation matrix elements
    
    % Combined pose RMSE (translation + rotation)
    lc_costs(i) = t_rmse + r_rmse;
    
    lc_edges(i, :) = results{i}.dropped_edge;
    total_time_taken = total_time_taken + results{i}.elapsed_time;
end
% normalize lc_costs to be between 0 and 1
lc_costs = (lc_costs - min(lc_costs)) / (max(lc_costs) - min(lc_costs));
%% Filter edges based on importance
if isnumeric(num_edges_to_display) && num_edges_to_display > 0
    % Sort by cost (highest cost when dropped = most important)
    [sorted_costs, sort_idx] = sort(lc_costs, 'descend');
    
    % Keep only top N edges
    num_to_keep = min(num_edges_to_display, num_lc);
    keep_indices = sort_idx(1:num_to_keep);
    
    lc_costs_filtered = lc_costs(keep_indices);
    lc_edges_filtered = lc_edges(keep_indices, :);
    
    fprintf('Displaying top %d most important loop closures (out of %d total)\n', num_to_keep, num_lc);
else
    % Display all edges
    lc_costs_filtered = lc_costs;
    lc_edges_filtered = lc_edges;
    keep_indices = 1:num_lc;
    
    fprintf('Displaying all %d loop closures\n', num_lc);
end

% Use first result for visualization (or you could use a baseline with all LCs)
% Extract pose estimates from first result
xhat_sample = results{1}.xhat;
num_poses = size(xhat_sample.t,2);
d = size(xhat_sample.t(:,1), 1);  % Dimension (2 or 3)

% Extract translations and rotations
t_hat = zeros(d, num_poses);
% if d == 3
    Rhat = zeros(3, 3*num_poses);
    for i = 1:num_poses
        t_hat(:, i) = xhat_sample.t(:,i);
        Rhat(:, (i-1)*3+1:i*3) = xhat_sample.R(:,3*(i-1)+1:3*i);
    end
% else  % d == 2
%     Rhat = zeros(2, 2*num_poses);
%     for i = 1:num_poses
%         t_hat(:, i) = xhat_sample{i}.t;
%         Rhat(:, (i-1)*2+1:i*2) = xhat_sample{i}.R;
%     end
% end

%% Create color-coded visualization
% Map costs to colors (lower cost = better, use colormap)
% Higher cost when dropped = more important edge (color it warmer/red)
% Lower cost when dropped = less important edge (color it cooler/blue)
cmap = jet(256);  % or parula, hot, cool, etc.

% Normalize costs to [0, 1] for colormap indexing
% Use the full cost range for consistent coloring even when filtering
min_cost = min(lc_costs);
max_cost = max(lc_costs);
if max_cost > min_cost
    normalized_costs_filtered = (lc_costs_filtered - min_cost) / (max_cost - min_cost);
else
    normalized_costs_filtered = ones(length(lc_costs_filtered), 1) * 0.5;
end

% Plot with color-coded loop closures (only the filtered ones)
figure('Position', [100, 100, 1200, 800]);
f = plot_poses_colored(t_hat, Rhat, measurements.edges, lc_edges_filtered, normalized_costs_filtered, cmap);

% Add colorbar
colormap(cmap);
cb = colorbar;
cb.Label.String = 'Pose RMSE vs Baseline when LC is dropped';
cb.Label.FontSize = 12;
% Set colorbar limits to actual cost values (use full range)
caxis([min_cost, max_cost]);

% Update title based on filtering
if isnumeric(num_edges_to_display) && num_edges_to_display > 0 && num_edges_to_display < num_lc
    title(sprintf('Pose Graph with Top %d Loop Closures Colored by Pose RMSE\n(Red=High RMSE when dropped, Blue=Low RMSE when dropped)', ...
        length(lc_costs_filtered)), 'FontSize', 14);
else
    title(sprintf('Pose Graph with Loop Closures Colored by Pose RMSE\n(Red=High RMSE when dropped, Blue=Low RMSE when dropped)'), ...
        'FontSize', 14);
end
xlabel('X', 'FontSize', 12);
ylabel('Y', 'FontSize', 12);
if d == 3
    zlabel('Z', 'FontSize', 12);
    view(3);
end
grid on;



%% Print summary statistics
fprintf('\n===== Loop Closure Quality Summary =====\n');
fprintf('Total loop closures analyzed: %d\n', num_lc);
fprintf('Loop closures displayed: %d\n', length(lc_costs_filtered));
fprintf('Pose RMSE range (all LCs): [%.6f, %.6f]\n', min_cost, max_cost);

% Sort all costs for summary (not just filtered ones)
[sorted_costs, sort_idx] = sort(lc_costs, 'descend');

fprintf('\nTop 5 most important LCs (highest pose RMSE when dropped):\n');
for i = 1:min(5, num_lc)
    idx = sort_idx(i);
    % Mark with * if this edge is displayed
    is_displayed = ismember(idx, keep_indices);
    marker = '';
    if is_displayed
        marker = ' *';
    end
    fprintf('  %d. Edge %d->%d: Pose RMSE=%.6f%s\n', i, lc_edges(idx,1), lc_edges(idx,2), sorted_costs(i), marker);
end

fprintf('\nTop 5 least important LCs (lowest pose RMSE when dropped):\n');
for i = 1:min(5, num_lc)
    idx = sort_idx(end-i+1);
    % Mark with * if this edge is displayed
    is_displayed = ismember(idx, keep_indices);
    marker = '';
    if is_displayed
        marker = ' *';
    end
    fprintf('  %d. Edge %d->%d: Pose RMSE=%.6f%s\n', i, lc_edges(idx,1), lc_edges(idx,2), lc_costs(idx), marker);
end

if isnumeric(num_edges_to_display) && num_edges_to_display > 0 && num_edges_to_display < num_lc
    fprintf('\n* = Edge is displayed in the plot\n');
end
fprintf('Time taken for SE-sync: %.3f\n', total_time_taken)

%% Load MAC results for comparison
mac_data = results_fixed;

%% Create Heat Maps
fprintf('\n===== Generating Heat Maps =====\n');

% Determine number of nodes for heat map
num_nodes_heatmap = max(max(measurements.edges));

%% SE-Sync Heat Map
fprintf('Creating SE-Sync heat map...\n');

% Create edge weight matrix for SE-Sync (pose RMSE when dropped)
sesync_edge_weights = sparse(num_nodes_heatmap, num_nodes_heatmap);
for i = 1:num_lc
    from = lc_edges(i, 1);
    to = lc_edges(i, 2);
    % Use pose RMSE (translation RMSE + rotation RMSE vs baseline)
    sesync_edge_weights(from, to) = lc_costs(i);
    sesync_edge_weights(to, from) = lc_costs(i);  % Make symmetric
end

% Convert to full matrix for heat map
sesync_heatmap_matrix = full(sesync_edge_weights);

% Create figure
figure('Position', [100, 100, 1400, 600]);

subplot(1, 2, 1);
imagesc(sesync_heatmap_matrix);
colormap(jet);
colorbar;
title('SE-Sync: Edge Importance Heat Map', 'FontSize', 14);
xlabel('Node ID', 'FontSize', 12);
ylabel('Node ID', 'FontSize', 12);
axis square;
caxis([min(lc_costs), max(lc_costs)]);

% Add text annotation
text(0.02, 0.98, sprintf('Higher values = More important\n(Higher pose RMSE when dropped)'), ...
     'Units', 'normalized', 'VerticalAlignment', 'top', ...
     'BackgroundColor', 'white', 'EdgeColor', 'black', 'FontSize', 10);

%% MAC Heat Map (if available)
    fprintf('Creating MAC heat map...\n');
    
    % Extract MAC results
    % Assuming mac_data contains: results struct with xfw field
    % if isfield(mac_data, 'edge_mapping') && isfield(mac_data.results, 'xfw')
        % Get edge mapping
        if isfield(mac_data, 'edge_mapping')
            edge_map = mac_data.edge_mapping{1};  % Use first pct_candidates sweep
            
            % Get average xfw across sweeps
            all_xfw = [];
            for sweep_idx = 1:length(mac_data.xfw)
                all_xfw = [all_xfw, mac_data.xfw{sweep_idx}];
            end
            avg_xfw = mean(all_xfw, 2);  % Average across sweeps
            
            % Create edge weight matrix for MAC
            mac_edge_weights = sparse(num_nodes_heatmap, num_nodes_heatmap);
            for i = 1:length(avg_xfw)
                from = edge_map.from_nodes(i);
                to = edge_map.to_nodes(i);
                mac_edge_weights(from, to) = avg_xfw(i);
                mac_edge_weights(to, from) = avg_xfw(i);  % Make symmetric
            end
            
            % Convert to full matrix
            mac_heatmap_matrix = full(mac_edge_weights);
            
            subplot(1, 2, 2);
            imagesc(mac_heatmap_matrix);
            colormap(jet);
            colorbar;
            title('MAC: Edge Selection Probability Heat Map', 'FontSize', 14);
            xlabel('Node ID', 'FontSize', 12);
            ylabel('Node ID', 'FontSize', 12);
            axis square;
            caxis([0, 1]);
            
            % Add text annotation
            text(0.02, 0.98, sprintf('Higher values = More likely selected\n(Average xfw value)'), ...
                 'Units', 'normalized', 'VerticalAlignment', 'top', ...
                 'BackgroundColor', 'white', 'EdgeColor', 'black', 'FontSize', 10);
            
            %% Correlation Analysis
            fprintf('\n===== Correlation Analysis =====\n');
            
            % For loop closures that exist in both datasets
            correlation_data = [];
            for i = 1:num_lc
                from = lc_edges(i, 1);
                to = lc_edges(i, 2);
                
                % Find this edge in MAC results
                mac_idx = find(edge_map.from_nodes == from & edge_map.to_nodes == to);
                
                if ~isempty(mac_idx)
                    sesync_value = lc_costs(i);
                    mac_value = avg_xfw(mac_idx);
                    correlation_data = [correlation_data; sesync_value, mac_value];
                end
            end
            
            if ~isempty(correlation_data)
                % Compute correlation
                corr_coef = corr(correlation_data(:,1), correlation_data(:,2));
                fprintf('Correlation between SE-Sync importance and MAC selection: %.4f\n', corr_coef);
                
                % Create scatter plot
                figure('Position', [100, 100, 800, 600]);
                scatter(correlation_data(:,1), correlation_data(:,2), 50, 'filled', 'MarkerFaceAlpha', 0.6);
                xlabel('SE-Sync: Pose RMSE when dropped', 'FontSize', 12);
                ylabel('MAC: Average xfw value', 'FontSize', 12);
                title(sprintf('SE-Sync vs MAC Edge Importance (Correlation: %.4f)', corr_coef), 'FontSize', 14);
                grid on;
                
                % Add trend line
                hold on;
                p = polyfit(correlation_data(:,1), correlation_data(:,2), 1);
                x_fit = linspace(min(correlation_data(:,1)), max(correlation_data(:,1)), 100);
                y_fit = polyval(p, x_fit);
                plot(x_fit, y_fit, 'r--', 'LineWidth', 2);
                legend('Edges', sprintf('Linear fit (y=%.3fx+%.3f)', p(1), p(2)), 'Location', 'best');
            end
            
        else
            fprintf('Warning: MAC results do not contain edge_mapping field\n');
            subplot(1, 2, 2);
            text(0.5, 0.5, 'MAC edge mapping not available', ...
                 'HorizontalAlignment', 'center', 'FontSize', 14);
        end
    % else
    %     fprintf('Warning: MAC results do not contain expected fields\n');
    %     subplot(1, 2, 2);
    %     text(0.5, 0.5, 'MAC results not in expected format', ...
    %          'HorizontalAlignment', 'center', 'FontSize', 14);
    % end
% else
%     % SE-Sync only plot
%     subplot(1, 2, 2);
%     axis off;
%     text(0.5, 0.5, {'MAC results not available', '', 'Place mac_results.mat in:', mac_result_file}, ...
%          'HorizontalAlignment', 'center', 'FontSize', 12);
% end

fprintf('\nVisualization complete!\n');
fprintf('Total SE-Sync time: %.2f seconds (%.2f minutes)\n', total_time_taken, total_time_taken/60);


function f = plot_poses_colored(t_hat, Rhat, all_edges, lc_edges, lc_colors, cmap)
%function f = plot_poses_colored(t_hat, Rhat, all_edges, lc_edges, lc_colors, cmap)
%
% Plot pose graph with loop closures colored by solution quality
%
% Inputs:
%   t_hat: translational state estimates
%   Rhat: rotational state estimates
%   all_edges: all edges in the graph
%   lc_edges: loop closure edges that were tested
%   lc_colors: normalized color values [0,1] for each loop closure
%   cmap: colormap to use

D = size(t_hat, 1);  % Get dimension of solutions, should be either 2 or 3

% 'Unrotate' these vectors by premultiplying by the inverse of the first
% orientation estimate
t_hat_rotated = Rhat(1:D, 1:D)' * t_hat;
% Translate the resulting vectors to the origin
t_hat_anchored = t_hat_rotated - repmat(t_hat_rotated(:, 1), 1, size(t_hat_rotated, 2));

x = t_hat_anchored(1,:);
y = t_hat_anchored(2, :);

% Odometry edge color and alpha
odom_color = [0, 0, 0];  % Black
odom_alpha = 0.5;  % Middle opacity
lc_linewidth = 1.5;
odom_linewidth = 0.25;

if D == 3
    z = t_hat_anchored(3, :);
    
    % Plot odometric links first
    f = gcf;
    hold on;
    
    for k = 1:size(all_edges, 1)
        id1 = all_edges(k, 1);
        id2 = all_edges(k, 2);
        
        if abs(id1 - id2) == 1
            % This is an odometry edge
            odom_plot = plot3(t_hat_anchored(1, [id1 id2]), ...
                             t_hat_anchored(2, [id1 id2]), ...
                             t_hat_anchored(3, [id1 id2]), '-', ...
                             'Color', odom_color, 'LineWidth', odom_linewidth);
            odom_plot.Color(4) = odom_alpha;
        end
    end
    
    % Plot loop closures with colors based on quality
    for lc_idx = 1:size(lc_edges, 1)
        id1 = lc_edges(lc_idx, 1);
        id2 = lc_edges(lc_idx, 2);
        
        % Get color from colormap
        color_idx = max(1, min(size(cmap, 1), round(lc_colors(lc_idx) * size(cmap, 1))));
        edge_color = cmap(color_idx, :);
        
        lc_plot = plot3(t_hat_anchored(1, [id1 id2]), ...
                       t_hat_anchored(2, [id1 id2]), ...
                       t_hat_anchored(3, [id1 id2]), '-', ...
                       'Color', edge_color, 'LineWidth', lc_linewidth);
    end
    
    % Plot pose positions as circles
    pose_color = [0.3, 0.3, 0.3];  % Dark gray
    pose_size = 30;  % Marker size
    scatter3(t_hat_anchored(1, :), t_hat_anchored(2, :), t_hat_anchored(3, :), ...
             pose_size, 'o', 'MarkerEdgeColor', pose_color, 'MarkerFaceColor', 'w', ...
             'LineWidth', 1.5);
    
    axis equal;
    
elseif D == 2
    
    % Plot odometric links first
    f = gcf;
    hold on;
    
    for k = 1:size(all_edges, 1)
        id1 = all_edges(k, 1);
        id2 = all_edges(k, 2);
        
        if abs(id1 - id2) == 1
            % This is an odometry edge
            odom_plot = plot(t_hat_anchored(1, [id1 id2]), ...
                            t_hat_anchored(2, [id1 id2]), '-', ...
                            'Color', odom_color, 'LineWidth', odom_linewidth);
            odom_plot.Color(4) = odom_alpha;
        end
    end
    
    % Plot loop closures with colors based on quality
    for lc_idx = 1:size(lc_edges, 1)
        id1 = lc_edges(lc_idx, 1);
        id2 = lc_edges(lc_idx, 2);
        
        % Get color from colormap
        color_idx = max(1, min(size(cmap, 1), round(lc_colors(lc_idx) * size(cmap, 1))));
        edge_color = cmap(color_idx, :);
        
        lc_plot = plot(t_hat_anchored(1, [id1 id2]), ...
                      t_hat_anchored(2, [id1 id2]), '-', ...
                      'Color', edge_color, 'LineWidth', lc_linewidth);
    end
    
    % Plot pose positions as circles
    pose_color = [0.3, 0.3, 0.3];  % Dark gray
    pose_size = 30;  % Marker size
    scatter(t_hat_anchored(1, :), t_hat_anchored(2, :), ...
            pose_size, 'o', 'MarkerEdgeColor', pose_color, 'MarkerFaceColor', 'w', ...
            'LineWidth', 1.5);
    
    axis equal;
end

% Add legend
legend_entries = {};
legend_handles = [];

% Add sample pose marker
pose_marker = scatter(NaN, NaN, 30, 'o', 'MarkerEdgeColor', [0.3, 0.3, 0.3], ...
                     'MarkerFaceColor', 'w', 'LineWidth', 1.5);
legend_handles(end+1) = pose_marker;
legend_entries{end+1} = 'Poses';

% Add sample odometry entry
odom_sample = plot(NaN, NaN, '-', 'Color', odom_color, 'LineWidth', odom_linewidth);
odom_sample.Color(4) = odom_alpha;
legend_handles(end+1) = odom_sample;
legend_entries{end+1} = 'Odometry edges';

% Add sample LC entries (high and low quality)
high_color = cmap(end, :);
low_color = cmap(1, :);
high_lc = plot(NaN, NaN, '-', 'Color', high_color, 'LineWidth', lc_linewidth);
low_lc = plot(NaN, NaN, '-', 'Color', low_color, 'LineWidth', lc_linewidth);
legend_handles(end+1) = high_lc;
legend_entries{end+1} = 'LC: High cost when dropped (important)';
legend_handles(end+1) = low_lc;
legend_entries{end+1} = 'LC: Low cost when dropped (redundant)';

legend(legend_handles, legend_entries, 'Location', 'best', 'FontSize', 10);

end