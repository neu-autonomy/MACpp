function plot_factor_graph(vertices, odom_edges, lc_edges, varargin)
% PLOT_FACTOR_GRAPH Visualizes a factor graph from g2o data
%
% Args:
%   vertices: Cell array of pose variable structs from read_g2o_file
%   odom_edges: [n x 3] matrix of odometry edges [from_id, to_id, weight]
%   lc_edges: [m x 3] matrix of loop closure edges [from_id, to_id, weight]
%   Optional name-value pairs:
%     'ShowVertices': Show vertex markers (default: true)
%     'ShowOdom': Show odometry edges (default: true)
%     'ShowLC': Show loop closure edges (default: true)
%     'ShowLabels': Show vertex labels (default: false)
%     'OdomColor': Color for odometry edges (default: 'b')
%     'LCColor': Color for loop closure edges (default: 'r')
%     'VertexColor': Color for vertices (default: 'k')
%     'LineWidth': Line width for edges (default: 1.5)
%     'MarkerSize': Size of vertex markers (default: 6)
%     'Title': Figure title (default: 'Factor Graph')
%     'NewFigure': Create new figure (default: true)

    % Parse optional parameters
    p = inputParser;
    addParameter(p, 'ShowVertices', true);
    addParameter(p, 'ShowOdom', true);
    addParameter(p, 'ShowLC', true);
    addParameter(p, 'ShowLabels', false);
    addParameter(p, 'OdomColor', 'b');
    addParameter(p, 'LCColor', 'r');
    addParameter(p, 'VertexColor', 'k');
    addParameter(p, 'LineWidth', 1.5);
    addParameter(p, 'MarkerSize', 6);
    addParameter(p, 'Title', 'Factor Graph');
    addParameter(p, 'NewFigure', true);
    parse(p, varargin{:});
    opts = p.Results;
    
    if isempty(vertices)
        error('Vertices cell array is empty');
    end
    
    % Create new figure if requested
    if opts.NewFigure
        figure;
    end
    hold on;
    grid on;
    
    % Determine if SE2 or SE3
    first_vertex = vertices{1};
    is_3d = isfield(first_vertex, 'rotation');
    
    % Extract positions from vertices
    num_vertices = length(vertices);
    if is_3d
        % SE3 (3D)
        positions = zeros(num_vertices, 3);
        for i = 1:num_vertices
            positions(i, :) = vertices{i}.translation;
        end
    else
        % SE2 (2D)
        positions = zeros(num_vertices, 2);
        for i = 1:num_vertices
            positions(i, :) = vertices{i}.translation;
        end
    end
    
    % Plot odometry edges
    if opts.ShowOdom && ~isempty(odom_edges)
        for i = 1:size(odom_edges, 1)
            from_id = odom_edges(i, 1);
            to_id = odom_edges(i, 2);
            
            if is_3d
                plot3([positions(from_id, 1), positions(to_id, 1)], ...
                      [positions(from_id, 2), positions(to_id, 2)], ...
                      [positions(from_id, 3), positions(to_id, 3)], ...
                      opts.OdomColor, 'LineWidth', opts.LineWidth);
            else
                plot([positions(from_id, 1), positions(to_id, 1)], ...
                     [positions(from_id, 2), positions(to_id, 2)], ...
                     opts.OdomColor, 'LineWidth', opts.LineWidth);
            end
        end
    end
    
    % Plot loop closure edges
    if opts.ShowLC && ~isempty(lc_edges)
        for i = 1:size(lc_edges, 1)
            from_id = lc_edges(i, 1);
            to_id = lc_edges(i, 2);
            
            if is_3d
                plot3([positions(from_id, 1), positions(to_id, 1)], ...
                      [positions(from_id, 2), positions(to_id, 2)], ...
                      [positions(from_id, 3), positions(to_id, 3)], ...
                      opts.LCColor, 'LineWidth', opts.LineWidth, ...
                      'LineStyle', '--');
            else
                plot([positions(from_id, 1), positions(to_id, 1)], ...
                     [positions(from_id, 2), positions(to_id, 2)], ...
                     opts.LCColor, 'LineWidth', opts.LineWidth, ...
                     'LineStyle', '--');
            end
        end
    end
    
    % Plot vertices
    if opts.ShowVertices
        if is_3d
            plot3(positions(:, 1), positions(:, 2), positions(:, 3), ...
                  '.', 'Color', opts.VertexColor, ...
                  'MarkerSize', opts.MarkerSize);
        else
            plot(positions(:, 1), positions(:, 2), ...
                 '.', 'Color', opts.VertexColor, ...
                 'MarkerSize', opts.MarkerSize);
        end
    end
    
    % Add labels if requested
    if opts.ShowLabels
        for i = 1:num_vertices
            label_text = sprintf('%d', vertices{i}.id);
            if is_3d
                text(positions(i, 1), positions(i, 2), positions(i, 3), ...
                     label_text, 'FontSize', 8);
            else
                text(positions(i, 1), positions(i, 2), label_text, ...
                     'FontSize', 8);
            end
        end
    end
    
    % Configure plot
    if is_3d
        xlabel('X (m)');
        ylabel('Y (m)');
        zlabel('Z (m)');
        view(3);
        axis equal;
    else
        xlabel('X (m)');
        ylabel('Y (m)');
        axis equal;
    end
    
    title(opts.Title);
    
    % Add legend
    legend_entries = {};
    if opts.ShowOdom && ~isempty(odom_edges)
        legend_entries{end+1} = 'Odometry';
    end
    if opts.ShowLC && ~isempty(lc_edges)
        legend_entries{end+1} = 'Loop Closures';
    end
    if opts.ShowVertices
        legend_entries{end+1} = 'Poses';
    end
    
    if ~isempty(legend_entries)
        legend(legend_entries, 'Location', 'best');
    end
    
    hold off;
    
    % Print statistics
    fprintf('\n=== Factor Graph Statistics ===\n');
    fprintf('Vertices: %d\n', num_vertices);
    fprintf('Odometry edges: %d\n', size(odom_edges, 1));
    fprintf('Loop closure edges: %d\n', size(lc_edges, 1));
    fprintf('Total edges: %d\n', size(odom_edges, 1) + size(lc_edges, 1));
    
    if is_3d
        fprintf('Position bounds:\n');
        fprintf('  X: [%.2f, %.2f]\n', min(positions(:,1)), max(positions(:,1)));
        fprintf('  Y: [%.2f, %.2f]\n', min(positions(:,2)), max(positions(:,2)));
        fprintf('  Z: [%.2f, %.2f]\n', min(positions(:,3)), max(positions(:,3)));
    else
        fprintf('Position bounds:\n');
        fprintf('  X: [%.2f, %.2f]\n', min(positions(:,1)), max(positions(:,1)));
        fprintf('  Y: [%.2f, %.2f]\n', min(positions(:,2)), max(positions(:,2)));
    end
end
