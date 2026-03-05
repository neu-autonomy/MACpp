function [odom_edges, lc_edges, num_nodes, vertices, odom_measurements, lc_measurements] = read_g2o_file_full(filepath)
% MATLAB version of Python parse_3d_g2o_file and parse_2d_g2o_file
% Extended version that returns full measurement data for pose graph optimization
%
% Args:
%   filepath: Path to .g2o file
%
% Returns:
%   odom_edges: [n x 3] matrix of odometry edges [from_id, to_id, weight]
%   lc_edges: [m x 3] matrix of loop closure edges [from_id, to_id, weight]
%   num_nodes: Number of pose nodes in the graph
%   vertices: Cell array of pose variable structs (one per unique vertex)
%   odom_measurements: Cell array of structs with full measurement data for odometry
%   lc_measurements: Cell array of structs with full measurement data for loop closures
%
% Measurement struct fields:
%   from_id: integer
%   to_id: integer
%   weight: scalar
%   translation: [1x3] for SE3 or [1x2] for SE2
%   rotation: [3x3] matrix for SE3 or scalar theta for SE2
%   info_matrix: [6x6] for SE3 or [3x3] for SE2

    % Constants for line types
    SE3_VARIABLE = 'VERTEX_SE3:QUAT';
    EDGE_SE3 = 'EDGE_SE3:QUAT';
    SE2_VARIABLE = 'VERTEX_SE2';
    EDGE_SE2 = 'EDGE_SE2';
    
    % Check file exists
    if ~isfile(filepath)
        error('File not found: %s', filepath);
    end
    
    fprintf('Parsing g2o file (full): %s\n', filepath);
    
    % Initialize storage
    odom_edges = [];
    lc_edges = [];
    pose_ids = [];
    vertices = {};
    odom_measurements = {};
    lc_measurements = {};
    current_odom_ids = [];  % Track IDs that are part of odometry chain
    
    % Open and read file
    fid = fopen(filepath, 'r');
    if fid == -1
        error('Could not open file: %s', filepath);
    end
    
    try
        line_num = 0;
        while ~feof(fid)
            line = fgetl(fid);
            line_num = line_num + 1;
            
            if isempty(line) || line(1) == '#'
                continue;  % Skip empty lines and comments
            end
            
            items = strsplit(strtrim(line));
            if isempty(items)
                continue;
            end
            
            line_type = items{1};
            
            % Handle SE3 (3D) format
            if strcmp(line_type, SE3_VARIABLE)
                pose_var = convert_se3_var_line_to_pose_variable(items);
                pose_ids = [pose_ids; pose_var.id];
                vertices = [vertices; pose_var];
                
            elseif strcmp(line_type, EDGE_SE3)
                [edge, measurement] = convert_se3_measurement_line_to_edge_full(items);
                if ~isempty(edge)
                    if is_odom_measurement(items, current_odom_ids)
                        odom_edges = [odom_edges; edge];
                        odom_measurements = [odom_measurements; measurement];
                        % Add both IDs to the odometry chain
                        from_id = str2double(items{2});
                        to_id = str2double(items{3});
                        current_odom_ids = union(current_odom_ids, [from_id, to_id]);
                    else
                        lc_edges = [lc_edges; edge];
                        lc_measurements = [lc_measurements; measurement];
                    end
                end
                
            % Handle SE2 (2D) format
            elseif strcmp(line_type, SE2_VARIABLE)
                pose_var = convert_se2_var_line_to_pose_variable(items);
                pose_ids = [pose_ids; pose_var.id];
                vertices = [vertices; pose_var];
                
            elseif strcmp(line_type, EDGE_SE2)
                [edge, measurement] = convert_se2_measurement_line_to_edge_full(items);
                if ~isempty(edge)
                    if is_odom_measurement(items, current_odom_ids)
                        odom_edges = [odom_edges; edge];
                        odom_measurements = [odom_measurements; measurement];
                        % Add both IDs to the odometry chain
                        from_id = str2double(items{2});
                        to_id = str2double(items{3});
                        current_odom_ids = union(current_odom_ids, [from_id, to_id]);
                    else
                        lc_edges = [lc_edges; edge];
                        lc_measurements = [lc_measurements; measurement];
                    end
                end
            end
        end
        
        fclose(fid);
        
        % Convert to 1-indexed for MATLAB
        odom_edges(:,1:2) = odom_edges(:,1:2) + 1;
        lc_edges(:,1:2) = lc_edges(:,1:2) + 1;
        
        % Update measurement IDs to be 1-indexed
        for i = 1:length(odom_measurements)
            odom_measurements{i}.from_id = odom_measurements{i}.from_id + 1;
            odom_measurements{i}.to_id = odom_measurements{i}.to_id + 1;
        end
        for i = 1:length(lc_measurements)
            lc_measurements{i}.from_id = lc_measurements{i}.from_id + 1;
            lc_measurements{i}.to_id = lc_measurements{i}.to_id + 1;
        end
        
        % Remove duplicates from loop closures
        % if ~isempty(lc_edges)
        %     fprintf('  Checking for duplicate loop closure edges...\n');
        %     num_lc_before = size(lc_edges, 1);
        % 
        %     % Find unique edges (considering both directions as the same edge)
        %     % Create a canonical representation: always store (min_id, max_id)
        %     lc_canonical = [min(lc_edges(:,1:2), [], 2), max(lc_edges(:,1:2), [], 2), lc_edges(:,3)];
        % 
        %     % Find unique rows (keeping first occurrence)
        %     [~, unique_idx, ~] = unique(lc_canonical(:,1:2), 'rows', 'stable');
        % 
        %     % Keep only unique edges and measurements
        %     lc_edges = lc_edges(unique_idx, :);
        %     lc_measurements = lc_measurements(unique_idx);
        % 
        %     num_lc_after = size(lc_edges, 1);
        %     num_duplicates = num_lc_before - num_lc_after;
        % 
        %     if num_duplicates > 0
        %         fprintf('  Removed %d duplicate loop closure edge(s)\n', num_duplicates);
        %     else
        %         fprintf('  No duplicate loop closures found\n');
        %     end
        % end
        
    catch ME
        fclose(fid);
        rethrow(ME);
    end
    
    % Determine number of nodes
    if isempty(pose_ids)
        num_nodes = max([odom_edges(:,1:2); lc_edges(:,1:2)], [], 'all');
    else
        num_nodes = max(pose_ids)+1;
    end
    
    fprintf('Finished parsing g2o file (full): %s\n', filepath);
    fprintf('  Nodes: %d, Odometry edges: %d, Loop closures: %d\n', ...
        num_nodes, size(odom_edges, 1), size(lc_edges, 1));
end

%% Helper Functions

function pose_var = convert_se3_var_line_to_pose_variable(line_items)
    assert(strcmp(line_items{1}, 'VERTEX_SE3:QUAT'), ...
        'Line type is not VERTEX_SE3:QUAT');
    
    pose_var.id = str2double(line_items{2});
    pose_var.timestamp = pose_var.id;
    
    % Translation (indices 3:5)
    pose_var.translation = [str2double(line_items{3}), ...
                           str2double(line_items{4}), ...
                           str2double(line_items{5})];
    
    % Quaternion (indices 6:9) -> rotation matrix
    quat = [str2double(line_items{6}), ...
            str2double(line_items{7}), ...
            str2double(line_items{8}), ...
            str2double(line_items{9})];
    pose_var.rotation = quat2rotm(quat);
end

function [edge, measurement] = convert_se3_measurement_line_to_edge_full(line_items)
    assert(strcmp(line_items{1}, 'EDGE_SE3:QUAT'), ...
        'Line type is not EDGE_SE3:QUAT');
    assert(length(line_items) == 31, ...
        sprintf('Line has %d items, expected 31', length(line_items)));
    
    from_id = str2double(line_items{2});
    to_id = str2double(line_items{3});
    
    % Translation (indices 4:6)
    translation = [str2double(line_items{4}), ...
                   str2double(line_items{5}), ...
                   str2double(line_items{6})];
    
    % Quaternion (indices 7:10)
    quat = [str2double(line_items{7}), ...
            str2double(line_items{8}), ...
            str2double(line_items{9}), ...
            str2double(line_items{10})];
    
    % Check for zero measurement
    rot = quat2rotm(quat);
    no_translation = all(abs(translation) < 1e-10);
    no_rotation = all(all(abs(rot - eye(3)) < 1e-10));
    
    if no_translation && no_rotation
        edge = [];
        measurement = [];
        return;
    end
    
    % Parse information matrix (indices 11:31)
    info_mat_size = 6;
    info_vals = zeros(1, 21);
    for i = 1:21
        info_vals(i) = str2double(line_items{10 + i});
    end
    
    % Build symmetric information matrix
    info_mat = get_symmetric_matrix_from_list_column_major(info_vals, info_mat_size);
    
    % Extract precisions
    [trans_precision, rot_precision] = get_measurement_precisions_from_info_matrix(info_mat);
    
    % Compute weight
    weight = sqrt(trans_precision * rot_precision);
    
    edge = [from_id, to_id, weight];
    
    % Create measurement struct
    measurement = struct();
    measurement.from_id = from_id;
    measurement.to_id = to_id;
    measurement.weight = weight;
    measurement.translation = translation;
    measurement.rotation = rot;
    measurement.quaternion = quat;
    measurement.info_matrix = info_mat;
    measurement.trans_precision = trans_precision;
    measurement.rot_precision = rot_precision;
end

function pose_var = convert_se2_var_line_to_pose_variable(line_items)
    assert(strcmp(line_items{1}, 'VERTEX_SE2'), ...
        'Line type is not VERTEX_SE2');
    
    pose_var.id = str2double(line_items{2});
    pose_var.timestamp = pose_var.id;
    
    % Translation (indices 3:4)
    pose_var.translation = [str2double(line_items{3}), ...
                           str2double(line_items{4})];
    
    % Rotation angle (index 5)
    pose_var.theta = str2double(line_items{5});
end

function [edge, measurement] = convert_se2_measurement_line_to_edge_full(line_items)
    assert(strcmp(line_items{1}, 'EDGE_SE2'), ...
        'Line type is not EDGE_SE2');
    assert(length(line_items) == 12, ...
        sprintf('Line has %d items, expected 12', length(line_items)));
    
    from_id = str2double(line_items{2});
    to_id = str2double(line_items{3});
    
    % Translation (indices 4:5)
    translation = [str2double(line_items{4}), ...
                   str2double(line_items{5})];
    
    % Rotation angle (index 6)
    theta = str2double(line_items{6});
    
    % Check for zero measurement
    no_translation = all(abs(translation) < 1e-10);
    no_rotation = abs(theta) < 1e-10;
    
    if no_translation && no_rotation
        edge = [];
        measurement = [];
        return;
    end
    
    % Parse information matrix (indices 7:12)
    info_mat_size = 3;
    info_vals = zeros(1, 6);
    for i = 1:6
        info_vals(i) = str2double(line_items{6 + i});
    end
    
    % Build symmetric information matrix
    info_mat = get_symmetric_matrix_from_list_column_major(info_vals, info_mat_size);
    
    % Extract precisions
    [trans_precision, rot_precision] = get_measurement_precisions_from_info_matrix(info_mat);
    
    % Compute weight
    weight = sqrt(trans_precision * rot_precision);
    
    edge = [from_id, to_id, weight];
    
    % Create measurement struct
    measurement = struct();
    measurement.from_id = from_id;
    measurement.to_id = to_id;
    measurement.weight = weight;
    measurement.translation = translation;
    measurement.theta = theta;
    measurement.info_matrix = info_mat;
    measurement.trans_precision = trans_precision;
    measurement.rot_precision = rot_precision;
end

function is_odom = is_odom_measurement(line_items, current_odom_ids)
% Determine if measurement is odometry edge based on strict criteria:
% 1) IDs must be sequential (from_idx == to_idx - 1)
% 2) At least one ID must be in current_odom_ids (unless it's empty, i.e., first edge)
%
% Args:
%   line_items: Cell array of strings from line split
%   current_odom_ids: Array of IDs already identified as part of odometry chain
%
% Returns:
%   is_odom: true if edge meets both odometry criteria

    from_idx = str2double(line_items{2});
    to_idx = str2double(line_items{3});
    
    % Condition 1: Must be sequential
    is_sequential = (from_idx == to_idx - 1);
    
    if ~is_sequential
        is_odom = false;
        return;
    end
    is_odom = true;
    % % Condition 2: If current_odom_ids is not empty, at least one ID must be in it
    % if isempty(current_odom_ids)
    %     % First odometry edge - accept it
    %     is_odom = true;
    % else
    %     % Check if either from_idx or to_idx is already in the odometry chain
    %     is_odom = ismember(from_idx, current_odom_ids) || ismember(to_idx, current_odom_ids);
    % end
end

function info_mat = get_symmetric_matrix_from_list_column_major(vals, n)
    info_mat = zeros(n, n);
    idx = 1;
    
    % Fill column by column (column-major)
    for col = 1:n
        for row = 1:col
            info_mat(row, col) = vals(idx);
            if row ~= col
                info_mat(col, row) = vals(idx);
            end
            idx = idx + 1;
        end
    end
end

function [trans_precision, rot_precision] = get_measurement_precisions_from_info_matrix(info_mat)
    n = size(info_mat, 1);
    
    if n == 6  % SE3
        trans_block = info_mat(1:3, 1:3);
        rot_block = info_mat(4:6, 4:6);
    elseif n == 3  % SE2
        trans_block = info_mat(1:2, 1:2);
        rot_block = info_mat(3, 3);
    else
        error('Invalid information matrix size: %d', n);
    end
    
    trans_precision = mean(eig(trans_block));
    
    if isscalar(rot_block)
        rot_precision = rot_block;
    else
        rot_precision = mean(eig(rot_block));
    end
end

function R = quat2rotm(q)
    if length(q) ~= 4
        error('Quaternion must have 4 elements');
    end
    
    % Extract components (g2o uses [qx, qy, qz, qw])
    qx = q(1);
    qy = q(2);
    qz = q(3);
    qw = q(4);
    
    % Normalize
    qnorm = sqrt(qx^2 + qy^2 + qz^2 + qw^2);
    qx = qx / qnorm;
    qy = qy / qnorm;
    qz = qz / qnorm;
    qw = qw / qnorm;
    
    % Build rotation matrix
    R = zeros(3, 3);
    R(1,1) = 1 - 2*(qy^2 + qz^2);
    R(1,2) = 2*(qx*qy - qw*qz);
    R(1,3) = 2*(qx*qz + qw*qy);
    
    R(2,1) = 2*(qx*qy + qw*qz);
    R(2,2) = 1 - 2*(qx^2 + qz^2);
    R(2,3) = 2*(qy*qz - qw*qx);
    
    R(3,1) = 2*(qx*qz - qw*qy);
    R(3,2) = 2*(qy*qz + qw*qx);
    R(3,3) = 1 - 2*(qx^2 + qy^2);
end
