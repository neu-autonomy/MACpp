function [odom_edges, lc_edges, num_nodes, vertices] = read_g2o_file(filepath)
% MATLAB version of Python parse_3d_g2o_file and parse_2d_g2o_file
% Parses .g2o files for SLAM/PGO datasets
%
% Args:
%   filepath: Path to .g2o file
%
% Returns:
%   odom_edges: [n x 3] matrix of odometry edges [from_id, to_id, weight]
%   lc_edges: [m x 3] matrix of loop closure edges [from_id, to_id, weight]
%   num_nodes: Number of pose nodes in the graph
%   vertices: Cell array of pose variable structs (one per unique vertex)

    % Constants for line types
    SE3_VARIABLE = 'VERTEX_SE3:QUAT';
    EDGE_SE3 = 'EDGE_SE3:QUAT';
    SE2_VARIABLE = 'VERTEX_SE2';
    EDGE_SE2 = 'EDGE_SE2';
    
    % Check file exists
    if ~isfile(filepath)
        error('File not found: %s', filepath);
    end
    
    fprintf('Parsing g2o file: %s\n', filepath);
    
    % Initialize storage
    odom_edges = [];
    lc_edges = [];
    pose_ids = [];
    vertices = {};  % Cell array to store pose variables
    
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
                vertices = [vertices; pose_var];  % Store pose variable
                
            elseif strcmp(line_type, EDGE_SE3)
                edge = convert_se3_measurement_line_to_edge(items);
                if ~isempty(edge)
                    if is_odom_measurement(items)
                        odom_edges = [odom_edges; edge];
                    else
                        lc_edges = [lc_edges; edge];
                    end
                end
                
            % Handle SE2 (2D) format
            elseif strcmp(line_type, SE2_VARIABLE)
                pose_var = convert_se2_var_line_to_pose_variable(items);
                pose_ids = [pose_ids; pose_var.id];
                vertices = [vertices; pose_var];  % Store pose variable
                
            elseif strcmp(line_type, EDGE_SE2)
                edge = convert_se2_measurement_line_to_edge(items);
                if ~isempty(edge)
                    if is_odom_measurement(items)
                        odom_edges = [odom_edges; edge];
                    else
                        lc_edges = [lc_edges; edge];
                    end
                end
            end
        end
        
        fclose(fid);
    odom_edges(:,1:2) = odom_edges(:,1:2) + 1;
    lc_edges(:,1:2) = lc_edges(:,1:2) + 1;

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
    
    fprintf('Finished parsing g2o file: %s\n', filepath);
    fprintf('  Nodes: %d, Odometry edges: %d, Loop closures: %d\n', ...
        num_nodes, size(odom_edges, 1), size(lc_edges, 1));
    
    % Convert vertices cell array to column vector for consistency
    % vertices = vertices(:);
end

%% Helper Functions

function pose_var = convert_se3_var_line_to_pose_variable(line_items)
% Converts g2o line items for SE3 variable to pose structure
%
% Args:
%   line_items: Cell array of strings from line split
%
% Returns:
%   pose_var: Struct with fields {id, translation, rotation, timestamp}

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

function edge = convert_se3_measurement_line_to_edge(line_items)
% Converts g2o line items for SE3 measurement to edge [from, to, weight]
%
% Args:
%   line_items: Cell array of strings from line split
%
% Returns:
%   edge: [1x3] array [from_id, to_id, weight] or empty if invalid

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
    no_translation = all(abs(translation) < 1e-10);
    rot = quat2rotm(quat);
    no_rotation = all(all(abs(rot - eye(3)) < 1e-10));
    
    if no_translation && no_rotation
        edge = [];
        return;
    end
    
    % Parse information matrix (indices 11:31)
    info_mat_size = 6;
    info_vals = zeros(1, 21);  % Upper triangular: 6*7/2 = 21 elements
    for i = 1:21
        info_vals(i) = str2double(line_items{10 + i});
    end
    
    % Build symmetric information matrix from column-major upper triangular
    info_mat = get_symmetric_matrix_from_list_column_major(info_vals, info_mat_size);
    
    % Extract precisions
    [trans_precision, rot_precision] = get_measurement_precisions_from_info_matrix(info_mat);
    
    % Compute weight (you can modify this based on your needs)
    % Common options: geometric mean, product, min, etc.
    weight = sqrt(trans_precision * rot_precision);
    
    edge = [from_id, to_id, weight];
end

function pose_var = convert_se2_var_line_to_pose_variable(line_items)
% Converts g2o line items for SE2 variable to pose structure
%
% Args:
%   line_items: Cell array of strings from line split
%
% Returns:
%   pose_var: Struct with fields {id, translation, theta, timestamp}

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

function edge = convert_se2_measurement_line_to_edge(line_items)
% Converts g2o line items for SE2 measurement to edge [from, to, weight]
%
% Args:
%   line_items: Cell array of strings from line split
%
% Returns:
%   edge: [1x3] array [from_id, to_id, weight] or empty if invalid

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
        return;
    end
    
    % Parse information matrix (indices 7:12)
    info_mat_size = 3;
    info_vals = zeros(1, 6);  % Upper triangular: 3*4/2 = 6 elements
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
end

function is_odom = is_odom_measurement(line_items)
% Determine if measurement is odometry (sequential) edge
%
% Args:
%   line_items: Cell array of strings from line split
%
% Returns:
%   is_odom: true if from_idx == to_idx - 1

    from_idx = str2double(line_items{2});
    to_idx = str2double(line_items{3});
    is_odom = (from_idx == to_idx - 1);
end

function info_mat = get_symmetric_matrix_from_list_column_major(vals, n)
% Build symmetric matrix from upper triangular values in column-major order
%
% Args:
%   vals: Vector of upper triangular values
%   n: Matrix dimension
%
% Returns:
%   info_mat: [n x n] symmetric matrix

    info_mat = zeros(n, n);
    idx = 1;
    
    % Fill column by column (column-major)
    for col = 1:n
        for row = 1:col
            info_mat(row, col) = vals(idx);
            if row ~= col
                info_mat(col, row) = vals(idx);  % Symmetry
            end
            idx = idx + 1;
        end
    end
end

function [trans_precision, rot_precision] = get_measurement_precisions_from_info_matrix(info_mat)
% Extract translation and rotation precisions from information matrix
%
% Args:
%   info_mat: Information (inverse covariance) matrix
%
% Returns:
%   trans_precision: Translation precision (mean of translation block eigenvalues)
%   rot_precision: Rotation precision (mean of rotation block eigenvalues)

    n = size(info_mat, 1);
    
    if n == 6  % SE3
        % Translation block: first 3x3
        trans_block = info_mat(1:3, 1:3);
        % Rotation block: last 3x3
        rot_block = info_mat(4:6, 4:6);
        
    elseif n == 3  % SE2
        % Translation block: first 2x2
        trans_block = info_mat(1:2, 1:2);
        % Rotation: just the scalar info_mat(3,3)
        rot_block = info_mat(3, 3);
        
    else
        error('Invalid information matrix size: %d', n);
    end
    
    % Compute precisions as mean of eigenvalues (or trace/dimension)
    trans_precision = mean(eig(trans_block));
    
    if isscalar(rot_block)
        rot_precision = rot_block;
    else
        rot_precision = mean(eig(rot_block));
    end
end

function R = quat2rotm(q)
% Convert quaternion to rotation matrix
% q = [qx, qy, qz, qw] or [qw, qx, qy, qz] depending on convention
%
% Assumes g2o convention: [qx, qy, qz, qw]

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
% def convert_se3_var_line_to_pose_variable(
%     line_items: List[str],
% ) -> PoseVariable3D:
%     """converts the g2o line items for a SE3 variable to a PoseVariable3D object.

%     Args:
%         line_items (List[str]): List of items in a line of a g2o file.

%     Returns:
%         PoseVariable3D: PoseVariable3D object corresponding to the line items.
%     """
%     assert (
%         line_items[0] == SE3_VARIABLE
%     ), f"Line type is not {SE3_VARIABLE}, it is {line_items[0]}"
%     pose_num_idx = 1
%     translation_idx_bounds = (2, 5)
%     quat_idx_bounds = (5,)
%     timestep = int(line_items[pose_num_idx])
%     pose_name = f"A{timestep}"

%     # get the translation
%     translation_vals = [
%         float(x)
%         for x in line_items[translation_idx_bounds[0] : translation_idx_bounds[1]]
%     ]
%     assert len(translation_vals) == 3
%     translation = (translation_vals[0], translation_vals[1], translation_vals[2])

%     # get the rotation
%     quat_vals = [float(x) for x in line_items[quat_idx_bounds[0] :]]
%     quat = np.array(quat_vals)
%     rot = get_rotation_matrix_from_quat(quat)

%     pose_var = PoseVariable3D(pose_name, translation, rot, float(timestep))
%     return pose_var


% def convert_se3_measurement_line_to_pose_measurement(
%     line_items: List[str],
% ) -> Optional[PoseMeasurement3D]:
%     """converts the g2o line items for a SE3 measurement to a PoseMeasurement3D
%     object.

%     Args:
%         line_items (List[str]): List of items in a line of a g2o
%         file.

%     Returns:
%         Optional[PoseMeasurement3D]: PoseMeasurement3D object corresponding to
%         the line. Returns None if the measurement is not a movement (no trans or
%         rotation)
%     """
%     assert (
%         line_items[0] == EDGE_SE3
%     ), f"Line type is not {EDGE_SE3}, it is {line_items[0]}"
%     assert len(line_items) == 31, f"Line has {len(line_items)} items, not 31"

%     # where the indices are in the line items
%     pose_num_idx = 1
%     pose_num_idx_2 = 2
%     translation_idx_bounds = (3, 6)
%     quat_idx_bounds = (6, 10)
%     cov_idx_bounds = (10, len(line_items))

%     # get the pose names
%     from_pose_name = f"A{line_items[pose_num_idx]}"
%     to_pose_name = f"A{line_items[pose_num_idx_2]}"

%     # timestamp is the same as the greatest pose number
%     timestamp = max(int(line_items[pose_num_idx]), int(line_items[pose_num_idx_2]))

%     # get the translation
%     translation_vals = [
%         float(x)
%         for x in line_items[translation_idx_bounds[0] : translation_idx_bounds[1]]
%     ]
%     translation = np.array(translation_vals)

%     # get the rotation
%     quat_vals = [float(x) for x in line_items[quat_idx_bounds[0] : quat_idx_bounds[1]]]
%     quat = np.array(quat_vals)
%     rot = get_rotation_matrix_from_quat(quat)

%     no_translation = np.allclose(translation, np.zeros(3))
%     no_rotation = np.allclose(rot, np.eye(3))
%     if no_translation and no_rotation:
%         pass
%         # return None

%     # parse information matrix
%     info_mat_size = 6
%     info_vals = [float(x) for x in line_items[cov_idx_bounds[0] : cov_idx_bounds[1]]]
%     info_mat = get_symmetric_matrix_from_list_column_major(info_vals, info_mat_size)
%     trans_precision, rot_precision = get_measurement_precisions_from_info_matrix(
%         info_mat, matrix_dim=info_mat_size
%     )

%     if trans_precision < 0.5 or rot_precision < 0.5:
%         err = f"Low precisions! Trans: {trans_precision}, Rot: {rot_precision}"
%         logger.warning(err + f" low-precision factor {C.count}")

%     # form pose measurement
%     pose_measurement = PoseMeasurement3D(
%         from_pose_name,
%         to_pose_name,
%         translation,
%         rot,
%         trans_precision,
%         rot_precision,
%         float(timestamp),
%     )
%     return pose_measurement


% def is_odom_measurement(line_items: List[str]) -> bool:
%     """Determine if a line of a g2o file is an odometry measurement.

%     Args:
%         line_items: List of items in a line of a g2o file.

%     Returns:
%         True if the line is an odometry measurement, False otherwise.
%     """
%     assert (
%         line_items[0] == EDGE_SE3 or line_items[0] == EDGE_SE2
%     ), f"Line type is not {EDGE_SE3} or {EDGE_SE2}, it is {line_items[0]}"
%     from_idx, to_idx = int(line_items[1]), int(line_items[2])
%     return from_idx == to_idx - 1


% def parse_3d_g2o_file(filepath: str):
%     # read the file line-by-line
%     logger.info(f"Parsing 3D g2o file: {filepath}")

%     if not isfile(filepath):
%         raise FileNotFoundError(f"File not found: {filepath}")

%     fg = FactorGraphData(dimension=3)

%     with open(filepath, "r") as f:
%         lines = f.readlines()
%         for line in lines:
%             items = line.split()
%             line_type = items[0]
%             if line_type == SE3_VARIABLE:
%                 new_pose_var = convert_se3_var_line_to_pose_variable(items)
%                 fg.add_pose_variable(new_pose_var)
%             elif line_type == EDGE_SE3:
%                 new_pose_measurement = convert_se3_measurement_line_to_pose_measurement(
%                     items
%                 )
%                 if new_pose_measurement is None:
%                     pose_0 = items[1]
%                     pose_1 = items[2]
%                     logger.warning(
%                         f"Skipping measurement between: {pose_0} and {pose_1}"
%                     )
%                     continue

%                 if is_odom_measurement(items):
%                     robot_idx = 0  # only 1 robot in g2o files
%                     fg.add_odom_measurement(robot_idx, new_pose_measurement)
%                 else:
%                     fg.add_loop_closure(new_pose_measurement)
%             else:
%                 raise ValueError(f"Unsupported line type for 3D: {line_type}")

%     logger.info(f"Finished parsing 3D g2o file: {filepath}")
%     return fg


% def convert_se2_var_line_to_pose_variable(
%     line_items: List[str],
% ) -> PoseVariable2D:
%     """converts the g2o line items for a SE2 variable to a PoseVariable3D object.

%     Args:
%         line_items (List[str]): List of items in a line of a g2o file.

%     Returns:
%         PoseVariable3D: PoseVariable3D object corresponding to the line items.
%     """
%     assert (
%         line_items[0] == SE2_VARIABLE
%     ), f"Line type is not {SE2_VARIABLE}, it is {line_items[0]}"
%     pose_num_idx = 1
%     translation_idx_bounds = (2, 4)
%     theta_idx = 4
%     timestamp = int(line_items[pose_num_idx])
%     pose_name = f"A{timestamp}"

%     # get the translation
%     translation_vals = [
%         float(x)
%         for x in line_items[translation_idx_bounds[0] : translation_idx_bounds[1]]
%     ]
%     assert len(translation_vals) == 2
%     translation = (translation_vals[0], translation_vals[1])

%     # get the rotation
%     theta = float(line_items[theta_idx])

%     pose_var = PoseVariable2D(pose_name, translation, theta, float(timestamp))
%     return pose_var


% def convert_se2_measurement_line_to_pose_measurement(
%     line_items: List[str],
% ) -> Optional[PoseMeasurement2D]:
%     """converts the g2o line items for a SE2 measurement to a PoseMeasurement2D
%     object.

%     Args:
%         line_items (List[str]): List of items in a line of a g2o
%         file.

%     Returns:
%         Optional[PoseMeasurement3D]: PoseMeasurement3D object corresponding to
%         the line. Returns None if the measurement is
%         not
%     """
%     assert (
%         line_items[0] == EDGE_SE2
%     ), f"Line type is not {EDGE_SE2}, it is {line_items[0]}"
%     assert len(line_items) == 12, f"Line has {len(line_items)} items, not 12"

%     # where the indices are in the line items
%     pose_num_idx = 1
%     pose_num_idx_2 = 2
%     translation_idx_bounds = (3, 5)
%     theta_idx = 5
%     cov_idx_bounds = (6, len(line_items))

%     # get the pose names
%     from_pose_name = f"A{line_items[pose_num_idx]}"
%     to_pose_name = f"A{line_items[pose_num_idx_2]}"

%     # timestamp is the same as the greatest pose number
%     timestamp = max(int(line_items[pose_num_idx]), int(line_items[pose_num_idx_2]))

%     # get the translation
%     translation_vals = [
%         float(x)
%         for x in line_items[translation_idx_bounds[0] : translation_idx_bounds[1]]
%     ]
%     translation = np.array(translation_vals)

%     # get the rotation
%     theta = float(line_items[theta_idx])

%     no_translation = np.allclose(translation, np.zeros(2))
%     no_rotation = np.allclose(theta, 0)
%     if no_translation and no_rotation:
%         pass
%         # return None

%     # parse information matrix
%     info_mat_size = 3
%     info_vals = [float(x) for x in line_items[cov_idx_bounds[0] : cov_idx_bounds[1]]]
%     info_mat = get_symmetric_matrix_from_list_column_major(info_vals, info_mat_size)
%     (
%         translation_precision,
%         theta_precision,
%     ) = get_measurement_precisions_from_info_matrix(info_mat, matrix_dim=info_mat_size)

%     rpm = PoseMeasurement2D(
%         from_pose_name,
%         to_pose_name,
%         x=translation[0],
%         y=translation[1],
%         theta=theta,
%         translation_precision=translation_precision,
%         rotation_precision=theta_precision,
%         timestamp=float(timestamp),
%     )

%     return rpm


% def parse_2d_g2o_file(filepath: str):
%     # read the file line-by-line
%     logger.info(f"Parsing 2D g2o file: {filepath}")

%     if not isfile(filepath):
%         raise FileNotFoundError(f"File not found: {filepath}")

%     fg = FactorGraphData(dimension=2)

%     with open(filepath, "r") as f:
%         lines = f.readlines()
%         for line in lines:
%             items = line.split()
%             line_type = items[0]
%             if line_type == SE2_VARIABLE:
%                 new_pose_var = convert_se2_var_line_to_pose_variable(items)
%                 fg.add_pose_variable(new_pose_var)
%             elif line_type == EDGE_SE2:
%                 new_pose_measurement = convert_se2_measurement_line_to_pose_measurement(
%                     items
%                 )
%                 if new_pose_measurement is None:
%                     pose_0 = items[1]
%                     pose_1 = items[2]
%                     logger.warning(
%                         f"Skipping measurement between: {pose_0} and {pose_1}"
%                     )
%                     continue

%                 if is_odom_measurement(items):
%                     robot_idx = 0  # only 1 robot in g2o files
%                     fg.add_odom_measurement(robot_idx, new_pose_measurement)
%                 else:
%                     fg.add_loop_closure(new_pose_measurement)
%             else:
%                 raise ValueError(f"Unsupported line type for 2D: {line_type}")

%     logger.info(f"Finished parsing 2D g2o file: {filepath}")
%     return fg
