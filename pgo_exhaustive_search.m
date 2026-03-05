clear all, close all;
addpath('fw')
addpath('utils')
addpath('utils/rounding/')
addpath('')

%% Read File
data_dir = 'data/short_bridge/';
paths = {'pose_graph_19700101_001041_454.g2o'};

keep_edges_fixed = false;

for path_idx = 1:length(paths)
    path = paths{path_idx};    
    fprintf('Processing: %s\n', path);
    
    % Read g2o file with full measurement data
    [odom_edges, lc_edges, num_nodes, vertices, odom_measurements, lc_measurements] = ...
        read_g2o_file_full(strcat(data_dir, path));
    
    % Determine if this is 2D or 3D pose graph
    if isfield(vertices{1}, 'theta')
        is_3d = false;
        fprintf('Detected 2D pose graph\n');
    else
        is_3d = true;
        fprintf('Detected 3D pose graph\n');
    end
    
    %% Build MATLAB poseGraph object
    if is_3d
        pg = poseGraph3D('MaxNumEdges', size(odom_edges,1) + size(lc_edges,1), ...
                         'MaxNumNodes', num_nodes);
    else
        pg = poseGraph('MaxNumEdges', size(odom_edges,1) + size(lc_edges,1), ...
                       'MaxNumNodes', num_nodes);
    end
    
    % Add initial node estimates (if available)
    % if ~isempty(vertices)
    %     for i = 1:length(vertices)
    %         node = vertices{i};
    %         if is_3d
    %             % For SE3: create SE3 pose
    %             tform = trvec2tform(node.translation) * rotm2tform(node.rotation);
    %             addNode(pg, node.id+1, tform);  % +1 for MATLAB indexing
    %         else
    %             % For SE2: [x, y, theta]
    %             pose = [node.translation, node.theta];
    %             addNode(pg, node.id+1, pose);
    %         end
    %     end
    % end
    
    % Add odometry edges
    fprintf('Adding %d odometry edges...\n', length(odom_measurements));
    for i = 1:length(odom_measurements)
        meas = odom_measurements{i};
        if is_3d
            % For SE3
            % relPose = trvec2tform(meas.translation) * rotm2tform(meas.rotation);
            relPose = [meas.translation, rotm2quat(meas.rotation)];
            infomat = meas.info_matrix(triu(true(size(meas.info_matrix))));
            addRelativePose(pg, relPose, infomat, meas.from_id, meas.to_id);
        else
            % For SE2: [x, y, theta]
            relPose = [meas.translation, meas.theta];
            addRelativePose(pg, relPose, meas.info_matrix, meas.from_id, meas.to_id);
        end
    end
    
    % Add loop closure edges
    fprintf('Adding %d loop closure edges...\n', length(lc_measurements));
    for i = 1:length(lc_measurements)
        meas = lc_measurements{i};
        if is_3d
            % For SE3
            % relPose = trvec2tform(meas.translation) * rotm2tform(meas.rotation);
            relPose = [meas.translation, rotm2quat(meas.rotation)];
            infomat = meas.info_matrix(triu(true(size(meas.info_matrix))));
            addRelativePose(pg, relPose, infomat, meas.from_id, meas.to_id);
        else
            % For SE2: [x, y, theta]
            relPose = [meas.translation, meas.theta];
            addRelativePose(pg, relPose, meas.info_matrix, meas.from_id, meas.to_id);
        end
    end
    
    %% Optimize pose graph
    fprintf('Optimizing pose graph...\n');
    tic;
    updatedPG = optimizePoseGraph(pg);
    opt_time = toc;
    fprintf('Optimization completed in %.3f seconds\n', opt_time);
    
    %% Store results
    results = struct();
    results.original_graph = pg;
    results.optimized_graph = updatedPG;
    results.num_nodes = num_nodes;
    results.num_odom_edges = size(odom_edges, 1);
    results.num_lc_edges = size(lc_edges, 1);
    results.opt_time = opt_time;
    results.is_3d = is_3d;
    
    % Extract optimized poses
    results.optimized_poses = cell(num_nodes, 1);
    for i = 1:num_nodes
        results.optimized_poses{i} = updatedPG.nodeEstimate(i);
    end
    
    % Display some statistics
    fprintf('\n=== Optimization Results ===\n');
    fprintf('Number of nodes: %d\n', num_nodes);
    fprintf('Number of odometry edges: %d\n', size(odom_edges, 1));
    fprintf('Number of loop closures: %d\n', size(lc_edges, 1));
    fprintf('Optimization time: %.3f seconds\n', opt_time);
    
    %% Visualize (optional)
    figure;
    if is_3d
        show(updatedPG, 'IDs', 'off');
        title(sprintf('Optimized 3D Pose Graph: %s', path), 'Interpreter', 'none');
        view(3);
    else
        show(updatedPG, 'IDs', 'off');
        title(sprintf('Optimized 2D Pose Graph: %s', path), 'Interpreter', 'none');
        axis equal;
    end
    
    % Save results
    save_name = sprintf('pgo_results_%s.mat', strrep(path, '.g2o', ''));
    save(fullfile(data_dir, save_name), 'results');
    fprintf('Results saved to: %s\n', fullfile(data_dir, save_name));
end

fprintf('\nAll pose graphs processed successfully!\n');