function measurements = convert_to_sesync_format(odom_measurements, lc_measurements)
% CONVERT_TO_SESYNC_MEASUREMENTS Convert read_g2o_file_full output to SE-Sync format
%
% Args:
%   odom_measurements: Cell array of odometry measurement structs
%   lc_measurements: Cell array of loop closure measurement structs
%
% Returns:
%   measurements: Struct in SE-Sync format with fields:
%     - edges: [m x 2] matrix of edge connections [from_id+1, to_id+1]
%     - R: Cell array of rotation matrices
%     - t: Cell array of translation vectors
%     - kappa: Cell array of rotational precisions
%     - tau: Cell array of translational precisions

    % Combine all measurements
    all_measurements = [odom_measurements; lc_measurements];
    num_measurements = length(all_measurements);
    
    % Initialize outputs
    edges = zeros(num_measurements, 2);
    R = cell(num_measurements, 1);
    t = cell(num_measurements, 1);
    kappa = cell(num_measurements, 1);
    tau = cell(num_measurements, 1);
    
    % Convert each measurement
    for i = 1:num_measurements
        meas = all_measurements{i};
        
        edges(i, :) = [meas.from_id, meas.to_id];
        
        % Determine dimensionality
        if isfield(meas, 'quaternion')
            % 3D measurement (SE3)
            % Store rotation matrix
            R{i} = meas.rotation;
            
            % Store translation
            t{i} = meas.translation(:);  % Ensure column vector
            
            % Extract rotational and translational information matrices
            info_mat = meas.info_matrix;
            trans_info = info_mat(1:3, 1:3);
            rot_info = info_mat(4:6, 4:6);
            
            % Compute precisions using SE-Sync formula
            % tau: translational precision = 3 / trace(inv(trans_info))
            if isfield(meas, 'trans_precision')               
                tau{i} = meas.trans_precision;
            else
                try
                    tau{i} = 3 / trace(inv(trans_info));
                catch
                    % If inversion fails, use trace of info directly (approximation)
                    warning('Failed to invert trans_info for measurement %d, using trace approximation', i);
                    tau{i} = trace(trans_info) / 3;
                end
            end
            % kappa: rotational precision = 3 / (2 * trace(inv(rot_info)))
            if isfield(meas, 'rot_precision')
                kappa{i} = meas.rot_precision;
            else
                try
                    kappa{i} = 3 / (2 * trace(inv(rot_info)));
                catch
                    % If inversion fails, use trace of info directly (approximation)
                    warning('Failed to invert rot_info for measurement %d, using trace approximation', i);
                    kappa{i} = trace(rot_info) / 3;
                end
            end
            % Check for invalid values
            if ~isfinite(tau{i}) || tau{i} <= 0
                warning('Invalid tau for measurement %d: %.6f, setting to 1.0', i, tau{i});
                % tau{i} = 1.0;
            end
            if ~isfinite(kappa{i}) || kappa{i} <= 0
                warning('Invalid kappa for measurement %d: %.6f, setting to 1.0', i, kappa{i});
                kappa{i} = 1.0;
            end
            
        else
            % 2D measurement (SE2)
            % Store rotation matrix (2x2 from angle)
            theta = meas.theta;
            R{i} = [cos(theta), -sin(theta); 
                    sin(theta), cos(theta)];
            
            % Store translation
            t{i} = meas.translation(:);  % Ensure column vector
            
            % Extract information matrix components
            info_mat = meas.info_matrix;
            trans_info = info_mat(1:2, 1:2);
            rot_info = info_mat(3, 3);
            
            % Compute precisions using SE-Sync formula
            % tau: translational precision = 2 / trace(inv(trans_info))
            try
                tau{i} = 2 / trace(inv(trans_info));
            catch
                % If inversion fails, use trace of info directly (approximation)
                warning('Failed to invert trans_info for measurement %d, using trace approximation', i);
                tau{i} = trace(trans_info) / 2;
            end
            
            % kappa: rotational precision (scalar for SE2)
            kappa{i} = rot_info;
            
            % Check for invalid values
            if ~isfinite(tau{i}) || tau{i} <= 0
                warning('Invalid tau for measurement %d: %.6f, setting to 1.0', i, tau{i});
                tau{i} = 1.0;
            end
            if ~isfinite(kappa{i}) || kappa{i} <= 0
                warning('Invalid kappa for measurement %d: %.6f, setting to 1.0', i, kappa{i});
                kappa{i} = 1.0;
            end
        end
    end
    
    % Package into measurements struct
    measurements = struct();
    measurements.edges = edges;
    measurements.R = R;
    measurements.t = t;
    measurements.kappa = kappa;
    measurements.tau = tau;
    
    % Validate measurements
    fprintf('Converted %d measurements to SE-Sync format\n', num_measurements);
    fprintf('  Edge ID range: [%d, %d]\n', min(min(edges)), max(max(edges)));
    
    % Check for any invalid precisions
    tau_vals = cell2mat(tau);
    kappa_vals = cell2mat(kappa);
    if any(~isfinite(tau_vals)) || any(tau_vals <= 0)
        warning('Found invalid tau values!');
    end
    if any(~isfinite(kappa_vals)) || any(kappa_vals <= 0)
        warning('Found invalid kappa values!');
    end
    fprintf('  Tau range: [%.6f, %.6f]\n', min(tau_vals), max(tau_vals));
    fprintf('  Kappa range: [%.6f, %.6f]\n', min(kappa_vals), max(kappa_vals));
end
