function g2o_to_edges(g2o_file, edge_file)
% G2O_TO_EDGES  Convert a 2D/3D g2o pose graph to the "i j w" edge list read
% by utils/read_edge_file.m (0-based ids, one edge per line).
%
% The weight is the rotational precision (kappa) of each measurement, the
% convention of the original MAC code (MarineRoboticsGroup/mac, rpm_to_mac):
%   EDGE_SE2: w = I33 (information of theta; g2o stores the upper triangle
%             of the 3x3 information matrix row by row: I11 I12 I13 I22 I23 I33)
%   EDGE_SE3:QUAT: w = 3 / (2 trace(inv(rotation information block))), as in
%             MAC's examples/pose_graph_utils.py.
% Vertices are ignored.
  txt = fileread(g2o_file);
  lines = regexp(txt, '\r?\n', 'split');
  out = fopen(edge_file, 'w');
  if out < 0
    error('g2o_to_edges: cannot write %s', edge_file);
  end
  count = 0;
  for k = 1:numel(lines)
    items = regexp(strtrim(lines{k}), '\s+', 'split');
    if isempty(items) || isempty(items{1})
      continue;
    end
    switch items{1}
      case 'EDGE_SE2'
        v = str2double(items(2:end));
        w = v(11);
      case 'EDGE_SE3:QUAT'
        v = str2double(items(2:end));
        info = zeros(6);
        idx = 10;
        for r = 1:6
          for c = r:6
            info(r, c) = v(idx); info(c, r) = v(idx); idx = idx + 1;
          end
        end
        w = 3 / (2 * trace(inv(info(4:6, 4:6))));
      otherwise
        continue;
    end
    fprintf(out, '%d %d %.10g\n', v(1), v(2), w);
    count = count + 1;
  end
  fclose(out);
  fprintf('[demo] wrote %d edges to %s\n', count, edge_file);
end
