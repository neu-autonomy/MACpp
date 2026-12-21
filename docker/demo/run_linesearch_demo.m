% Headless Octave replication of Table II (Frank-Wolfe variants) of
% "Practical and Performant Enhancements for Maximization of Algebraic
% Connectivity" (ICRA 2026). Mirrors test_fw_mac_linesearch_g2o.m with all
% four variants enabled, without figures.
%
% Environment variables:
%   MAC_REPO     repository root (default: current directory)
%   MAC_EDGES    edge list(s) ("i j w", see g2o_to_edges.m), separated by ':'
%   MAC_MAXITER  Frank-Wolfe iterations (default 45, as upstream)
%   MAC_PCT      fraction of loop closures kept (default 0.2, as upstream)
%   MAC_VARIANTS comma-separated subset of naive,exact,backtracking,pfw,naive_eigs
%                (naive_eigs = naive step size with MATLAB/Octave eigs instead of
%                the paper's shift-invert Cholesky solver, Section IV)
%   MAC_OUT      directory for the results CSV (default: tempdir)

repo = getenv('MAC_REPO');
if isempty(repo), repo = pwd; end
addpath(genpath(fullfile(repo, 'utils')));
addpath(genpath(fullfile(repo, 'fw')));
addpath(repo);

edge_files = strsplit(getenv('MAC_EDGES'), ':');
maxiter = str2double(getenv('MAC_MAXITER'));
if isnan(maxiter), maxiter = 45; end
pct_candidates = str2double(getenv('MAC_PCT'));
if isnan(pct_candidates), pct_candidates = 0.2; end
variants = getenv('MAC_VARIANTS');
if isempty(variants), variants = 'naive,exact,backtracking,pfw,naive_eigs'; end
variants = strsplit(variants, ',');
out_dir = getenv('MAC_OUT');
if isempty(out_dir), out_dir = tempdir; end

chol_solver = 'krylove-chol';  % spelling as in MAC.m
all_sets = struct( ...
  'naive',        struct('name', 'Naive',        'alg', @frank_wolfe,          'stepsize', [],             'eig', chol_solver), ...
  'exact',        struct('name', 'Exact',        'alg', @frank_wolfe,          'stepsize', @fw_exact_step, 'eig', chol_solver), ...
  'backtracking', struct('name', 'Backtracking', 'alg', @frank_wolfe,          'stepsize', @fw_bt_step,    'eig', chol_solver), ...
  'pfw',          struct('name', 'PFW-Exact',    'alg', @pairwise_frank_wolfe, 'stepsize', @fw_exact_step, 'eig', chol_solver), ...
  'naive_eigs',   struct('name', 'Naive-eigs',   'alg', @frank_wolfe,          'stepsize', [],             'eig', 'krylov'));

csv = fopen(fullfile(out_dir, 'table2_results.csv'), 'w');
fprintf(csv, 'dataset,variant,nodes,fixed_edges,candidate_edges,kept,iterations,cum_time_s,lambda2,avg_time_s\n');
for fi = 1:numel(edge_files)
  edge_file = edge_files{fi};
  [~, dname] = fileparts(edge_file);
  % Same steps as test_fw_mac_linesearch_g2o.m
  [odom_edges, lc_edges, num_nodes] = read_edge_file(edge_file);
  num_candidate_edges = size(lc_edges, 1);
  num_kept_edges = round(pct_candidates * num_candidate_edges);
  odom = sparse(odom_edges(:,1), odom_edges(:,2), odom_edges(:,3));
  lc = sparse(lc_edges(:,1), lc_edges(:,2), lc_edges(:,3));
  mac_def = MAC(odom, lc, num_nodes);
  fprintf('[demo] dataset %s: %d nodes, %d fixed, %d candidate edges, keep %d\n', ...
          dname, num_nodes, mac_def.num_fixed_edges, num_candidate_edges, num_kept_edges);
  for vi = 1:numel(variants)
    ps = all_sets.(strtrim(variants{vi}));
    cache = struct('Q', []);
    mac_problem = mac_def.create_problem(cache, true, ps.eig);
    x0 = ones(num_candidate_edges, 1) * num_kept_edges / num_candidate_edges;
    solve_lp = @(g) solve_subset_box_lp(-1*g, int32(num_kept_edges));
    if isempty(ps.stepsize)
      opts = {};
    else
      opts = {'stepsize', ps.stepsize};
    end
    t0 = tic;
    [xfw, ~, logfw] = ps.alg(x0, mac_problem, solve_lp, 'verbose', false, ...
                             'maxiter', maxiter, 'relative_duality_gap_tol', 0.0, opts{:});
    fw_time = toc(t0);
    final_cost = mac_problem(xfw);
    iters = numel(logfw.iter);
    lam = -final_cost;
    fprintf('[demo] %-10s %-13s iters=%d cum_time=%.3f s lambda2=%.4f avg_time=%.4f s\n', ...
            dname, ps.name, iters, fw_time, lam, fw_time / iters);
    fprintf(csv, '%s,%s,%d,%d,%d,%d,%d,%.4f,%.6f,%.6f\n', dname, ps.name, num_nodes, ...
            mac_def.num_fixed_edges, num_candidate_edges, num_kept_edges, iters, fw_time, lam, fw_time / iters);
  end
end
fclose(csv);
