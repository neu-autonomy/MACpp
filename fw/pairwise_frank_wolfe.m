function [x, lower_bound, log] = pairwise_frank_wolfe(initial, problem, solve_lp, varargin)
% PAIRWISE_FRANK_WOLFE Pairwise or Away-steps Frank-Wolfe algorithm.
%
% [x, lower_bound, log] = pairwise_frank_wolfe(initial, problem, solve_lp, ...)
%
% Returns:
%   x           : current iterate (primal)
%   lower_bound : best linearization lower bound seen so far
%   log         : struct with diagnostics
%
% Notes:
% - problem(x) must return [f, gradf]
% - solve_lp(gradf) must return a feasible vertex s minimizing gradf' * s
%
% Options:
% - 'variant': 'pairwise' (default) or 'awaysteps'

    if nargin < 3
        error("pairwise_frank_wolfe requires at least 3 inputs");
    end

    % parse options
    p = inputParser;
    addParameter(p, 'stepsize', []);
    addParameter(p, 'maxiter', 50);
    addParameter(p, 'relative_duality_gap_tol', 1e-5);
    addParameter(p, 'grad_norm_tol', 1e-10);
    addParameter(p, 'verbose', false);
    addParameter(p, 'log', struct());
    addParameter(p, 'variant', 'pairwise');  %%% new
    parse(p, varargin{:});
    params = p.Results;

    % initialize log with canonical fields
    log = params.log;
    if ~isfield(log, 'iter'), log.iter = []; end
    if ~isfield(log, 'point'), log.point = {}; end
    if ~isfield(log, 'cost'), log.cost = []; end
    if ~isfield(log, 'gradient_norm'), log.gradient_norm = []; end
    if ~isfield(log, 'time'), log.time = []; end
    if ~isfield(log, 'lower_bound'), log.lower_bound = []; end
    if ~isfield(log, 'active_set_size'), log.active_set_size = []; end
    if ~isfield(log, 'dual'), log.dual = []; end

    % default stepsize: returns just gamma (or [gamma,info])
    if isempty(params.stepsize)
        stepsize = @(problem, x, gradf, d, L, f_old, f, k) deal( naive_stepsize(k), struct() );
    else
        stepsize = params.stepsize;
    end

    % initialize
    x = initial;
    lower_bound = -inf;
    old_f = inf;
    L = 1;
    time_start = tic;
    info = struct();
    u = -inf;

    % Active set: vertices are saved as cells, weights sum to 1
    active_set.vertices = {x};
    active_set.weights  = 1.0;
    active_set.size     = 1;

    for k = 1:params.maxiter
        [f, gradf] = problem(x);

        % logging
        log.iter(end+1) = k;
        log.point{end+1} = x;
        log.cost(end+1) = f;
        log.gradient_norm(end+1) = norm(gradf);
        log.time(end+1) = toc(time_start);
        log.lower_bound(end+1) = lower_bound;
        log.active_set_size(end+1) = active_set.size;
        log.dual(end+1) = u;

        % Solve linear subproblem
        s = solve_lp(gradf);

        % update linearization lower bound
        lin_bound = f + gradf' * (s - x);
        lower_bound = max(lower_bound, lin_bound);

        % termination checks
        if norm(gradf) < params.grad_norm_tol
            if params.verbose, fprintf('Gradient norm small; stopping.\n'); end
            return;
        end
        if abs(f) > 0 && (f - lower_bound) < params.relative_duality_gap_tol * abs(f)
            if params.verbose, fprintf('Relative duality gap reached: gap=%.2e\n', (f-lower_bound)/abs(f)); end
            return;
        end

        % Compute FW direction/gap
        d_fw = s - x;
        fw_gap = -gradf' * d_fw;
        u = max(u, f + gradf' * d_fw);

        % Best away vertex
        away_idx = 0; best_inner = -inf;
        for j = 1:active_set.size
            v = active_set.vertices{j};
            inner = gradf' * v;
            if inner > best_inner
                best_inner = inner;
                away_idx = j;
            end
        end
        v_away = active_set.vertices{away_idx};
        d_away = x - v_away;
        away_gap = -gradf' * d_away;
        fw_gap = abs(fw_gap);
        away_gap = abs(away_gap)*50;
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        % Choose direction depending on variant
        if strcmpi(params.variant, 'pairwise')
            % --- Pairwise update ---
            d = s - v_away;
            gamma_max = active_set.weights(away_idx);

        elseif strcmpi(params.variant, 'awaysteps')
            % --- Away-steps update ---
            if fw_gap >= away_gap
                % FW step
                d = d_fw;
                gamma_max = 1.0;
            else
                % Away step
                d = d_away;
                gamma_max = active_set.weights(away_idx) / (1 - active_set.weights(away_idx));
            end

        else
            error('Unknown variant: %s', params.variant);
        end
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

        % request stepsize
        out = cell(1, max(1, nargout(stepsize)));
        try
            [gamma, L, info] = stepsize(problem, x, gradf, d, L, old_f, f, k);
        catch
            try
                [gamma, info] = stepsize(problem, x, gradf, d, L, old_f, f, k);
            catch
                [gamma] = stepsize(problem, x, gradf, d, L, old_f, f, k);
                info = struct();
            end
        end
        if isempty(gamma), gamma = 0; end
        gamma = min(gamma, gamma_max);

        % update active set + x
        if strcmpi(params.variant, 'pairwise')
            % decrease away_idx, increase s
            active_set.weights(away_idx) = active_set.weights(away_idx) - gamma;
            s_idx = find(cellfun(@(v) isequal(v,s), active_set.vertices), 1);
            if isempty(s_idx)
                active_set.vertices{end+1} = s;
                active_set.weights(end+1) = gamma;
                active_set.size = active_set.size + 1;
            else
                active_set.weights(s_idx) = active_set.weights(s_idx) + gamma;
            end
            x = x + gamma * d;

        elseif strcmpi(params.variant, 'awaysteps')
            if fw_gap >= away_gap
                % FW step: add/update s
                s_idx = find(cellfun(@(v) isequal(v,s), active_set.vertices), 1);
                if isempty(s_idx)
                    active_set.vertices{end+1} = s;
                    active_set.weights(end+1) = 0;
                    active_set.size = active_set.size + 1;
                    s_idx = active_set.size;
                end
                active_set.weights = (1 - gamma) * active_set.weights;
                active_set.weights(s_idx) = active_set.weights(s_idx) + gamma;
                x = x + gamma * d;
            else
                % Away step: reduce away vertex
                active_set.weights = (1 + gamma) * active_set.weights;
                active_set.weights(away_idx) = active_set.weights(away_idx) - gamma;
                x = x + gamma * d;
            end
        end

        % prune small weights
        tol_remove = 1e-12;
        keep = active_set.weights > tol_remove;
        active_set.vertices = active_set.vertices(keep);
        active_set.weights  = active_set.weights(keep);
        active_set.size = numel(active_set.weights);

        % renormalize weights
        if abs(sum(active_set.weights) - 1) > 1e-10
            active_set.weights = active_set.weights / sum(active_set.weights);
        end

        old_f = f;

        % verbose
        if params.verbose
            if isstruct(info) && isfield(info, 'iters')
                fprintf('[%s] Iter %d: f=%.6e, ||g||=%.2e, gap=%.2e, gamma=%.2e, active=%d, step_iters=%d\n', ...
                    params.variant, k, f, norm(gradf), f - lower_bound, gamma, active_set.size, info.iters);
            else
                fprintf('[%s] Iter %d: f=%.6e, ||g||=%.2e, gap=%.2e, gamma=%.2e, active=%d\n', ...
                    params.variant, k, f, norm(gradf), f - lower_bound, gamma, active_set.size);
            end
        end
    end

    if params.verbose
        fprintf('Max iterations reached.\n');
    end
end

function gamma = naive_stepsize(k)
    gamma = 2.0 / (k + 1.0);
end
