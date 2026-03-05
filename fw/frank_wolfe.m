function [x, u, log] = frank_wolfe(initial, problem, solve_lp, varargin)
% FRANK_WOLFE Frank-Wolfe algorithm for minimizing a convex function.
%
% Parameters:
%   initial : array-like
%       Initial guess for the minimizer.
%   problem : function handle
%       Function returning a tuple [f, gradf] where f is the objective function.
%   solve_lp : function handle
%       Solve the Frank-Wolfe LP subproblem over the feasible set.
%   stepsize : function handle, optional
%       Step size function.
%   maxiter : int, optional
%       Maximum number of iterations to perform.
%   relative_duality_gap_tol : float, optional
%       Tolerance for the *relative* duality gap.
%   grad_norm_tol : float, optional
%       Tolerance for the norm of the gradient.
%   min_relative_cost_reduction_tol : float, optional
%       Tolerance for minimum relative cost reduction.
%   verbose : bool, optional
%       Whether to print iteration information.
%   log : struct, optional
%       Log structure for tracking iterations.
%
% Returns:
%   x : array-like
%       The minimizer.
%   u : float
%       Dual upper bound.
    if nargin < 3
        error("frank wolfe requires at least 3 inputs:")
    end
    % Parse optional parameters
    p = inputParser;
    addParameter(p, 'stepsize', []);
    addParameter(p, 'maxiter', 50);
    addParameter(p, 'relative_duality_gap_tol', 1e-5);
    % addParameter(p, 'descent direction magnitude ', 1e-5);

    addParameter(p, 'grad_norm_tol', 1e-10);
    % addParameter(p, 'min_relative_cost_reduction_tol', 1e-5);
    addParameter(p, 'verbose', false);
    addParameter(p, 'log', struct());
    addParameter(p, 'prec_freq', -1);
    addParameter(p, 'preconditioner', []);
    
    parse(p, varargin{:});
    params = p.Results;
    log = params.log;

    if ~isfield(log, 'iter')
        log.iter = [];
    end
    if ~isfield(log, 'point')
        log.point = {};
    end
    if ~isfield(log, 'cost')
        log.cost = [];
    end
    if ~isfield(log, 'gradient_norm')
        log.gradient_norm = [];
    end
    if ~isfield(log, 'time')
        log.time = [];
    end
    if ~isfield(log, 'precond_time')
        log.precond_time = [];
    end
    if ~isfield(log, 'dual')
        log.dual = [];
    end
    if ~isfield(log, 'problem_log')
        log.problem_log = {};
    end
    % Default stepsize function
    if isempty(params.stepsize)
        % stepsize = @(problem, x, g, d, k) naive_stepsize(k);
        stepsize = @(problem, x, gradf, d, Lt, fx1, fx, k) deal(naive_stepsize(k), struct());

    else
        stepsize = params.stepsize;
    end
    
    % Initialize variables
    x = initial;
    u = -inf;
    old_f = inf;
    % log = params.log;
    time_taken = 0;
    nstep_out = nargout(stepsize);

    st = tic;
    for i = 1:params.maxiter
        precond_start = tic;
        if isempty(params.preconditioner)
            % warning("No preconditioner set, using default")
            % warning("No preconditioner set, setting prec_freq to -1")
            preconditioner = [];
        else
             switch params.prec_freq
                case -1 % no preconditioner
                    preconditioner = [];
                case -2 % precondition off the data matrix/preconditioner default
                    if i == 1
                        preconditioner = params.preconditioner([]);
                    end
                case -3 % precondition off of initial guess
                    if i == 1
                        preconditioner = params.preconditioner(initial);
                    end
                otherwise
                    if i == 1 || mod(i,params.prec_freq) == 0
                        preconditioner = params.preconditioner(x);
                    end
             end
        end
        precond_time = toc(precond_start);
        problem_prec = @(x) problem(x, preconditioner);

        % Compute objective value and gradient\
        [f, gradf, prob_log] = problem_prec(x);

        % Log iteration data
        if ~isempty(fieldnames(log))
            log.iter(end+1) = i;
            log.point{end+1} = x;
            log.cost(end+1) = f;
            log.dual(end+1) = u;
            log.gradient_norm(end+1) = norm(gradf);
            log.time(end+1) = time_taken;
            log.precond_time(end+1) = precond_time;
            log.problem_log{end+1} = prob_log;
        end
        
        % Solve the direction-finding subproblem
        s = solve_lp(gradf);

        % Compute dual upper bound from linear approximation
        d = s-x; % descent direction
        u = max(u, f + gradf' * d);
        
        % Check gradient norm tolerance
        if norm(gradf) < params.grad_norm_tol
            if params.verbose
                fprintf('Gradient norm is approximately 0. Found optimal solution\n');
            end
            return;
        end

        % if gradf' * d < params.grad_norm_tol
        %     if params.verbose
        %         fprintf('Gradient norm is approximately 0. Found optimal solution\n');
        %     end
        %     return;
        % end
        % Check relative duality gap tolerance
        if (f-u) < params.relative_duality_gap_tol * abs(f)
        % if (u-f) < params.relative_duality_gap_tol * abs(f)
            if params.verbose 
                fprintf(sprintf('Duality gap (%.2e) tolerance reached, found optimal solution\n', (f-u)/abs(f)));
            end
            return;
        end
        % 
        % % Check relative cost reduction tolerance
        % if abs((old_f - f) / old_f) < params.min_relative_cost_reduction_tol
        %     if params.verbose
        %         fprintf('Relative cost reduction tolerance reached, found optimal solution\n');
        %     end
        %     return;
        % end
        
        % Update solution
        if i == 1
            [~, gradf_eps,~] = problem_prec(x+1e-3*d);
            L = norm(gradf-gradf_eps) / (1e-3 * norm(d));
            % L = 1;
        end
        
        if nstep_out > 2 % if using a step size rule dependent on L
            [gamma, L, info]  = stepsize(problem_prec, x, gradf, d, L, old_f, f, i);
        else
            [gamma, info] = stepsize(problem_prec, x, gradf, d, L, old_f, f, i);
        end
        x = x + gamma * d;
        old_f = f;
        time_taken = toc(st);
        if params.verbose
           
            if isfield(info, 'iters')
                 fprintf('Iteration %d: f = %.6f, ||grad|| = %.2e, gap = %.2e, gamma = %.2e, step_iters = %d\n', ...
                    i, f, norm(gradf), (f-u)/abs(f),  gamma, info.iters);
            else
                 fprintf('Iteration %d: f = %.6f, ||grad|| = %.2e, gap = %.2e, gamma=%.2e\n', ...
                    i, f, norm(gradf), (f-u)/abs(f), gamma);
            end
        end
    end
    
    if params.verbose
        fprintf('Reached maximum number of iterations, returning best solution\n');
    end
end

function gamma = naive_stepsize(k)
% NAIVE_STEPSIZE Default step size function for Frank-Wolfe
    gamma = 2.0 / (k-1 + 2.0);
end

