function [gamma, info] = backtracking_line_search(problem, x, gradf, d, Lt, fx1, fx, i, varargin)
% BACKTRACKING_LINE_SEARCH Perform backtracking line search.
%
%   gamma = backtracking_line_search(f, gradf, x, p)
%   f      - function handle, f(x)
%   gradf  - function handle, gradf(x)
%   x      - current point (vector)
%   gradf  - current gradient (vector)
%   s      - direction 
%   i      - iterate
% Optional name-value pairs:
%   'alpha0'   - initial step size (default: 1)
%   'rho'      - step shrinkage factor (0<rho<1, default: 0.5)
%   'c'        - Armijo parameter (0<c<1, default: 1e-4)
%   'maxIter'  - max shrinkage iterations (default: 50)

    % Defaults
    gamma  = 1;
    rho    = 0.5;
    c      = 1e-3;
    maxIter = 10;

    % Parse name-value args
    for k = 1:2:numel(varargin)
        switch lower(varargin{k})
            case 'alpha0'
                gamma = varargin{k+1};
            case 'rho'
                rho = varargin{k+1};
            case 'c'
                c = varargin{k+1};
            case 'maxiter'
                maxIter = varargin{k+1};
        end
    end

    [fx, ~] = problem(x);
    
    % Armijo condition: f(x + alpha p) >= f(x) + c*alpha*g'*p
    iter = 0;
    info = struct('iters', 0);
    while problem(x + gamma * d) >= fx + c * gamma * (gradf' * d)
        gamma = rho * gamma;
        iter = iter + 1;
        info.iters = iter;
        if iter >= maxIter
            warning('Backtracking line search: maximum iterations reached.');
            break;
        end
    end
end