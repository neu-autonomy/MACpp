function [gamma, Lt, info] = fw_bt_step(problem, x, gradf, d, Lt_prev, f_tm1, f_t, k, opts)
% Backtracking step-size for Frank–Wolfe variants (Algorithm 2 of 1806.05123v5).
%
% Inputs
%   f         : function handle, f(x) returns scalar objective
%   x         : current point x_t (column vector or matrix shaped like your variable)
%   g         : FW directional decrease g_t = < -∇f(x_t), d_t >  (must be >= 0)
%   d         : search direction d_t (s-x in FW, s-x || x-v in AFW, s-v in
%                                                                       PFW)
%   Lt_prev   : previous Lipschitz estimate L_{t-1} (>0)
%   gamma_max : maximum admissible step (e.g., 1 for FW, alpha_vt,t for Pairwise/Away)
%   f_tm1     : objective at previous iterate f(x_{t-1})  (pass [] if unknown)
%   f_t       : objective at current iterate  f(x_t)       (pass [] to compute here)
%   k         : current iterate
%   opts      : struct with fields:
%                 .eta  (default 0.9)   lower bound factor in [η L_{t-1}, L_{t-1}]
%                 .tau  (default 2.0)   multiplicative increase when condition fails
%
% Outputs
%   gamma : accepted step-size γ_t
%   Lt    : updated Lipschitz estimate L_t
%   info  : struct with diagnostics (M_init, n_backtracks, f_new, norm_d2)

    if nargin < 9 || isempty(opts), opts = struct(); end
    eta = getfieldwithdef(opts, 'eta', 0.9);
    tau = getfieldwithdef(opts, 'tau', 2.0);
    gamma_max = getfieldwithdef(opts, 'gamma_max', 1.0);

    % Ensure current f(x_t)
    if isempty(f_t), f_t = problem(x); end
    
    % get directional decrease g_t = < -∇f(x_t), d_t >  (must be >= 0)
    g = -gradf' * d;

    % Precompute norms and guard rails
    nd2 = sum(d(:).^2);                    % ||d_t||^2
    if nd2 <= 0 || g <= 0
        % No descent possible; take zero step and keep Lt unchanged
        gamma = 0; Lt = max(Lt_prev, eps); 
        info = struct('M_init', Lt_prev/eta, 'n_backtracks', 0, ...
                      'f_new', f_t, 'norm_d2', nd2);
        return
    end

    % --- M initializer (Eq. (6) with clipping), fallback if unavailable ---
    lowerB = max(eta * Lt_prev, eps);
    upperB = max(Lt_prev, lowerB);
    
    if (~isempty(f_tm1) && ~isinf(f_tm1)) && f_tm1 > f_t
        M_suggest = (g^2) / (2 * (f_tm1 - f_t) * nd2);
        M = min(max(M_suggest, lowerB), upperB);
    else
        M = lowerB;
    end

    M_init = M;

    % --- Backtracking loop: sufficient decrease w.r.t quadratic surrogate ---
    n_bt = 0;
    t = 0;
    while true
        gamma_try = min(g / (M * nd2), gamma_max);   % γ = min{ g/(M||d||^2), γ_max }

        x_new = x + gamma_try * d;
        [f_new,~] = problem(x_new);

        % Q_t(γ, M) = f_t - γ g + (M/2) γ^2 ||d||^2
        Qt = f_t - gamma_try * g + 0.5 * M * (gamma_try^2) * nd2;

        if f_new <= Qt || t > 10;
            % Accept
            gamma = gamma_try;
            Lt    = M;
            break
        else
            % Increase curvature estimate and retry
            M = tau * M;
            n_bt = n_bt + 1;
        end
        t = t+ 1;
    end

    info = struct('M_init', M_init, 'iters', n_bt, ...
                  'f_new', f_new, 'norm_d2', nd2);
end

function v = getfieldwithdef(s, name, def)
    if isfield(s, name) && ~isempty(s.(name)), v = s.(name); else, v = def; end
end
