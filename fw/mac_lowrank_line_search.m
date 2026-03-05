function gamma = mac_lowrank_line_search(A, edges, d_vec, gamma_max, q0, opts)
% MAC_LOWRANK_LINE_SEARCH  fast 1D line search for lambda2(A + gamma B)
% using low-rank Rayleigh-Ritz with B = V*S*V'.
%
% Inputs
%   A         : n x n symmetric Laplacian (sparse)
%   edges     : r x 2 array, rows are [i_k, j_k] (indices of changed edges)
%   d_vec     : r x 1 direction weights (the entries d_k)
%   gamma_max : scalar, upper bound for gamma (e.g. 1)
%   q0        : (optional) warm-start approximate Fiedler vector at gamma=0 (n x 1)
%   opts      : optional struct with fields
%       .tol       - tolerance for gamma (default 1e-6)
%       .maxNewton - max Newton iters (default 10)
%       .enrichA   - boolean whether to include A*V in subspace (default true)
%       .useFallbackFull = true/false (call full eigs fallback) (default true)
%
% Output
%   gamma : estimated minimizer in [0,gamma_max]
%
% The method projects A+gamma*B to a small subspace U and does exact small-eig solves.

    if nargin < 6, opts = struct(); end
    tol = getfieldwithdef(opts,'tol',1e-6);
    maxNewton = getfieldwithdef(opts,'maxNewton',10);
    enrichA = getfieldwithdef(opts,'enrichA', true);
    useFallbackFull = getfieldwithdef(opts,'useFallbackFull', true);

    % Build V and S such that B = V * S * V'
    % For each changed edge (i,j), corresponding column v = e_i - e_j (sparse)
    r = size(edges,1);
    n = size(A,1);
    cols = cell(r,1);
    V = sparse(n, r);
    for k = 1:r
        i = edges(k,1);
        j = edges(k,2);
        vk = sparse(n,1);
        vk(i) = 1;
        vk(j) = vk(j) - 1;
        V(:,k) = vk;
    end
    S = spdiags(d_vec(:), 0, r, r);

    % Build small subspace U: include warm-start q0 and columns of V (and optionally A*V)
    if nargin < 5 || isempty(q0)
        q0 = [];
    end
    Ucols = [];
    if ~isempty(q0)
        Ucols = [Ucols, q0(:)];
    end
    % append V columns (but orth will handle linear dependency)
    Ucols = [Ucols, V];
    if enrichA
        % include A*V to enrich the subspace (helps if A interacts strongly)
        AV = A * V;
        Ucols = [Ucols, AV];
    end

    % Orthonormalize to get U
    U = orth(full(Ucols));  % small #cols -> OK to make full temporarily
    mU = size(U,2);
    if mU == 0
        % fallback to full search
        if useFallbackFull
            gamma = mac_exact_line_search_from_AB(A, V, S, gamma_max, opts);
            return
        else
            error('mac_lowrank_line_search: empty subspace and no fallback');
        end
    end

    % Precompute UA = U' * A * U  and W = U' * V
    UA = U' * (A * U);      % small mU x mU
    W = U' * V;             % mU x r
    % small B projection is B_small = W * S * W'  (mU x mU)

    % helper: evaluate phi(gamma) and derivative using small problem
    function [phi, dphi, ysmall] = eval_small(gamma)
        T = UA + gamma * (W * (S * (W')));   % mU x mU
        % compute eigenpairs of small symmetric T
        [Y, D] = eig((T + T')/2); % small dense; stable
        vals = diag(D);
        [vals_sorted, perm] = sort(vals, 'ascend');
        % pick second smallest (if one is exactly zero for Laplacian)
        idx = min(2, numel(vals_sorted));
        val2 = vals_sorted(idx);
        eigvec_small = Y(:, perm(idx));
        % lift to full space
        qfull = U * eigvec_small;
        % derivative phi' = q' * B * q = (U*y)' * V * S * V' * (U*y) = y' * (W*S*W') * y
        % compute y'*(W*S*W')*y cheaply
        Msmall = (W * (S * (W'))); % mU x mU (cached below maybe)
        dphi = real(eigvec_small' * (Msmall * eigvec_small));
        phi = real(val2);
        ysmall = eigvec_small;
    end

    % Precompute Msmall constant part to speed repeated calls
    Msmall_const = (W * (S * (W')));

    % Evaluate endpoints and try to use Newton on dphi=0 where derivative changes sign
    [phi0, dphi0, y0] = eval_small(0);
    [phi1, dphi1, y1] = eval_small(gamma_max);

    % Quick checks: if derivative near zero at endpoint -> choose endpoint
    if abs(dphi0) <= 1e-12
        gamma = 0; return
    end
    if abs(dphi1) <= 1e-12
        gamma = gamma_max; return
    end

    % If derivative doesn't change sign, the minimizer may be at an endpoint or internal with no sign change
    doNewton = (sign(dphi0) ~= sign(dphi1));

    if doNewton
        % initial guess via secant-ish interpolation
        gamma_k = max(0, min(gamma_max, (phi0 - phi1) / (dphi0 - dphi1 + eps)));
        if ~isfinite(gamma_k) || gamma_k <= 0 || gamma_k >= gamma_max
            gamma_k = min(max(1e-3 * gamma_max, 0.1*gamma_max), 0.5*gamma_max);
        end

        for it = 1:maxNewton
            [phi_k, dphi_k, yk] = eval_small(gamma_k);
            % approximate second derivative via finite difference (small step)
            epsg = max(1e-8, 1e-3 * max(1, abs(gamma_k)));
            [~, dphi_plus, ~] = eval_small(min(gamma_max, gamma_k + epsg));
            d2 = (dphi_plus - dphi_k) / epsg;

            if abs(dphi_k) < tol
                gamma = gamma_k; return
            end

            % Newton step with safeguards
            if abs(d2) > 1e-12
                gamma_new = gamma_k - dphi_k / d2;
            else
                % fallback to secant-like step
                % use reference derivative at 0 as anchor
                gamma_new = gamma_k - dphi_k * (gamma_k) / (dphi0 - dphi_k + eps);
            end

            % project into interval and small change
            gamma_new = min(max(gamma_new, 0), gamma_max);
            if abs(gamma_new - gamma_k) < tol * max(1, abs(gamma_k))
                gamma = gamma_new; return
            end
            gamma_k = gamma_new;
        end
        % if Newton didn't converge, fall through to fminbnd on the small problem
    end

    % Final robust fallback: do a 1D minimization of phi(gamma) using the small projected T
    phi_fun = @(g) eval_small_proj_phi(g, UA, Msmall_const); % returns scalar phi
    options = optimset('TolX', tol, 'Display', 'off');
    gamma = fminbnd(phi_fun, 0, gamma_max, options);

    % If the Rayleigh-Ritz subspace appears insufficient (optionally detect mismatch)
    % one may fallback to full eigs evaluation; user-controlled by opts.useFallbackFull
    if useFallbackFull
        % Conservative check: compare small-projected phi at result with full eigs eval at gamma
        [phi_small, ~, ~] = eval_small(gamma);
        % compute full phi via eigs (2 smallest)
        try
            Mfull = A + gamma * (V * (S * V'));
            [Vfull,Dfull] = eigs(Mfull, 2, 'smallestabs', struct('tol',1e-6,'maxit',200));
            vals = sort(real(diag(Dfull)));
            if numel(vals) >= 2
                phi_full = vals(2);
            else
                phi_full = vals(1);
            end
            % if big disagreement, redo fminbnd with the full-eval objective
            if abs(phi_full - phi_small) > 1e-6 * max(1, abs(phi_full))
                % do robust full-eig minimization (more expensive)
                gamma = mac_exact_line_search_from_AB(A, V, S, gamma_max, opts);
            end
        catch
            % eigs failed: keep small-subspace answer
        end
    end
end

%% helper: small-projected phi scalar for fminbnd
function phi = eval_small_proj_phi(g, UA, Msmall_const)
    T = UA + g * Msmall_const;
    T = (T + T')/2;
    vals = eig(T);           % small dense
    vals = sort(real(vals));
    if numel(vals) >= 2
        phi = vals(2);
    else
        phi = vals(1);
    end
end

%% fallback: exact numeric line search using full eig solves (slower)
function gamma = mac_exact_line_search_from_AB(A, V, S, gamma_max, opts)
    if nargin < 5, opts = struct(); end
    tol = getfieldwithdef(opts,'tol',1e-6);
    eigs_opts = struct('tol',1e-6,'maxit',500);
    % objective using full eigen solve (two smallest)
    function val = lambda2_full(g)
        M = A + g * (V * (S * V'));
        try
            [~, D] = eigs(M, 2, 'smallestabs', eigs_opts);
            vals = sort(real(diag(D)));
            if numel(vals) >= 2
                val = vals(2);
            else
                val = vals(1);
            end
        catch
            Dfull = eig(full(M));
            Dfull = sort(real(Dfull));
            if numel(Dfull) >= 2, val = Dfull(2); else val = Dfull(1); end
        end
    end
    phi_fun = @(g) lambda2_full(g);
    options = optimset('TolX', tol, 'Display', 'off');
    gamma = fminbnd(phi_fun, 0, gamma_max, options);
end

function v = getfieldwithdef(s, name, def)
    if isfield(s, name) && ~isempty(s.(name)), v = s.(name); else, v = def; end
end
