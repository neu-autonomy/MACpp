function [X, meta] = pcg_solver(A, B, Msolve, tol, maxit, X0, proj)
%PCG_SOLVER  Block preconditioned conjugate gradients for SPD systems.
%
%   Solve A * X = B for multiple right-hand sides using a block PCG method.
%
%   INPUTS
%   A       : either (i) numeric SPD matrix, or (ii) function handle v->A*v.
%   B       : right-hand side vector (n x 1) or matrix (n x m).
%   Msolve  : preconditioner APPLY function handle Z = Msolve(R) ≈ M^{-1} R.
%   tol     : relative tolerance on the residual ||r||_1 / ||b||_1  (default 1e-6)
%   maxit   : maximum iterations (default: 2*size(B,1) or 1000, whichever smaller)
%   X0      : optional initial guess, same size as B (default zeros)
%   proj    : OPTIONAL projector handle v -> Pv used to keep iterates in a subspace.
%
%   OUTPUTS
%   X       : solution(s), same size as B
%   meta    : struct with diagnostics per RHS:
%               .flag   : 0=converged, 1=maxit, -1=breakdown
%               .iter   : iteration count
%               .relres : final relative residual ||r||_1/||b||_1
%               .rr_hist: residual history (cell array, 1 per RHS)
%
%   MATHEMATICAL NOTES
%   This implements a block version of the PCG algorithm. Iterations are
%   performed on the entire block of vectors X, which is much more efficient
%   in MATLAB than iterating over columns. The algorithm stops when all
%   systems have converged, or the maximum number of iterations is reached.
%   Systems that converge early are "masked" and no longer participate in
%   the computation.
%
%   (c) 2025

    % --- Defaults and Setup ---
    if nargin < 4 || isempty(tol),   tol   = 1e-6; end
    if nargin < 5 || isempty(maxit), maxit = min(1000, 2*size(B,1)); end
    if nargin < 6 || isempty(X0),    X0    = []; end
    if nargin < 7,                   proj  = []; end

    if isa(A,'function_handle'), Aop = A; else, Aop = @(x) A*x; end
    if isempty(proj), Pop = @(x) x; else, Pop = proj; end

    if isempty(Msolve)
        Mapply = @(r) r;  % no preconditioning
    elseif isa(Msolve,'function_handle')
        Mapply = Msolve;
    else
        L = Msolve;
        Mapply = @(r) L'\(L\r);
    end

    [n, m] = size(B);
    if isempty(X0)
        X = zeros(n, m, 'like', full(B));
    else
        X = X0;
    end

    meta.flag   = zeros(1, m);
    meta.iter   = zeros(1, m);
    meta.relres = zeros(1, m);

    res_hist = zeros(maxit + 1, m);

    % --- Block PCG Initialization ---
    if any(X(:) ~= 0)
        R = B - Pop(Aop(X));
    else
        R = Pop(B);
    end

    B_norm1 = sum(abs(B), 1);
    B_norm1(B_norm1 == 0) = 1; % Avoid division by zero for trivial RHS

    initial_res_norm = sum(abs(R), 1) ./ B_norm1;
    res_hist(1, :) = initial_res_norm;

    converged = (sum(abs(B),1) == 0) | (initial_res_norm <= tol);
    meta.relres(converged) = initial_res_norm(converged);
    meta.iter(converged) = 0;

    if all(converged)
        for j = 1:m, meta.rr_hist{j} = res_hist(1,j); end
        return;
    end

    Z = Mapply(R);
    RZ = sum(R .* Z, 1);

    % Handle preconditioner breakdown on initialization
    breakdown = (RZ <= 0) & ~converged;
    if any(breakdown)
        meta.flag(breakdown) = -1;
        meta.relres(breakdown) = initial_res_norm(breakdown);
        converged(breakdown) = true;
    end

    P = Z;
    k = 0;

    % --- Block PCG Iteration ---
    while k < maxit && ~all(converged)
        k = k + 1;
        active = ~converged;

        AP = Pop(Aop(P(:, active)));

        PAP = sum(P(:, active) .* AP, 1);

        % Handle breakdown (loss of conjugacy)
        breakdown_k = (PAP <= 0);
        if any(breakdown_k)
            idx_active = find(active);
            idx_breakdown = idx_active(breakdown_k);
            meta.flag(idx_breakdown) = -1;
            meta.iter(idx_breakdown) = k - 1;
            meta.relres(idx_breakdown) = res_hist(k, idx_breakdown);
            converged(idx_breakdown) = true;
            active(idx_breakdown) = false;
            if ~any(active), break; end
            % Re-slice AP and PAP for current iteration
            AP = AP(:, ~breakdown_k);
            PAP = PAP(~breakdown_k);
        end

        alpha = RZ(active) ./ PAP;

        % Update solutions and residuals
        X(:, active) = X(:, active) + P(:, active) .* alpha;
        R(:, active) = R(:, active) - AP .* alpha;

        % Check for convergence
        res_norm = sum(abs(R), 1) ./ B_norm1;
        res_hist(k + 1, :) = res_norm;

        newly_converged_mask = (res_norm <= tol) & ~converged;
        if any(newly_converged_mask)
            meta.flag(newly_converged_mask) = 0;
            meta.iter(newly_converged_mask) = k;
            meta.relres(newly_converged_mask) = res_norm(newly_converged_mask);
            converged(newly_converged_mask) = true;
        end

        if all(converged), break; end
        active = ~converged;

        % Update for next iteration
        Z_new = Mapply(R);
        RZ_new = sum(R .* Z_new, 1);

        % Handle preconditioner breakdown
        breakdown_k = (RZ_new(active) <= 0);
        if any(breakdown_k)
            idx_active = find(active);
            idx_breakdown = idx_active(breakdown_k);
            meta.flag(idx_breakdown) = -1;
            meta.iter(idx_breakdown) = k;
            meta.relres(idx_breakdown) = res_hist(k+1, idx_breakdown);
            converged(idx_breakdown) = true;
            active(idx_breakdown) = false;
            if ~any(active), break; end
        end

        beta = RZ_new(active) ./ RZ(active);

        P(:, active) = Z_new(:, active) + P(:, active) .* beta;

        RZ = RZ_new;
    end

    % --- Finalize metadata ---
    not_converged_at_end = ~converged;
    if any(not_converged_at_end)
        meta.flag(not_converged_at_end) = 1; % maxit
        meta.iter(not_converged_at_end) = k;
        meta.relres(not_converged_at_end) = res_hist(k + 1, not_converged_at_end);
    end

    for j = 1:m
        meta.rr_hist{j} = res_hist(1:meta.iter(j) + 1, j);
    end
end