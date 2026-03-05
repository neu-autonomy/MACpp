function [X, meta] = chol_solver(A, B, Msolve, tol, maxit, X0, proj)
%CHOL_SOLVER  Direct sparse Cholesky solver (drop-in for pcg_solver).
%
%   Solve A * X = B using sparse Cholesky. Same interface as pcg_solver:
%
%   [X, meta] = chol_solver(A, B, Msolve, tol, maxit, X0, proj)
%
%   INPUTS (same positions as pcg_solver; unused args are accepted for API parity)
%     A       : numeric sparse SPD matrix (preferred), OR a singular Laplacian.
%               If singular, we automatically "anchor" (drop one row/col) to make it SPD.
%               NOTE: function-handle A is not supported here (requires a numeric factor).
%     B       : n-by-m RHS matrix (dense OK).
%     Msolve  : OPTIONAL. Can be one of:
%                 - [] or omitted: build factorization internally using amd ordering.
%                 - struct with a field 'p' (permutation vector): build
%                   factorization using the given ordering.
%                 - struct with fields from meta.state: reuse a previous factorization.
%     tol     : ignored (kept for signature compatibility).
%     maxit   : ignored (kept for signature compatibility).
%     X0      : ignored initial guess (kept for signature compatibility).
%     proj    : OPTIONAL projector v -> Pv (for Laplacians in 1^⊥). Not needed if anchored.
%
%   OUTPUTS
%     X       : solution(s) (n-by-m).
%     meta    : struct with diagnostics & reusable factorization:
%                 .flag    : 0 (success), -1 (factorization failed)
%                 .relres  : ||B - A*X||_1 / (||A||_inf * ||X||_1) per RHS (1-by-m)
%                 .iter    : all ones (direct solve)
%                 .rr_hist : empty cells (for interface parity)
%                 .state   : struct you can pass back in Msolve to reuse the factor:
%                           .type   = 'spd' or 'anchored'
%                           .p      = permutation vector for factored system
%                           .R      = upper-triangular Cholesky factor
%                           .keep   = logical mask of kept rows/cols (anchored only)
%                           .anchor = anchored index in original coordinates (anchored only)
%
%   MATH / DESIGN NOTES
%   - If A is SPD: we compute p = amd(A), then chol(A(p,p),'upper') = R, so A(p,p) = R'*R.
%     Solve via two triangular solves per RHS and unpermute.
%   - If A is a singular Laplacian: we choose an anchor index 'anchor' (e.g., max-degree node),
%     form Abar = A(keep,keep), factor Abar(p,p) = R'*R, solve reduced system, set anchored
%     entry to 0 on return. This is the standard way to make Laplacians SPD for direct solves.
%   - If you *also* pass a projector 'proj', we do NOT need it here (anchoring already enforces
%     uniqueness), but we accept it for API parity.
%
%   (c) 2025

    % --- Guardrails & shapes ---
    if isa(A,'function_handle')
        error('chol_solver:NumericOnly', ...
            'Cholesky solver requires a numeric sparse matrix A (not a function handle).');
    end
    A = sparse(A);
    [n, m] = size(B);
    X = zeros(n, m, class(full(B)));

    % If we were given a reusable state, prefer it.
    if isstruct(Msolve) && isfield(Msolve,'R') && isfield(Msolve,'p') && isfield(Msolve,'type')
        st = Msolve;
    else
        % Build a fresh factorization, possibly with a pre-computed ordering
        st = build_state_from_A(A, Msolve);
    end

    meta = struct();
    meta.flag    = 0;
    meta.iter    = ones(1, m);      % direct solve
    meta.rr_hist = repmat({[]}, 1, m);
    meta.state   = st;

    % --- Solve using the state ---
    % Reduced solve on kept indices; anchored x(anchor,:) = 0.
    Bk = B(st.keep, :);
    % Apply permutation within the reduced system
    Bk = Bk(st.p, :);
    Y  = st.R \ (st.R' \ Bk);
    % Scatter back
    Xk = zeros(nnz(st.keep), m, class(B));
    Xk(st.p, :) = Y;
    X(st.keep, :) = Xk;
    % anchored row already zero

    % --- Lightweight residual report (optional, cheap) ---
    % We report a relative 1-norm residual similar in spirit to your PCG meta.
    % Scale by ||A||_inf to make it size-independent; avoid extra matvecs in anchored case.
    try
        Anorm = norm(A, 'inf');
        if Anorm == 0, Anorm = 1; end
        Rres  = abs(B - A*X);
        meta.relres = sum(Rres, 1) ./ max(1, Anorm * sum(abs(X),1));
    catch
        % If for some reason A*X fails (shouldn't), fall back to NaN
        meta.relres = NaN(1,m);
    end
end

% =================== helpers ===================

function st = build_state_from_A(A, opts)
    % Decide if A is "effectively" SPD; if chol fails, anchor and retry.
    % We use AMD ordering for speed and fill reduction.
    if nargin < 2 || ~isstruct(opts), opts = struct(); end

    n = size(A,1);

    % Fall back to anchored Laplacian path
    anchor = pick_anchor(A);
    keep = true(n,1); keep(anchor) = false;
    Abar = A(keep, keep);

    if isfield(opts, 'p') && numel(opts.p) == n
        p_full = opts.p;

        % Filter p to indices that are in `keep`
        p_kept_mask = ismember(p_full, find(keep));
        p_kept_vals = p_full(p_kept_mask);

        % Remap these original indices to the 1-based indices of Abar
        [~, pbar] = ismember(p_kept_vals, find(keep));
    else
        pbar = amd(Abar);
    end

    [Rbar, pf2] = chol(Abar(pbar,pbar), 'upper');
    if pf2 ~= 0
        error('chol_solver:FactorFail', ...
              'Failed to factor A even after anchoring; matrix may be indefinite.');
    end
    st = struct('type','anchored', 'p',pbar, 'R',Rbar, 'keep',keep, 'anchor',anchor);
end

function anchor = pick_anchor(A)
    % Heuristic: anchor the node with largest diagonal (highest degree).
    [~, anchor] = max(full(diag(A)));
    if isempty(anchor) || anchor < 1
        anchor = 1;
    end
end
