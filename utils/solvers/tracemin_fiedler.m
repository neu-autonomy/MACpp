function [sigma, X, logger] = tracemin_fiedler(L, X, normalized, method, opts)
%TRACEMIN_FIEDLER  TraceMIN-Fiedler with pluggable linear solvers.

%
%   Computes the Fiedler vector (and optionally other low-frequency
%   eigenpairs) of a graph Laplacian L using the TraceMIN-Fiedler method.
%   This implementation uses an augmented subspace with guard vectors to
%   improve convergence speed for the Fiedler vector.
%
%   INPUTS
%     L          : sparse Laplacian (n-by-n), connected, symmetric, SDD.
%     X          : n-by-k initial guess for the eigenpairs (dense OK). If empty or
%                  a single vector, it's assumed you want the Fiedler vector.
%     normalized : logical. If true, form normalized Laplacian L_norm = D^{-1/2} L D^{-1/2}
%                  and use e = sqrt(diag(L)) / ||sqrt(diag(L))|| as the nullspace vector.
%                  If false, use the standard projector to 1^⊥.
%     method     : 'tracemin_pcg' (default), 'tracemin_lu', or 'chol_solver'
%     opts       : (optional) struct for solver configs. Fields:
%                    .pcg  : struct passed to pcg backend:
%                            .Msolve (function handle)  z = M^{-1} r   (default Jacobi)
%                            .maxit (int)               PCG cap         (default 200)
%                    .max_outer : maximum TraceMIN iterations (default 200)
%                    .verbose   : 0/1 (default 0)
%                    .tol       : relative residual tolerance on smallest Ritz pair
%                    .num_guard_vecs : number of extra vectors to use in the subspace
%                                      to guard against slow convergence. Default: 3.
%   OUTPUTS
%     sigma : k-by-1 vector of the smallest Ritz values (ascending)
%     X     : n-by-k matrix of the corresponding Ritz vectors (orthonormal)
%
%   NOTES (math):
%     - This is a subspace iteration. Given a subspace X (n-by-k), we perform
%       a Rayleigh-Ritz step: H = X'*(L*X), solve H*Y = Y*S, update X <- X*Y.
%     - Convergence is checked on the smallest Ritz pair (the Fiedler pair).
%     - The "block matrix" for guard vectors is implicitly handled by expanding
%       the subspace X. The algorithm naturally separates the desired
%       eigenvector from others during the Rayleigh-Ritz steps.
%     - The inverse step W = L\X is applied to the entire subspace.
%     - The nullspace of L is projected out after each step.
%
%   PERFORMANCE:
%     - Uses sparse matvecs (W = L*X) and small dense eigendecompositions (k-by-k).
%     - The inverse step is delegated to your chosen linear solver. Default is
%       left-preconditioned PCG with Jacobi M^{-1}.
%
%   (c) 2025

    if nargin < 4 || isempty(method), method = "tracemin_pcg"; end
    if nargin < 5, opts = struct(); end
    if ~isfield(opts, 'max_outer'), opts.max_outer = 200; end
    if ~isfield(opts, 'verbose'),   opts.verbose   = 0;   end
    if ~isfield(opts, 'tol'),       opts.tol       = 1e-6;   end
    if ~isfield(opts, 'num_guard_vecs'), opts.num_guard_vecs = 3; end

    % --- Setup subspace size with guard vectors ---
    % We are looking for the Fiedler vector (1 vector), but we augment the
    % search subspace with guard vectors to improve convergence. The "block"
    % of vectors is handled implicitly by the subspace iteration.
    if isempty(X)
        num_primary_vecs = 1;
    else
        num_primary_vecs = size(X,2);
    end
    num_total_vecs = num_primary_vecs + opts.num_guard_vecs;

    if isempty(X)
        X = randn(size(L, 1), num_total_vecs); % random initial vectors
    elseif size(X, 2) < num_total_vecs
        % Augment user-provided initial guess with random guard vectors.
        num_to_add = num_total_vecs - size(X, 2);
        X = [X, randn(size(L, 1), num_to_add)];
    end

    logger = struct();
    % Ensure sparse + symmetric (we assume user passes symmetric L)
    tStart = tic;
    L = sparse(L);
    n = size(L,1);
    k = size(X,2);

    % --- Build normalized Laplacian, if requested, and set the null vector e ---
    if normalized
        % e = sqrt(degree) from the *unnormalized* Laplacian's diagonal.
        deg = full(diag(L));                 % degrees (nonnegative)
        e   = sqrt(deg);
        % D^{-1/2} * L * D^{-1/2}  (avoid forming dense)
        id = (e > 0);                        % guard against isolated nodes (shouldn't occur)
        invsqrtD = zeros(n,1);
        invsqrtD(id) = 1 ./ e(id);
        Dinvs = spdiags(invsqrtD, 0, n, n);
        L = Dinvs * L * Dinvs;               % normalized Laplacian
        % normalized nullspace vector
        e = e / norm(e,2);
        proj = @(V) V - e * (e.' * V);       % project columns onto e^⊥
    else
        % Standard (unnormalized) Laplacian: nullspace span{1}
        one = ones(n,1) / sqrt(n);
        proj = @(V) V - one * (one.' * V);   % project columns onto 1^⊥
    end

    % --- Linear solver backends ------------------------------------------------
    % We expose a unified MULTISOLVE(X) that returns W ≈ L\X for multiple RHS.
    switch lower(method)
        case 'tracemin_pcg'
            pcgcfg = struct('maxit', 200, 'Msolve', []);
            if isfield(opts,'pcg') && isstruct(opts.pcg)
                pcgcfg = mergestruct(pcgcfg, opts.pcg);
            end
            % Default preconditioner: Jacobi (M^{-1} r = r ./ diag(L))
            if isempty(pcgcfg.Msolve)
                D = full(diag(L));
                % Guard zero diagonals (shouldn't happen on Laplacians of connected graphs)
                D(D<=0) = mean(D(D>0));
                pcgcfg.Msolve = @(r) r ./ D;
            end
            % pcg operator and projector for singular case:
            Aop  = @(v) L*v;
            Pop  = proj;
            MULTISOLVE = @(RHS, varargin) multisolve_pcg(Aop, RHS, pcgcfg, Pop, opts.tol, varargin);

        case 'tracemin_lu'
            % Build an anchored LU: remove one row/col, solve on reduced system,
            % then insert zero at the anchored index (equivalent to diag(inf) trick).
            anchor = pick_anchor(L);
            [Lbar, keep] = anchor_reduce(L, anchor);
            % Sparse LU (or Cholesky if you trust SPD; LU is safer against fill-in patterns)
            [Ll, Uu, Pp, Qq, Rr] = lu(Lbar, 'vector');
            MULTISOLVE = @(RHS,varargin) multisolve_lu(Ll, Uu, Pp, Qq, Rr, RHS, keep, n);

        case 'matlab_pcg'
            % [P,R,C] = equilibrate(L);
            % A = R*P*L*C;
            cho = ichol(L,struct('michol','on'));
            MULTISOLVE = @(RHS, varargin) pcg(L, RHS,1e-6,200, cho, cho');

        case {'chol_solver', 'tracemin_chol'}
            % Direct solve via sparse Cholesky. To avoid re-computing the
            % factorization in every iteration, we compute it once upfront
            % and pass the state to the solver in the loop.
            [~, meta] = chol_solver(L, zeros(n,0), []); % Get factorization state
            chol_state = meta.state;
            MULTISOLVE = @(RHS,varargin) chol_solver(L, RHS, chol_state);


        otherwise
            error('Unknown linear system solver method: %s', method);
    end

    % --- Initialization --------------------------------------------------------
    % Row-sum (∞-norm) used to scale the residual test: ||·||_1 / ||L||_∞
    Lnorm = norm(L, inf);   % = max_i sum_j |L_ij|
    % Make X orthogonal to nullspace to avoid the trivial eigenvector.
    X = proj(X);
    times = [];
    res = 1.0; % Initial residual for adaptive PCG tolerance

    % --- TraceMIN iteration ----------------------------------------------------
    for it = 1:opts.max_outer
        tIterStart = tic;
        % 1) Orthonormalize X (thin QR).
        [X, ~] = qr(X, 0);

        % 2) Form Rayleigh matrix H = X' * (L*X)
        W = L * X;                   % sparse matvec(s)
        H = X' * W;                  % small k-by-k dense

        % 3) Solve eigenproblem for H (symmetric). Numerical symmetrization helps.
        H = (H + H')/2;
        [Y, S] = eig(H, 'vector');   % S is a vector of eigenvalues (ascending not guaranteed)
        [sigma, idx] = sort(S, 'ascend');
        Y = Y(:, idx);

        % 4) Ritz vectors
        X = X * Y;

        % 5) Convergence check on the smallest Ritz pair.
        %    Use the identity: L * (X * e1) == (W * Y(:,1)), so we don't recompute L*(X*e1).
        r = (W * Y(:,1)) - sigma(1) * X(:,1);
        res = norm(r, 1) / Lnorm;    % mirror Python's dasum relative scaling
        if opts.verbose
            fprintf('TraceMIN it %3d: sigma(1)=%.6e, relres=%.3e\n', it, sigma(1), res);
        end
        if res < opts.tol
            tIterStop = toc(tIterStart);
            times = [times, tIterStop];
            break
        end

        % 6) Inverse step:
        %    Compute W = L \ X  (approximately, via chosen solver).
        W = MULTISOLVE(X, res);

        %    Then set X = W / (X' * W)  (equivalently: X = W * inv(X'W)),
        %    which preserves column space and re-normalizes the subspace.
        Rsmall = X' * W;             % k-by-k
        % Use a solve instead of explicit inverse for stability:
        % X <- W / Rsmall  ==  X <- W * (Rsmall^{-1})
        X = W / Rsmall;

        % 7) Re-project off the nullspace to eliminate any drift introduced by solves.
        X = proj(X);
        tIterStop = toc(tIterStart);
        times = [times, tIterStop];
    end

    % Final safety (orthonormalize once more)
    [X, ~] = qr(X, 0);

    tTotal = toc(tStart);
    logger.total = tTotal;
    logger.times = times;
    logger.iters = it;
    logger.residual = res;
end

% ---------- helpers ----------

function S = mergestruct(S, T)
    f = fieldnames(T);
    for i = 1:numel(f)
        S.(f{i}) = T.(f{i});
    end
end

function anchor = pick_anchor(L)
    % Pick a good anchor index (e.g., maximum diagonal/degree = most connected node).
    [~, anchor] = max(full(diag(L)));
end

function [Lbar, keep] = anchor_reduce(L, anchor)
    n = size(L,1);
    keep = true(n,1); keep(anchor) = false;
    Lbar = L(keep, keep);    % SPD reduced Laplacian
end

function W = multisolve_lu(Ll, Uu, Pp, Qq, Rr, X, keep, n)
    % Solve (reduced) system and lift back with zero at the anchored index.
    % Reduced: (P * (R\Lbar) * Q) ~ LU   =>  Lbar \ RHS = Q * (U \ (L \ (P * (R \ RHS))))
    Xr = X(keep, :);
    % Apply row scaling Rr (if present)
    Xr = Rr \ Xr;
    Y  = Ll \ Xr(Pp, :);
    Z  = Uu \ Y;
    Z  = Z(Qq, :);
    % Undo row scaling: (already accounted above)
    Wr = Z;
    W  = zeros(n, size(X,2), class(X));
    W(keep, :) = Wr;
    % anchored index remains 0
end

function W = multisolve_pcg(Aop, X, pcgcfg, proj, tol, varargin)
    % Multiple RHS PCG solves with fixed tolerance.
    % This function passes the entire block of vectors (RHS) to pcg_solver,
    % which then iterates over the columns. A true block-PCG would be faster
    % but is more complex to implement.

    % Project the entire block of vectors to be in the correct subspace.
    res = varargin{1}{1};
    X_proj = proj(X);

    % Use the provided pcg_solver for the entire block of right-hand sides.
    [W, meta] = pcg_solver(Aop, X_proj, pcgcfg.Msolve, max(1e-3, tol), pcgcfg.maxit, [], proj);
    pcg_tol = max(tol, min(0.1, res));

    % Fallback for any columns that failed to converge adequately.
    failed_cols = find(meta.flag ~= 0 & meta.relres > 10*tol);
    if ~isempty(failed_cols)
        X_failed = X_proj(:, failed_cols);
        [W_fallback, ~] = pcg_solver(Aop, X_failed, pcgcfg.Msolve, pcg_tol, max(50, pcgcfg.maxit), [], proj);
        W(:, failed_cols) = W_fallback;

    end
end
