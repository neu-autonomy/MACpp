function [x_f, lambda_f, cache_out, chol_struct] = fiedler_woodbury_chol(L_ref, B, deltaW_diag, changed_idx, x_prev, cache_in, chol_struct, opts)
% Woodbury + direct Cholesky solves version for shift-invert inside eigs.
%
% Inputs:
%  L_ref       : reference combinatorial Laplacian (n x n) sparse
%  B           : n x m incidence matrix for all edges (fixed)
%  deltaW_diag : m x 1 vector of current delta weights relative to reference (nonzeros at changed indices)
%  changed_idx : indices (1..m) of edges changed this iteration (K entries)
%  x_prev      : previous fiedler vector (n x 1), optional for warm start
%  cache_in    : struct for caching columns A_ref^{-1} * B (optional), fields:
%                cache_in.M_cached: cell or sparse matrix storing computed columns
%  chol_struct : struct with factorization for A_ref (fields p,R,sigma)
%  opts        : options (sigma, k, p, tol, etc.)
%
% Outputs:
%  x_f         : Fiedler vector (unit norm, orth to 1)
%  lambda_f    : corresponding eigenvalue
%  cache_out   : updated cache (may include newly computed columns)
%  chol_struct : factorization struct (may be newly created)

n = size(L_ref,1);
m = size(B,2);
if nargin < 8, opts = struct(); end
if ~isfield(opts, 'sigma'), opts.sigma = 1e-8; end
if ~isfield(opts, 'k'),   opts.k   = 3;   end
if ~isfield(opts, 'pdim'),       opts.pdim= max(2*opts.k+10,20);   end
if ~isfield(opts, 'tol_eigs'), opts.tol_eigs = 1e-8; end
if ~isfield(opts, 'maxit_eigs'), opts.maxit_eigs = 300; end

sigma = getfield(opts,'sigma');
k = getfield(opts,'k');
pdim = getfield(opts,'pdim');
tol_eigs = getfield(opts,'tol_eigs');
maxit_eigs = getfield(opts,'maxit_eigs');

% prepare factorization for A_ref = L_ref - sigma I
Aref = L_ref - sigma * speye(n);
if isempty(chol_struct) || ~isfield(chol_struct,'p') || (isfield(chol_struct,'sigma') && chol_struct.sigma ~= sigma)
    pvec = amd(Aref);
    [rows,cols] = find(L_ref);
    try
        R = chol(Aref(pvec,pvec), 'upper');
    catch
        % small regularization if needed
        epsreg = 1e-3 * speye(n);
        R = chol(Aref(pvec,pvec) + epsreg(pvec,pvec), 'upper');
    end
    chol_struct.p = pvec;
    chol_struct.R = R;
    chol_struct.sigma = sigma;
    chol_struct.edge_list = [rows,cols];
else
    pvec = chol_struct.p; R = chol_struct.R;
end

% solve_Aref helper (uses the file-level helper below)
solve_Aref = @(b) solve_with_chol(R, pvec, b);

% prepare cache for precomputed Aref^{-1} * B columns (lazy compute)
if nargin < 6 || isempty(cache_in)
    cache_out.M_cached = cell(1,m);   % will store column vectors as computed
else
    cache_out = cache_in;
    if ~isfield(cache_out,'M_cached') || isempty(cache_out.M_cached)
        cache_out.M_cached = cell(1,m);
    end
end

% projection to 1^⊥
e = ones(n,1);
proj1 = @(v) v - (sum(v)/n) * e;

% Build apply_shiftinv: either simple solve or Woodbury-based depending on K
I = changed_idx(:).';
K = numel(I);

if K == 0
    apply_shiftinv = @(v) proj1( solve_Aref( proj1(v) ) );
else
    U = B(:, I);               % n x K
    deltaW_I = deltaW_diag(I); % K x 1
    % get AinvU from cache or compute now via direct solves
    AinvU = zeros(n, K);
    for t = 1:K
        col_idx = I(t);
        if ~isempty(cache_out.M_cached{col_idx})
            AinvU(:,t) = cache_out.M_cached{col_idx};
        else
            rhs = U(:,t);
            vcol = solve_Aref(rhs);
            AinvU(:,t) = vcol;
            cache_out.M_cached{col_idx} = vcol;  % store for later
        end
    end

    % Build S = DeltaW^{-1} + U' * AinvU (regularize tiny deltaW entries)
    tiny = 1e-14;
    deltaW_I_safe = deltaW_I;
    deltaW_I_safe(abs(deltaW_I_safe) < tiny) = tiny;
    S = diag(1 ./ deltaW_I_safe) + (U' * AinvU);

    % factorize S (try chol else LU)
    use_chol_small = false;
    Rs_fac = [];
    Ls = []; Us = []; Ps = [];
    if issymmetric(S)
        [Rs, pchol_s] = chol(S, 'upper');
        if pchol_s == 0
            use_chol_small = true;
            Rs_fac = Rs;
        end
    end
    if ~use_chol_small
        [Ls, Us, Ps] = lu(S); % fallback
    end

    % create a handle that calls a file-level subfunction (no nested definition)
    apply_shiftinv = @(v) woodbury_action_local(v, proj1, solve_Aref, AinvU, U, use_chol_small, Rs_fac, Ls, Us, Ps);
end

% warm start vector
if isempty(x_prev)
    v0 = proj1(randn(n,1));
else
    v0 = proj1(x_prev);
end
v0 = v0 / norm(v0);

eigs_opts.isreal = true; eigs_opts.issym = true;
eigs_opts.tol = tol_eigs; eigs_opts.maxit = maxit_eigs;
eigs_opts.p = pdim; eigs_opts.v0 = v0;

% run eigs with shift-invert OP
[V, Dinv] = eigs(@(v) apply_shiftinv(v), n, k, 'largestabs', eigs_opts);

mu_candidates = 1 ./ diag(Dinv) + sigma;
[mu_sorted, idx] = sort(mu_candidates, 'ascend');
V = V(:, idx);
for j=1:min(k,size(V,2))
    V(:,j) = proj1(V(:,j)); V(:,j) = V(:,j) / norm(V(:,j));
end

% pick first positive eigenvalue (skip near-zero)
epszero = 1e-10;
sel = find(mu_sorted > epszero, 1, 'first');
if isempty(sel)
    error('Graph disconnected or no positive eigenvalue found.');
end
lambda_f = mu_sorted(sel);
x_f = V(:,sel);

end  % end main function


%% -------------------------
% File-level helper: woodbury_action_local
function y = woodbury_action_local(v, proj1, solve_Aref, AinvU, U, use_chol_small, Rs_fac, Ls, Us, Ps)
% No access to parent's workspace (all inputs passed explicitly).
vproj = proj1(v);
z = solve_Aref(vproj);         % n x 1
alpha = U' * z;                % K x 1
if use_chol_small
    gamma = Rs_fac \ (Rs_fac' \ alpha);
else
    gamma = Us \ (Ls \ (Ps * alpha));
end
y = z - AinvU * gamma;
y = proj1(y);
end


%% -------------------------
% File-level helper: solve_with_chol
function x = solve_with_chol(R, pvec, b)
% Solve A x = b given A(p,p) = R' * R (R upper from chol)
n = length(b);
bp = b(pvec);
yp = R' \ bp;
xp = R \ yp;
x = zeros(n,1);
x(pvec) = xp;
end