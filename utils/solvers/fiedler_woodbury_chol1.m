function [x_f, lambda_f, cache_out, chol_struct] = fiedler_woodbury_chol1(L_ref, B, pvec, deltaW_diag, changed_idx, x_prev, cache_in, chol_struct, opts)
% Woodbury + direct sparse Cholesky solves version for shift-invert inside eigs.
%
% Inputs:
%  L_ref       : reference Laplacian (n x n) sparse
%  B           : incidence matrix (n x m)
%  deltaW_diag : edge weight changes relative to reference (m x 1)
%  changed_idx : indices of changed edges
%  x_prev      : warm start Fiedler vector
%  cache_in    : struct with cached Aref^{-1} * B columns
%  chol_struct : struct with factorization for Aref
%  opts        : options struct
%
% Outputs:
%  x_f         : Fiedler vector
%  lambda_f    : eigenvalue
%  cache_out   : updated cache
%  chol_struct : updated Cholesky struct

n = size(L_ref,1);
m = size(B,2);
if nargin < 9, opts = struct(); end
if ~isfield(opts, 'sigma'), opts.sigma = 1e-8; end
if ~isfield(opts, 'k'),   opts.k   = 2;   end
if ~isfield(opts, 'pdim'), opts.pdim= max(2*opts.k+10,20); end
if ~isfield(opts, 'tol_eigs'), opts.tol_eigs = 1e-8; end
if ~isfield(opts, 'maxit_eigs'), opts.maxit_eigs = 300; end

sigma = opts.sigma; k = opts.k; pdim = opts.pdim;
tol_eigs = opts.tol_eigs; maxit_eigs = opts.maxit_eigs;

% === 1. Reference factorization
Aref = L_ref - sigma * speye(n);
if isempty(chol_struct)  || (isfield(chol_struct,'sigma') && chol_struct.sigma ~= sigma)
    try
        R = chol(Aref(pvec,pvec), 'upper');
    catch
        % tiny regularization fallback
        epsreg = 1e-6 * speye(n);
        R = chol(Aref(pvec,pvec) + epsreg(pvec,pvec), 'upper');
    end
    chol_struct.R = R;
    chol_struct.sigma = sigma;
else
    R = chol_struct.R;
end

% solver using Cholesky
solve_Aref = @(b) solve_with_chol(R, pvec, b);

% === 2. Cache management
if nargin < 7 || isempty(cache_in)
    cache_out.M_cached = cell(1,m);
else
    cache_out = cache_in;
    if ~isfield(cache_out,'M_cached') || isempty(cache_out.M_cached)
        cache_out.M_cached = cell(1,m);
    end
end

% projection to orthogonal complement of 1
e = ones(n,1);
proj1 = @(v) v - (sum(v)/n) * e;

% === 3. Build operator
I = changed_idx(:).';
K = numel(I);

if K == 0
    apply_shiftinv = @(v) proj1( solve_Aref( proj1(v) ) );
else
    U = B(:, I);               % n x K
    deltaW_I = deltaW_diag(I); % K x 1
    % compute Aref^{-1} * U
    AinvU = zeros(n, K);

    for t = 1:K
        col_idx = I(t);
        if ~isempty(cache_out.M_cached{col_idx})
            AinvU(:,t) = cache_out.M_cached{col_idx};
        else
            rhs = U(:,t);
            vcol = solve_Aref(rhs);
            AinvU(:,t) = vcol;
            cache_out.M_cached{col_idx} = vcol;
        end
    end

    % small system S
    tiny = 1e-14;
    deltaW_I_safe = deltaW_I;
    deltaW_I_safe(abs(deltaW_I_safe) < tiny) = tiny;
    S = diag(1 ./ deltaW_I_safe) + (U' * AinvU);

    % factorize S
    use_chol_small = false; Rs_fac = []; Ls=[]; Us=[]; Ps=[];
    if issymmetric(S)
        [Rs, pchol_s] = chol(S, 'upper');
        if pchol_s == 0
            use_chol_small = true; Rs_fac = Rs;
        end
    end
    if ~use_chol_small
        [Ls, Us, Ps] = lu(S);
    end

    % Woodbury-based operator
    apply_shiftinv = @(v) woodbury_action_local(v, proj1, solve_Aref, AinvU, U, use_chol_small, Rs_fac, Ls, Us, Ps);
end

% === 4. Eigs call
if isempty(x_prev)
    v0 = proj1(randn(n,1));
else
    v0 = proj1(x_prev);
end
v0 = v0 / norm(v0);

eigs_opts.isreal = true; eigs_opts.issym = true;
eigs_opts.tol = tol_eigs; eigs_opts.maxit = maxit_eigs;
eigs_opts.p = pdim; eigs_opts.v0 = v0;
X0 = rand(n,k);
X0(:,1) = ones(n,1);

[V, Dinv] = eigs(@(v) apply_shiftinv(v), n, k, 'largestabs', eigs_opts);

% === 5. Postprocess: convert to eigenvalues of L
mu_candidates = 1 ./ diag(Dinv) + sigma;
[mu_sorted, idx] = sort(mu_candidates, 'ascend');
V = V(:, idx);
for j=1:min(k,size(V,2))
    V(:,j) = proj1(V(:,j));
    V(:,j) = V(:,j) / norm(V(:,j));
end

epszero = 1e-10;
sel = find(mu_sorted > epszero, 1, 'first');
if isempty(sel)
    error('Graph disconnected or no positive eigenvalue found.');
end
lambda_f = mu_sorted(sel);
x_f = V(:,sel);

end % main


%% helpers
function y = woodbury_action_local(v, proj1, solve_Aref, AinvU, U, use_chol_small, Rs_fac, Ls, Us, Ps)
vproj = proj1(v);
z = solve_Aref(vproj);
alpha = U' * z;
if use_chol_small
    gamma = Rs_fac \ (Rs_fac' \ alpha);
else
    gamma = Us \ (Ls \ (Ps * alpha));
end
y = z - AinvU * gamma;
y = proj1(y);
end

function x = solve_with_chol(R, pvec, b)
% bp = b(pvec);
% yp = R' \ bp;
% xp = R \ (R' \ b(pvec));
x = zeros(length(b),1);
% x(pvec) = xp;
x(pvec) = R \ (R' \ b(pvec));

end
