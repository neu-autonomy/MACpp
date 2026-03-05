function [x_f, lambda_f, pvec, chol_struct] = fiedler_shift_invert_chol(L_ref, B, pvec, x_prev, opts)
% Woodbury + direct sparse Cholesky solves version for shift-invert inside eigs.
%
% Inputs:
%  L_ref       : reference Laplacian (n x n) sparse
%  B           : incidence matrix (n x m) (precomputed)
%  pvec        : approx minimum degree permutation (precomputed)
%  opts        : options struct
%
% Outputs:
%  x_f         : Fiedler vector
%  lambda_f    : eigenvalue
%  cache_out   : updated cache
%  chol_struct : updated Cholesky struct

n = size(L_ref,1);
m = size(B,2);
if nargin < 5, opts = struct(); end
if ~isfield(opts, 'sigma'), opts.sigma = 1e-8; end
if ~isfield(opts, 'k'),   opts.k   = 1;   end
if ~isfield(opts, 'pdim'), opts.pdim= max(2*opts.k,20); end
if ~isfield(opts, 'tol_eigs'), opts.tol_eigs = 1e-8; end
if ~isfield(opts, 'maxit_eigs'), opts.maxit_eigs = 300; end

sigma = opts.sigma; k = opts.k; pdim = opts.pdim;
tol_eigs = opts.tol_eigs; maxit_eigs = opts.maxit_eigs;
chol_struct = struct();


% === 1. Reference factorization
Aref = L_ref - sigma * speye(n);

Aref = Aref(1:end-1, 1:end-1);
if isempty(pvec)
    pvec = amd(Aref);
end

try
    R = chol(Aref(pvec,pvec), 'upper');
catch
    epsreg = 1e-6 * speye(n-1);
    R = chol(Aref(pvec,pvec) + epsreg(pvec,pvec), 'upper');
end

% n = n -1;

% try
%     R = chol(Aref(pvec,pvec), 'upper');
% catch
%     % tiny regularization fallback
%     epsreg = 1e-6 * speye(n);
%     R = chol(Aref(pvec,pvec) + epsreg(pvec,pvec), 'upper');
% end
chol_struct.R = R;
chol_struct.sigma = sigma;

% solver using Cholesky
solve_Aref = @(b) solve_with_chol(R, pvec, b);


% projection to orthogonal complement of 1
e = ones(n,1);
proj1 = @(v) v - (e'*v/n) * e;
% solve_Aref = @(b) chol_solver(Aref, b, struct('p', pvec), opts.tol_eigs, opts.maxit_eigs, x_prev, proj1);

% === 3. Build operator

apply_shiftinv = @(v) proj1( solve_Aref( proj1(v) ) );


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
function x = solve_with_chol(R, pvec, b)
% bp = b(pvec);
% yp = R' \ bp;
% xp = R \ (R' \ b(pvec));
x = zeros(length(b),1);
b = b(1:end-1);
% x(pvec) = xp;
x(pvec) = R \ (R' \ b(pvec));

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

