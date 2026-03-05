function [x_comb, mu, y, chol_struct] = fiedler_normalized_chol(L, D, y_prev, chol_struct, opts)
% Direct-solve version (no PCG) for normalized Laplacian Fiedler.
%
% Inputs:
%  L           : combinatorial Laplacian (n x n) sparse
%  D           : degree vector (n x 1), positive
%  y_prev      : previous normalized-space eigenvector (or []), optional
%  chol_struct : optional struct with precomputed factorization for A = Lsym - sigma*I:
%                chol_struct.p   (permutation)
%                chol_struct.R   (upper triangular factor of A(p,p))
%                chol_struct.sigma
%  opts        : struct with fields sigma, k, p, tol_eigs, maxit_eigs
%
% Outputs:
%  x_comb      : mapped combinatorial Fiedler eigenvector (D^{-1/2} * y)
%  mu          : normalized Laplacian eigenvalue
%  y           : normalized Laplacian eigenvector (unit norm, orth to u)
%  chol_struct : struct with factorization (useful to cache between iterations)

n = size(L,1);
if nargin<3, y_prev = []; end
if nargin<4, chol_struct = struct(); end
if nargin < 5, opts = struct(); end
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

% build D^{-1/2} diag actions
sqrtD = sqrt(D);
invsqrtD = 1 ./ sqrtD;

% form normalized Laplacian sparse matrix explicitly:
% Lsym = D^{-1/2} * L * D^{-1/2}
Ds_inv = spdiags(invsqrtD, 0, n, n);
Lsym = Ds_inv * (L * Ds_inv);

% build shifted operator A = Lsym - sigma I
A = Lsym - sigma * speye(n);

% if factorization not provided or sigma changed, compute permutation + chol
if isempty(chol_struct) || ~isfield(chol_struct, 'p') || (isfield(chol_struct,'sigma') && chol_struct.sigma ~= sigma)
    % compute AMD permutation to reduce fill
    pvec = amd(A);
    % numeric factor: chol on permuted block
    % ensure matrix is SPD (should be for small sigma), add tiny diag if needed
    try
        R = chol(A(pvec,pvec), 'upper');
    catch ME
        % regularize mildly if chol fails
        epsreg = 1e-3 * speye(n);
        R = chol(A(pvec,pvec) + epsreg(pvec,pvec), 'upper');
    end
    chol_struct.p = pvec;
    chol_struct.R = R;
    chol_struct.sigma = sigma;
else
    pvec = chol_struct.p; R = chol_struct.R;
end

% helper to solve A x = b using factorization with permutation
solve_A = @(b) solve_with_chol(R, pvec, b);

% projection in D^{1/2}-space: u = D^{1/2} * 1
u = sqrtD;
u_normsq = (u' * u);
proj_u = @(v) v - ( (u' * v) / u_normsq ) * u;

% apply_shiftinv for eigs: OP(v) = proj_u( A^{-1} proj_u(v) )
apply_shiftinv = @(v) proj_u( solve_A( proj_u(v) ) );

% starting vector
if isempty(y_prev)
    v0 = proj_u(randn(n,1));
else
    v0 = proj_u(y_prev);
end
v0 = v0 / norm(v0);

eigs_opts.isreal = true;
eigs_opts.issym = true;
eigs_opts.tol = tol_eigs;
eigs_opts.maxit = maxit_eigs;
eigs_opts.p = pdim;
eigs_opts.v0 = v0;

% run eigs in shift-invert mode (OP is apply_shiftinv)
[V, Dinv] = eigs(@(v) apply_shiftinv(v), n, k, 'largestabs', eigs_opts);

mu_candidates = 1 ./ diag(Dinv) + sigma;
[mu_sorted, idx] = sort(mu_candidates, 'ascend');
V = V(:, idx);
% orthonormalize/ensure projection
for j=1:min(k,size(V,2))
    V(:,j) = proj_u(V(:,j));
    V(:,j) = V(:,j) / norm(V(:,j));
end

% pick first nonzero eigenvalue (skip numerical zero)
epszero = 1e-10;
sel = find(mu_sorted > epszero, 1, 'first');
if isempty(sel)
    error('Graph appears disconnected (normalized operator had only zero eigenvalues).');
end
mu = mu_sorted(sel);
y = V(:, sel);
% map back to combinatorial eigenvector
x_comb = (invsqrtD .* y);  % x = D^{-1/2} * y
% normalize combinatorial vector if desired
x_comb = x_comb / norm(x_comb);
end

% ---------------------
function x = solve_with_chol(R, pvec, b)
% Solve A x = b given A(p,p) = R' * R (R upper from chol)
% returns x (n x 1)
n = length(b);
% apply permutation
bp = b(pvec);
% forward/back solve: R' * R * xp = bp
yp = R' \ bp;
xp = R \ yp;
% unpermute
x = zeros(n,1);
x(pvec) = xp;
end
