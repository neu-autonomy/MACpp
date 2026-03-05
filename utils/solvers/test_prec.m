clc; clear all;
rng(0);
addpath('../')
addpath('../../')

% Make a simple connected graph (path) and its Laplacian:
% n = 10000;
% numedge = 2*n;
% [L, edges, upd] = make_random_laplacian(n, numedge);

data_dir = '../../data/';
path = 'mrclam7';
[odom_edges, lc_edges, num_nodes] = read_edge_file(strcat(data_dir, path));
num_candidate_edges = size(lc_edges,1); % n in the K-choice problem
num_fixed_edges = size(odom_edges,1);
num_edges = num_candidate_edges + num_fixed_edges;
% num_kept_edges = round(pct_candidates * num_candidate_edges); % k in the K-choice problem
odom = sparse(odom_edges(:,1), odom_edges(:,2), odom_edges(:,3));
lc = sparse(lc_edges(:,1), lc_edges(:,2), lc_edges(:,3));
mac_def = MAC(odom,lc, num_nodes);
% Random initial guess for a single Fiedler vector (k=1)
X0 = randn(num_nodes,1);

L = mac_def.laplacian(ones(num_candidate_edges, 1));
total_edges = [odom_edges; lc_edges];
upd = make_laplacian_updater(num_nodes, total_edges(:,1:2));
%%
% Create a preconditioner from the first Laplacian
% Use a regularized Cholesky factorization with AMD permutation for sparsity
% alpha = 1e-3; % Small regularization
% L_reg = L + alpha * speye(n);
L_reg = L(1:end-1, 1:end-1);
try
    p = amd(L_reg);
    R = chol(L_reg(p,p));
    nnz(R) / nnz(L_reg);

    Msolve = @(r) solve_permuted(r, R, p, num_nodes);
    fprintf('Using sparse regularized Cholesky preconditioner with AMD.\n');
catch ME
    fprintf('Cholesky failed, falling back to Jacobi.\n');
    D = full(diag(L));
    D(D<=0) = mean(D(D>0));
    Msolve = @(r) r ./ D;
end

% Set up options for tracemin_fiedler
% opts.pcg.Msolve = Msolve;
opts.verbose = 0;

% Compute (combinatorial) Fiedler for the first Laplacian
opts.tol = 1e-6;
tic;
[sigma, X] = tracemin_fiedler(L, X0, false, 'tracemin_pcg', opts);
toc;

fprintf('Algebraic connectivity (approx): %.12g\n', sigma(1));
% Check orthogonality to 1 and residual:
fprintf('1^T x ≈ %.3e,  ||Lx - λx||_2 ≈ %.3e\n', sum(X(:,1)), norm(L*X(:,1) - sigma(1)*X(:,1)));

% Now compute for the family of matrices, reusing the preconditioner
tic
X_init = X; % Use the first Fiedler vector as the initial guess for the family
for t = 1:10
    w = 1 + 0.1*randn(num_edges,1);  % new weights
    L = upd(w);                          % O(m) numeric update, no new pattern
    [sigma, X] = tracemin_fiedler(L, X_init, false, 'tracemin_pcg', opts);
    X_init = X; % Update initial guess for the next iteration
end
toc


% % compute minimum eigenvalue and Fiedler vector using MATLAB's eigs
tic;
opts_eigs.issym = true;
opts_eigs.isreal = true;
[vecs, vals] = eigs(L, 2, 'smallestabs', opts_eigs);
toc;
% fiedler_vec = vecs(:,2);
% val = vals(2,2);
% fprintf('MATLAB eigs: λ_min = %.12g, Fiedler vector norm = %.3e\n', val, norm(fiedler_vec));
%
% % check that the values match
% assert(abs(sigma(1) - val) < 1e-6, 'Mismatch in minimum eigenvalue');
% % assert(norm(X(:,1) - fiedler_vec) < 1e-6 || norm(X(:,1) + fiedler_vec) < 1e-6, 'Mismatch in Fiedler vector');

function x = solve_permuted(r, R, p, n)
    r_perm = r(1:end-1);
    r_perm = r_perm(p);
    x_perm = R \ (R' \ r_perm);
    x = zeros(n,1);
    x(p) = x_perm;
end
