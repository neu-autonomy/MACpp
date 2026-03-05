clc; clear all;
rng(0);

% Make a simple connected graph (path) and its Laplacian:
% n = 10000;
% numedge = 2*n;
% [L, edges, upd] = make_random_laplacian(n, numedge);

% Load laplacian from data

% L_x = load('L_x.mat');
% % L_x = lap_info.L;
% L = L_x.L_x;


%% Read File
data_dir = 'data/';
path = 'mrclam7';
[odom_edges, lc_edges, num_nodes] = read_edge_file(strcat(data_dir, path));
num_candidate_edges = size(lc_edges,1); % n in the K-choice problem
num_fixed_edges = size(odom_edges,1);
num_edges = num_candidate_edges + num_fixed_edges;
pct_candidates=0.3;
num_kept_edges = round(pct_candidates * num_candidate_edges); % k in the K-choice problem

%% Create Mac Problem and Guesses
odom = sparse(odom_edges(:,1), odom_edges(:,2), odom_edges(:,3));
lc = sparse(lc_edges(:,1), lc_edges(:,2), lc_edges(:,3));
mac_def = MAC(odom,lc, num_nodes);
L = mac_def.laplacian(ones(num_candidate_edges, 1));
n = size(L,1);
tol = 5e-8;

% Random initial guess for a single Fiedler vector (k=1)
X0 = randn(size(L,1),1);

%%%%%%%% Tracemin Cholesky %%%%%%%%%%%%
opts.num_guard_vecs = 3;
opts.verbose = 0;
opts.tol = tol;
tic;
[sigma_chol, X_chol] = tracemin_fiedler(L, X0, false, 'tracemin_chol', opts);
chol_time = toc;

%%%%%%%% MATLAB Eigs as ground truth %%%%%%%%%%%%
eig_start = tic;
opts_eigs.isreal = true;
[vecs, vals] = eigs(L, 2, 'smallestabs', opts_eigs);
fiedler_val = vals(2,2);
eigs_time = toc(eig_start);

%%%%%%%%%%%%%% Eigs with some hopeful tricks? %%%%%%%%%%%%%%%
% tic
% deg = full(diag(L));                 % degrees (nonnegative)
norm_opts = struct();
norm_opts.sigma = 0.0;
% [x_comb, mu, y, chol_struct] = fiedler_normalized_chol(L, deg, [], struct(), norm_opts);
% toc;
% tic
% deg = full(diag(L));                 % degrees (nonnegative)
% norm_opts = struct();
% norm_opts.sigma = 1e-8;
% [x_comb, mu, y, chol_struct] = fiedler_normalized_chol(L, deg,y,chol_struct);
% toc;

%%%%%%%
tic
Lref = L;
U = triu(Lref,1);
[rows,cols] = find(U);
edge_list = [rows, cols];
inds = sub2ind([n,n], edge_list(:,1),edge_list(:,2));
B = laplacianToIncidence(Lref);
% pvec = amd(Lref);

[x_f, lambda_f1, pvec, chol_struct] =fiedler_shift_invert_chol(L, B,[], [],norm_opts);
% [x_f, lambda_f1, cache_out, chol_struct] =fiedler_woodbury_chol1(Lref, B,pvec, zeros(size(B,2),1), [], [], [], [], norm_opts);
toc
changes = rand(num_candidate_edges,1);
% changes(1:round((pct_candidates)*num_candidate_edges)) = 0;
% changes = ones(num_candidate_edges,1);
changes(1:end-10000) = 1;
L = mac_def.laplacian(changes);
% deltaW = laplacian_edge_diff(Lref, L, inds);
% changed_idx = find(deltaW);


tic
% [x_f, lambda_f2, cache_out, chol_struct] =fiedler_woodbury_chol1(Lref, B, pvec, deltaW, changed_idx, x_f, cache_out, chol_struct, norm_opts);
% [x_f, lambda_f2, cache_out, chol_struct] =fiedler_woodbury_chol1(L, B,pvec, zeros(size(B,2),1), [], [], [], [], norm_opts);
[x_f, lambda_f1, cache_out, chol_struct] =fiedler_shift_invert_chol(L, B,pvec, x_f,norm_opts);

second_solve_time = toc;
fprintf("Second solve time %.3f sec \n", second_solve_time)
tic
opts_eigs.isreal = true;
[vecs, vals] = eigs(L, 2, 'smallestabs', opts_eigs);
fiedler_val = vals(2,2);
second_solve_time_eigs = toc;
fprintf("Second solve time eigs %.3f sec \n", second_solve_time_eigs)

%%%%%%%%%%%%%%%% if sigma_chol exists, check that is is close to eigs
if exist('sigma_chol', 'var')
    fprintf('Cholesky time: %.3f sec\n', chol_time);
    fprintf('Fiedler value from tracemin_chol: %.12g\n', sigma_chol(1));
    fprintf('Relative error to eigs: %.3e\n', abs(sigma_chol(1) - fiedler_val)/abs(fiedler_val));
    fprintf('1^T x ≈ %.3e,  ||Lx - λx||_2 ≈ %.3e\n', sum(X_chol(:,1)), norm(L*X_chol(:,1) - sigma_chol(1)*X_chol(:,1)));
    fprintf('--------------------------\n');
end

% if sigma_lu exists, check that is is close to eigs
if exist('sigma_lu', 'var')
    fprintf('LU time: %.3f sec\n', lu_time);
    fprintf('Fiedler value from tracemin_chol: %.12g\n', sigma_lu(1));
    fprintf('Relative error to eigs: %.3e\n', abs(sigma_lu(1) - fiedler_val)/abs(fiedler_val));
    fprintf('1^T x ≈ %.3e,  ||Lx - λx||_2 ≈ %.3e\n', sum(X_lu(:,1)), norm(L*X_lu(:,1) - sigma_chol(1)*X_lu(:,1)));
    fprintf('--------------------------\n');
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Print eigs time
fprintf('Eigs time: %.3f sec\n', eigs_time);
% fprintf('matlab pcg time: %.3f sec\n', matlab_pcg_time);

