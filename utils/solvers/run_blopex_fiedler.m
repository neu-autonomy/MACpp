% This script demonstrates how to find the Fiedler vector of a graph
% Laplacian using the LOBPCG implementation from the BLOPEX package.
% 
% Prerequisites:
% 1. BLOPEX for MATLAB must be installed and added to your MATLAB path.
%    (See: https://github.com/blopex/blopex)
% 2. A sparse Laplacian matrix must be available in 'L_x.mat'.

clc; clear all;
rng(0);
global R p n
% --- 1. Setup: Load Data and Initialize ---
fprintf('Loading Laplacian matrix...\n');
L_x = load('L_x.mat');
L = L_x.L_x;
n = size(L,1);
tol = 1e-5;

% Initial guess for the Fiedler vector and one other eigenvector
X0 = randn(n, 2);

fprintf('Setup complete.\n\n');


% --- 2. Define Operators for BLOPEX ---
% BLOPEX's lobpcg function requires the operators (A, B, and M) to be
% passed as function handles.

% Operator A: The Laplacian matrix itself
A_operator = @(x) L * x;

% Operator B: The identity matrix (for standard eigenvalue problem)
% We can leave this empty for lobpcg.
B_operator = [];

% Preconditioner M: Regularized Incomplete Cholesky
% We add a small alpha to the diagonal to ensure the matrix is robustly
% positive definite, preventing errors in the factorization.
fprintf('Setting up regularized ICHOL preconditioner...\n');

% try

alpha = 1e-6;
L_reg = L + alpha * speye(n);
p = amd(L_reg)';

R = ichol(L_reg, struct('type','ict','droptol',1e-14,'michol','on'));
% R = ichol(L_reg, struct('type','ict','droptol',1e-14,'michol','on'));
% R = chol(L_reg(p,p));
% M_operator = @(r) R' \ (R \ r);
fprintf('Using regularized incomplete Cholesky preconditioner.\n');
% catch ME
%     fprintf('ICHOL failed: %s\nFalling back to Jacobi.\n', ME.message);
%     D = full(diag(L));
%     D(D<=0) = mean(D(D>0));
%     M_operator = @(r) r ./ D;
% end


% --- 3. Run BLOPEX LOBPCG Solver ---
% We solve for 2 eigenvectors (the trivial and the Fiedler vector).
fprintf('\n--- Running BLOPEX LOBPCG ---\n');
tic
[X_blopex, lambda_blopex] = lobpcg(X0, L,[], 'precond',tol, 200);
blopex_time = toc;

% The eigenvalues are returned in lambda. The second smallest is the Fiedler value.
fiedler_val_blopex = lambda_blopex(2);
fiedler_vec_blopex = X_blopex(:, 2);
fprintf('BLOPEX finished in %.3f sec.\n\n', blopex_time);


% --- 4. Ground Truth: MATLAB's eigs ---
fprintf('--- Running MATLAB eigs for ground truth ---\n');
tic;
opts_eigs.isreal = true;
opts_eigs.issym = true;
[~, vals] = eigs(L, 2, 0, opts_eigs);
fiedler_val_eigs = vals(2,2);
eigs_time = toc;
fprintf('eigs finished in %.3f sec.\n\n', eigs_time);


% --- 5. Results Summary ---
fprintf('--- Comparison ---\n');
fprintf('BLOPEX LOBPCG time: %.3f sec\n', blopex_time);
fprintf('eigs time:          %.3f sec\n\n', eigs_time);

fprintf('Fiedler value from BLOPEX: %.12g\n', fiedler_val_blopex);
fprintf('Fiedler value from eigs:   %.12g\n', fiedler_val_eigs);
fprintf('Relative error to eigs:    %.3e\n', abs(fiedler_val_blopex - fiedler_val_eigs) / abs(fiedler_val_eigs));
fprintf('--------------------------\n');
