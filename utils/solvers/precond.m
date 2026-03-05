function y = precond(r)
% Applies the pre-computed Cholesky preconditioner.
global R n p

% Permute the rows of the input block vector r
r_perm = r(p, :);

% Solve the system for the permuted block vector
x_perm = R \ (R' \ r_perm);

% Apply the inverse permutation to get the result
y = zeros(n, size(r, 2));
y(p, :) = x_perm;
