function gamma = mac_line_search_exact(Lf, Lc_cells, x_vec, d_vec, gamma_max, opts)
% MAC_EXACT_LINE_SEARCH  exact (numerical) minimizer of lambda2(L(x+gamma d))
%   Lf         - Laplacian of fixed edges (n x n)
%   Lc_cells   - cell array of m Laplacian matrices Lc_k (n x n each)
%   x_vec      - current relaxed weights (m x 1)
%   d_vec      - direction (m x 1) so x_new = x + gamma * d
%   gamma_max  - upper bound for gamma (scalar, typically 1)
%   opts       - optional struct with fields: 'tol' (fminbnd tol), 'eigs_opts'
%
% Returns gamma in [0, gamma_max].

    if nargin < 6, opts = struct(); end
    tol = getfieldwithdef(opts, 'tol', 1e-6);
    eigs_opts = getfieldwithdef(opts, 'eigs_opts', struct('tol',1e-6,'maxit',300));

    % Precompute A and B
    A = Lf;
    m = numel(Lc_cells);
    for k = 1:m
        A = A + x_vec(k) * Lc_cells{k};
    end
    B = sparse(size(A,1), size(A,2));
    for k = 1:m
        B = B + d_vec(k) * Lc_cells{k};
    end

    % objective: second smallest eigenvalue of A + gamma * B
    function val = lambda2_of_gamma(g)
        M = A + g * B;
        % compute two smallest magnitude eigenpairs (smallest is 0 for Laplacian)
        opts_eigs = eigs_opts;
        try
            % request 2 smallest algebraic eigenvalues
            [V,D] = eigs(M, 2, 'smallestabs', opts_eigs);
            vals = diag(D);
            vals = sort(real(vals));
            % if first is numerically ~0, second is lambda2
            if numel(vals) >= 2
                val = vals(2);
            else
                val = vals(1);
            end
        catch ME
            % Fall back: full eig (small n) or dense fallback
            Dfull = eig(full(M));
            Dfull = sort(real(Dfull));
            if numel(Dfull) >= 2
                val = Dfull(2);
            else
                val = Dfull(1);
            end
        end
    end

    % use fminbnd on [0, gamma_max]
    % fminbnd finds a local minimizer, but f is 1D and we restrict to interval
    options = optimset('TolX', tol, 'Display', 'off');
    gamma = fminbnd(@lambda2_of_gamma, 0, gamma_max, options);
end

function v = getfieldwithdef(s, name, def)
    if isfield(s, name) && ~isempty(s.(name)), v = s.(name); else, v = def; end
end
