function gamma = mac_line_search_newton(A, B, gamma_max, opts)
% Find minimizer of lambda2(A + gamma * B) for gamma in [0,gamma_max]
% using derivative-guided Newton with fallback to fminbnd.
%
% A, B   : sparse symmetric matrices (A = L(x), B = sum_k d_k Lc_k)
% gamma_max : scalar > 0
% opts.tol : tolerance on gamma (default 1e-6)
% opts.maxNewton : max Newton iters (default 20)
% opts.eigs_k : number of eigs requested (default 2)
% opts.eigs_opts : options struct for eigs

    if nargin < 4, opts = struct(); end
    tol = getfieldwithdef(opts, 'tol', 1e-6);
    maxNewton = getfieldwithdef(opts, 'maxNewton', 12);
    eigs_k = getfieldwithdef(opts, 'eigs_k', 2);
    eigs_opts = getfieldwithdef(opts, 'eigs_opts', struct('tol',1e-6,'maxit',200));

    % objective and derivative evaluation
    function [phi, dphi, q] = eval_phi(gamma, qwarm)
        M = A + gamma * B;
        try
            if nargin >= 2 && ~isempty(qwarm)
                % warm-start: give qwarm as initial vector for eigs via opts
                eigs_opts.p = numel(qwarm); % optional
                [V,D] = eigs(M, eigs_k, 'smallestabs', eigs_opts);
            else
                [V,D] = eigs(M, eigs_k, 'smallestabs', eigs_opts);
            end
            vals = sort(real(diag(D)));
            % pick second smallest if available (laplacian has smallest~0)
            if numel(vals) >= 2
                phi = vals(2);
                % eigenvector corresponding to second smallest:
                ds = diag(D); [~, perm] = sort(real(ds)); q = V(:,perm(2));
            else
                phi = vals(1);
                q = V(:,1);
            end
        catch
            Dfull = eig(full(M));
            Dfull = sort(real(Dfull));
            if numel(Dfull) >= 2
                phi = Dfull(2);
            else
                phi = Dfull(1);
            end
            q = []; dphi = NaN;
            return
        end
        % derivative q' * B * q
        dphi = real(q' * (B * q));
    end

    % bracket endpoints
    [phi0, dphi0, q0] = eval_phi(0, []);
    [phi1, dphi1, q1] = eval_phi(gamma_max, q0);

    % If derivative already zero or endpoint minimizer, return endpoint
    if abs(dphi0) < 1e-12
        gamma = 0; return
    end

    if sign(dphi0) ~= sign(dphi1)
        % There exists a root for dphi on interval -> try Newton
        % initial guess: small positive or projected ratio using secant
        gamma_k = min(max( (phi0 - phi1) / (dphi0 - dphi1), 0.1*gamma_max), 0.9*gamma_max);
        qwarm = q0;
        for it = 1:maxNewton
            [phi_k, dphi_k, qk] = eval_phi(gamma_k, qwarm);
            % approximate second derivative via finite difference if needed:
            % small eps
            epsg = max(1e-6, 1e-3*gamma_k);
            [~, dphi_plus, ~] = eval_phi(gamma_k + epsg, qk);
            d2 = (dphi_plus - dphi_k) / epsg;
            if abs(dphi_k) < tol
                gamma = gamma_k; return
            end
            if abs(d2) < 1e-12
                % fallback to secant step
                gamma_new = gamma_k - dphi_k * (0.5*gamma_max) / max(1e-8, dphi0 - dphi_k);
            else
                gamma_new = gamma_k - dphi_k / d2;
            end
            % safeguard into [0,gamma_max] and small move control
            gamma_new = min(max(gamma_new, 0), gamma_max);
            if abs(gamma_new - gamma_k) < tol * max(1, abs(gamma_k))
                gamma = gamma_new; return
            end
            % update
            qwarm = qk;
            gamma_k = gamma_new;
        end
        % if Newton failed to converge, fallback to fminbnd
    end

    % fallback: robust minimization with fminbnd
    obj = @(g) eval_phi(g, q0);  % returns [phi,dphi,q] - but fminbnd needs scalar
    % wrapper to extract scalar phi
    phi_only = @(g) deal(eval_phi(g, q0));  %#ok<NASGU>
    phi_fun = @(g) eval_phi(g, q0);
    % use fminbnd with a lightweight wrapper that returns only the first output
    phi_scalar = @(g) feval(@(z) eval_phi(z, q0), g); % returns [phi,dphi,q] but MATLAB uses first
    % simpler: anonymous that calls eval_phi and returns first output
    phi_scalar = @(g) (eval_phi(g, q0));
    options = optimset('TolX', tol, 'Display', 'off');
    gamma = fminbnd(@(g) eval_phi(g, q0), 0, gamma_max, options);
end