classdef MLD
    % MLD class for Maximum Log Determinant optimization
    
    properties
        % Problem data
        L_fixed
        num_nodes
        weights
        fixed_edges
        edge_list
        num_fixed_edges
        num_candidate_edges
        % Configuration
        % fiedler_method
        fiedler_tol
        min_selection_weight_tol
        optimizer
        updateL
        pivot
        % % Logging and statistics
        % prob_run_info
        % prob_rie_run_info
        % mac_log
    end 
    
    methods
        function obj = MLD(fixed_edges, candidate_edges, num_nodes, varargin)
            % MAC constructor
            %
            % Parameters:
            %   fixed_edges: List of fixed edges (sparse weighted adjacency matrix)
            %   candidate_edges: List of candidate edges (sparse matrix)
            %   num_nodes: Number of nodes in the graph
            %   Optional name-value pairs:
            %     'fiedler_method': Method for Fiedler vector computation
            %     'fiedler_tol': Tolerance for Fiedler computation
            %     'min_selection_weight_tol': Minimum weight tolerance
            %     'memory': Memory for optimizer
            %     'step_size_searcher': Step size searcher
            %     'rie_alg': Riemannian optimization algorithm
            
            % Parse optional parameters
            p = inputParser;
            % addParameter(p, 'fiedler_method', 'tracemin_lu');
            addParameter(p, 'fiedler_tol', 1e-8);
            addParameter(p, 'min_selection_weight_tol', 1e-10);

            % addParameter(p, 'memory', 10);
            % addParameter(p, 'step_size_searcher', []);
            % addParameter(p, 'rie_alg', 'rbfgs');
            
            parse(p, varargin{:});
            params = p.Results;
            
            % Validate input sizes
            num_edges = nnz(fixed_edges) + nnz(candidate_edges);
            assert(num_edges >= (num_nodes - 1), ...
                'Insufficient edges for spanning tree');
            assert(num_edges <= 0.5 * num_nodes * (num_nodes - 1), ...
                'Too many edges for complete graph');
            obj.num_nodes = num_nodes;
            obj.num_fixed_edges = nnz(fixed_edges);
            obj.num_candidate_edges = nnz(candidate_edges);
            % Pre-compute fixed Laplacian
            % obj.L_fixed = laplacian_from_edge_list(fixed_edges, num_nodes);
            if isempty(fixed_edges)
                 obj.L_fixed = sparse(num_nodes, num_nodes);
            else
                obj.L_fixed = laplacian_w(num_nodes, fixed_edges, nonzeros(fixed_edges));
                obj.fixed_edges = fixed_edges;
            end
           


            % Extract weights and edge list from candidate edges
            obj.weights = zeros(obj.num_candidate_edges, 1);
            obj.edge_list = zeros(obj.num_candidate_edges, 2);
            
            [ii,jj, val] = find(candidate_edges);
            obj.edge_list = [ii, jj];
            obj.weights = val;
            % for i = 1:obj.num_candidate_edges
            %     edge = candidate_edges(ii(i), jj(i));
            %     obj.weights(i) = edge;
            %     obj.edge_list(i, :) = [ii(i), jj(i)];
            % end
            
            % Store configuration
            % obj.fiedler_method = params.fiedler_method;
            obj.fiedler_tol = params.fiedler_tol;
            obj.min_selection_weight_tol = params.min_selection_weight_tol;
            
            % Make Laplacian Updater
            obj.updateL = make_laplacian_updater(obj.num_nodes, obj.edge_list);
            
            pivot = 1;
            in_first_col = ismember(pivot, obj.edge_list(:, 1));
            in_second_col = ismember(pivot, obj.edge_list(:, 2));
            is_in_either_col = in_first_col || in_second_col;
            while is_in_either_col
                pivot = 1+pivot;
                in_first_col = ismember(pivot, obj.edge_list(:, 1));
                in_second_col = ismember(pivot, obj.edge_list(:, 2));
                is_in_either_col = in_first_col || in_second_col;
            end
            obj.pivot=pivot;

        end

        function L_x = laplacian(obj, x)
            % Construct combined Laplacian L(x) = L_fixed + L_candidate(x)
            %
            % x: edge selection weights
            
            % Find indices where x > tolerance

            % idx = find(x > obj.min_selection_weight_tol);
            % prod_weights = x(idx) .* obj.weights(idx);
            idx = (x > obj.min_selection_weight_tol);
            prod_weights = x.*idx .* obj.weights;

            % Build candidate Laplacian
            % start_time2 = tic;
            % L_candidate = laplacian_w(obj.num_nodes, obj.edge_list(idx, :), prod_weights);
            L_candidate = obj.updateL(prod_weights); % updateL shaves about 1e-4 seconds per iteration on a n=10 problem
            % wgle_time = toc(start_time2);
            
            % Combine with fixed Laplacian
            L_x = obj.L_fixed + L_candidate;
            
        end
        
        function f = evaluate_objective(obj, x)
            L_x = obj.laplacian(x);
            [f,gradf] = chol_fgrad(L_x, obj.edge_list, obj.weights, obj.pivot);
  
        end

        function  problem_handle = create_problem(obj, prob_cache, minimize, d_solver)
            % Compute algebraic connectivity and its supergradient
            %
            % x: edge selection weights
            % cache: optional cache object (not fully implemented in MATLAB)
            if nargin < 3
                minimize=false;
            end
            if nargin < 4
                d_solver='chol';
                warning('No log-det solver specified; default using cholesky')
            end
            function [f, gradf, logger] = mac_problem(x, preconditioner)

                % if nargin < 2 || isempty(preconditioner)
                %     fiedler_opts = struct();
                % else
                %     fiedler_opts = struct('pcg', struct('Msolve', preconditioner), 'sigma', 1e-5);
                % end
                if ~isfield(prob_cache, 'x')
                    prob_cache.x = [];
                end
                if ~isfield(prob_cache, 'f')
                    prob_cache.f = [];
                end
                if ~isfield(prob_cache, 'gradf')
                    prob_cache.gradf = [];
                end
                if ~isfield(prob_cache, 'B')
                    prob_cache.B = laplacianToIncidence(obj.laplacian(ones(size(x,1),1)));
                end
                if ~isfield(prob_cache, 'pvec')
                    prob_cache.pvec = [];
                end
                logger = [];

                if ~isempty(prob_cache.x) && all(prob_cache.x==x)
                    f = prob_cache.f;
                    gradf = prob_cache.gradf;
                    return
                end
                % start_time = tic;
                % Compute Fiedler pair
                L_x = obj.laplacian(x);
                % 
                if strcmp(d_solver, 'chol')
                    [f,gradf] = chol_fgrad(L_x, obj.edge_list, obj.weights, obj.pivot);
                else
                    error("Must specify valid eigensolver; either 'krylov' or 'tracemin'")
                end

                % Compute gradient
                % gradf = zeros(size(obj.weights));
                % for k = 1:length(obj.weights)
                %     edge = obj.edge_list(k, :);
                %     v_i = fiedler_vec(edge(1));
                %     v_j = fiedler_vec(edge(2));
                %     weight_k = obj.weights(k);
                %     kdelta = weight_k * (v_i - v_j);
                %     gradf(k) = kdelta * (v_i - v_j);
                % end
                if minimize
                    f = -f;
                    gradf = -gradf;
                end
                 if ~isempty(prob_cache)
                    prob_cache.x = x;
                    prob_cache.f = f;
                    prob_cache.gradf = gradf;
                end
                % total_time = toc(start_time);
                
                % % Update statistics
                % obj.prob_run_info.calls = obj.prob_run_info.calls + 1;
                % obj.prob_run_info.runtimes(end+1) = total_time;
                % obj.prob_run_info.fiedler_iters(end+1) = extra_info{2};
                % obj.prob_run_info.fiedler_runtimes(end+1) = extra_info{1};
                % obj.prob_run_info.ratio(end+1) = extra_info{3};

            end
            problem_handle = @mac_problem;
        end
    end
end
function [f, grad] = chol_fgrad(L_x, edge_list, weights, pivot)
    % L_x: full Laplacian (n x n)
    % edge_list: [m x 2] candidate edges (node indices 1..n)
    % pivot: node index to ground (1..n)
    %
    % Returns:
    %   f     = logdet of grounded Laplacian
    %   grad  = d/dw logdet, size m x 1

    n = size(L_x,1);

    % Remove pivot row/col
    keep_idx = [1:pivot-1, pivot+1:n];
    Lg = L_x(keep_idx, keep_idx);

    % Factor with AMD permutation
    p = amd(Lg);
    try
        R = chol(Lg(p,p),'upper');
    catch
        R = chol(Lg(p,p)+speye(n)*1e-6, 'upper');
    end

    % Logdet
    f = full(2*sum(log(diag(R))));

    % Build incidence matrix (n-1 x m)
    m = size(edge_list,1);
    D = zeros(n-1,m);
    for e = 1:m
        i = edge_list(e,1);
        j = edge_list(e,2);

        if i ~= pivot
            row = i;
            if i > pivot, row = row-1; end   % shift down if after pivot
            D(row,e) =  1;
        end
        if j ~= pivot
            row = j;
            if j > pivot, row = row-1; end
            D(row,e) = -1;
        end

    end

    % Solve Lg^{-1} D  (multi-RHS)
    rhs = D(p,:);
    Y = R \ (R' \ rhs);     
    X = zeros(n-1,m);
    X(p,:) = Y;

    % Effective resistances for each edge
    grad = sum(D .* X, 1)';   % each col: d_e' * Lg^{-1} d_e
    % grad = diag(D'*X);   % each col: d_e' * Lg^{-1} d_e
    grad = grad .* weights;
end

