classdef MAC
    % MAC class for Maximum Algebraic Connectivity optimization
    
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
        % % Logging and statistics
        % prob_run_info
        % prob_rie_run_info
        % mac_log
    end 
    
    methods
        function obj = MAC(fixed_edges, candidate_edges, num_nodes, varargin)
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
            % Compute lambda_2(L(x)) - algebraic connectivity
            L_x = obj.laplacian(x);
            % fiedler_pair = find_fiedler_pair(L_x, 'method', obj.fiedler_method, 'tol', obj.fiedler_tol);
            % f = fiedler_pair{1}; % Extract Fiedler value'
            opts.isreal = true;
            try
                [vecs, f_all] = eigs(L_x, 2, 'smallestabs', opts);
                fiedler_vec = vecs(:,2);
                f = f_all(2,2);
            catch
                f = 0.0;
            end
        end

        function  problem_handle = create_problem(obj, prob_cache, minimize, eigsolver)
            % Compute algebraic connectivity and its supergradient
            %
            % x: edge selection weights
            % cache: optional cache object (not fully implemented in MATLAB)
            if nargin < 3
                minimize=false;
            end
            if nargin < 4
                eigsolver='krylov';
                warning('No eigensolver specified; default using krylov (eigs)')
            end
            function [f, gradf, logger] = mac_problem(x, preconditioner)
                if isempty(prob_cache) || ~isfield(prob_cache, 'Q')
                    Q = [];
                else
                    Q = prob_cache.Q;
                end
                if nargin < 2 || isempty(preconditioner)
                    fiedler_opts = struct();
                else
                    fiedler_opts = struct('pcg', struct('Msolve', preconditioner), 'sigma', 1e-5);
                end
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
                if strcmp(eigsolver, 'krylov')
                    opts.isreal = true;
                    [vecs, f_all] = eigs(L_x, 2, 'smallestabs', opts);
                    fiedler_vec = vecs(:,2);
                    f = f_all(2,2);
                elseif strcmp(eigsolver, 'tracemin')
                    [sigma, Q, logger] = tracemin_fiedler(L_x, Q, false,'tracemin_chol', fiedler_opts);
                    % logger.total
                    f = sigma(1);
                    fiedler_vec = Q(:,1);
                elseif strcmp(eigsolver, 'krylove-chol')
                    [x_f, lambda_f1, pvec] = fiedler_shift_invert_chol(L_x, prob_cache.B, prob_cache.pvec, Q, fiedler_opts);
                    % logger.total
                    f = lambda_f1(1);
                    fiedler_vec = x_f(:,1);
                    prob_cache.pvec = pvec;
                else
                    error("Must specify valid eigensolver; either 'krylov' or 'tracemin'")
                end

                % Compute gradient
                gradf = zeros(size(obj.weights));
                for k = 1:length(obj.weights)
                    edge = obj.edge_list(k, :);
                    v_i = fiedler_vec(edge(1));
                    v_j = fiedler_vec(edge(2));
                    weight_k = obj.weights(k);
                    kdelta = weight_k * (v_i - v_j);
                    gradf(k) = kdelta * (v_i - v_j);
                end
                if minimize
                    f = -f;
                    gradf = -gradf;
                end
                 if ~isempty(prob_cache)
                    Qnew = fiedler_vec; % Cache update not fully implemented
                    prob_cache.Q = Qnew;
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
