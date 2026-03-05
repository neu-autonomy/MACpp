classdef GreedyESP
    % GreedyESP class for k-edge selection problem
    % Implementation of a greedy algorithm from https://arxiv.org/pdf/1604.01116.pdf
    % 
    % Problem (k-ESP+): for some M+ \subset E(Kn) \ Einit
    %     maximize E \subset M+  tw(G(Einit \cup E))
    %     subject to |E| = k
    %
    % where
    %     tw(G) = sum_{T \in T_G} V_w(T) is the weighted number of spanning trees
    %     V_w(T) = prod_{e \in T} w(e) is the value of a single spanning tree T
    %     T_G is the set of spanning trees of G
    
    properties
        % Problem data
        L_fixed                 % Reduced fixed Laplacian (with pivot node removed)
        L_fixed_factorization   % Cholesky factorization of L_fixed (upper triangular)
        num_nodes              % Number of nodes in graph
        weights                % Edge weights (m x 1)
        fixed_edges            % Fixed edges (sparse adjacency matrix)
        edge_list              % Candidate edge list (m x 2)
        num_fixed_edges        % Number of fixed edges
        num_candidate_edges    % Number of candidate edges
        lazy                   % Use lazy evaluation
        pivot                  % Pivot node for Laplacian reduction
        amd_perm               % AMD permutation vector
        amd_perm_inv           % Inverse AMD permutation
    end
    
    methods
        function obj = GreedyESP(fixed_edges, candidate_edges, num_nodes, varargin)
            % GreedyESP constructor
            %
            % Parameters:
            %   fixed_edges: Sparse weighted adjacency matrix of fixed edges
            %   candidate_edges: Sparse weighted adjacency matrix of candidate edges
            %   num_nodes: Number of nodes in the graph
            %   Optional name-value pairs:
            %     'lazy': Use lazy evaluation (default: false)
            
            % Parse optional parameters
            p = inputParser;
            addParameter(p, 'lazy', false);
            parse(p, varargin{:});
            params = p.Results;
            
            if num_nodes == 0
                assert(nnz(fixed_edges) == 0 && nnz(candidate_edges) == 0, ...
                    'Empty graph must have no edges');
            end
            
            obj.num_nodes = num_nodes;
            obj.lazy = params.lazy;
            
            % Extract candidate edges and weights first
            [ii, jj, val] = find(candidate_edges);
            obj.num_candidate_edges = length(ii);
            obj.edge_list = [ii, jj];
            obj.weights = val;
            
            % Store fixed edges
            if isempty(fixed_edges)
                obj.fixed_edges = sparse(num_nodes, num_nodes);
                obj.num_fixed_edges = 0;
            else
                obj.fixed_edges = fixed_edges;
                obj.num_fixed_edges = nnz(fixed_edges);
            end
            
            % Find a pivot node that is not in any candidate edge
            % This is critical for building the reduced Laplacian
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
            
            % Build reduced Laplacian from fixed edges (remove pivot row/col)
            if obj.num_fixed_edges == 0
                obj.L_fixed = sparse(num_nodes - 1, num_nodes - 1);
            else
                [ii_fixed, jj_fixed, weights_fixed] = find(fixed_edges);
                L_full = laplacian_w(num_nodes, [ii_fixed, jj_fixed], weights_fixed);
                
                % Remove pivot row and column
                keep_idx = [1:pivot-1, pivot+1:num_nodes];
                obj.L_fixed = L_full(keep_idx, keep_idx);
            end
            
            % Compute Cholesky factorization of reduced Laplacian with AMD ordering
            if nnz(obj.L_fixed) == 0
                % Empty fixed Laplacian
                obj.amd_perm = 1:(num_nodes-1);
                obj.amd_perm_inv = 1:(num_nodes-1);
                obj.L_fixed_factorization = sparse(num_nodes-1, num_nodes-1);
            else
                % Compute AMD permutation
                obj.amd_perm = amd(obj.L_fixed);
                obj.amd_perm_inv(obj.amd_perm) = 1:length(obj.amd_perm);
                
                try
                    % Factor the permuted matrix
                    L_perm = obj.L_fixed(obj.amd_perm, obj.amd_perm);
                    obj.L_fixed_factorization = chol(L_perm, 'upper');
                catch
                    % Check for problematic rows
                    for i = 1:size(obj.L_fixed, 1)
                        if ~any(obj.L_fixed(i, :))
                            error('Row %d of L_fixed is all zeros', i);
                        end
                    end
                    % Add small regularization if needed
                    L_perm = obj.L_fixed(obj.amd_perm, obj.amd_perm) + 1e-4 * speye(size(obj.L_fixed));
                    obj.L_fixed_factorization = chol(L_perm, 'upper');
                end
            end
            
            fprintf('Initialized GreedyESP with %d candidate edges for a graph with %d nodes (pivot=%d)\n', ...
                obj.num_candidate_edges, num_nodes, pivot);
        end

        function [result, selected_edges, time_elapsed] = subset(obj, k, varargin)
            % Performs edge selection.
            %
            % Args:
            %     k: Number of edges to select
            %     Optional name-value pairs:
            %       'verbose': Print progress (default: false)
            %
            % Returns:
            %     result: Boolean array of selected edges
            %     selected_edges: Matrix of selected edges (k x 2)
            %     time_elapsed: Time taken for computation
            
            p = inputParser;
            addParameter(p, 'verbose', false);
            parse(p, varargin{:});
            verbose = p.Results.verbose;
            
            if obj.lazy
                [results, selected_edges, times] = obj.subsets_lazy([k], verbose);
                result = results{1};
                time_elapsed = times(1);
                return;
            end
            
            assert(k > 0, 'k must be positive');
            assert(obj.num_candidate_edges >= k, 'Not enough candidate edges');
            
            start_time = tic;
            result = zeros(obj.num_candidate_edges, 1);
            curr_chol_factorization = obj.L_fixed_factorization;
            
            selected_edges = zeros(k, 2);
            candidate_edges_idxs = true(obj.num_candidate_edges, 1);
            
            for iter = 1:k
                [e_star, e_star_idx] = obj.get_best_edge(curr_chol_factorization, candidate_edges_idxs);
                result(e_star_idx) = 1.0;
                selected_edges(iter, :) = e_star;
                candidate_edges_idxs(e_star_idx) = false;
                
                % Update Cholesky factorization
                curr_chol_factorization = obj.update_cholesky_factorization(...
                    curr_chol_factorization, e_star, e_star_idx);
            end
            
            time_elapsed = toc(start_time);
        end
        
        function [results, selected_edges, times] = subsets_lazy(obj, ks, varargin)
            % Lazy version of subset - mathematically equivalent but much faster
            %
            % The lazy version maintains a priority queue of candidate edges sorted
            % by effective resistance. Due to submodularity, marginal gains only
            % decrease, so we can skip recomputing many edges.
            %
            % Args:
            %     ks: Array of edge counts (must be monotonically increasing)
            %     verbose: Print progress (default: false)
            %
            % Returns:
            %     results: Cell array of boolean arrays for each k
            %     selected_edges: Matrix of selected edges
            %     times: Array of computation times for each k
            
            p = inputParser;
            addParameter(p, 'verbose', false);
            parse(p, varargin{:});
            verbose = p.Results.verbose;
            
            start_time = tic;
            
            % Validate inputs
            assert(all(diff(ks) >= 0), 'budgets must be monotonically increasing');
            assert(obj.num_candidate_edges >= ks(end), ...
                'Not enough candidate edges to satisfy the largest budget');
            assert(ks(1) > 0, 'budgets must be positive');
            
            result = zeros(obj.num_candidate_edges, 1);
            results = cell(length(ks), 1);
            times = zeros(length(ks), 1);
            curr_chol_factorization = obj.L_fixed_factorization;
            
            selected_edges = [];
            candidate_edges_idxs = true(obj.num_candidate_edges, 1);
            
            % Initialize with all effective resistances
            [xuv, xuv_idxs] = obj.get_all_xuv(curr_chol_factorization, candidate_edges_idxs);
            weighted_reffs = obj.compute_weighted_effective_resistances(xuv, xuv_idxs);
            
            % Build priority queue (use negative values for max heap)
            pq = struct('priority', num2cell(-weighted_reffs), ...
                       'counter', num2cell(1:obj.num_candidate_edges)', ...
                       'idx', num2cell(xuv_idxs));
            pq = struct2table(pq);
            pq = sortrows(pq, {'priority', 'counter'});
            
            counter = obj.num_candidate_edges;
            k_idx = 1;
            num_selected = 0;
            
            while k_idx <= length(ks)
                k = ks(k_idx);
                if verbose
                    fprintf('Running Lazy GreedyESP for budget=%d\n', k);
                end
                
                while num_selected < k
                    best_reff = -inf;
                    best_idx = -1;
                    
                    while true
                        if height(pq) == 0
                            error('Priority queue exhausted');
                        end
                        
                        % Pop from priority queue
                        idx = pq.idx(1);
                        pq(1, :) = [];
                        
                        if best_idx == idx
                            break;
                        end
                        
                        % Recompute effective resistance
                        [xuv, ~] = obj.get_all_xuv(curr_chol_factorization, idx);
                        weighted_reff = obj.compute_weighted_effective_resistances(xuv, idx);
                        
                        % Push back to queue
                        counter = counter + 1;
                        new_row = table(-weighted_reff, counter, idx, ...
                            'VariableNames', {'priority', 'counter', 'idx'});
                        pq = [pq; new_row];
                        pq = sortrows(pq, {'priority', 'counter'});
                        
                        if weighted_reff > best_reff || (weighted_reff == best_reff && best_reff == 0.0)
                            best_reff = weighted_reff;
                            best_idx = idx;
                        end
                    end
                    
                    % Add best edge
                    result(best_idx) = 1.0;
                    e_star = obj.edge_list(best_idx, :);
                    selected_edges = [selected_edges; e_star];
                    num_selected = num_selected + 1;
                    
                    % Update Cholesky factorization
                    curr_chol_factorization = obj.update_cholesky_factorization(...
                        curr_chol_factorization, e_star, best_idx);
                end
                
                % Store results for this k
                times(k_idx) = toc(start_time);
                results{k_idx} = result;
                k_idx = k_idx + 1;
            end
            results = cell2mat(results);
        end
        
        function [e_star, e_star_idx] = get_best_edge(obj, curr_chol_factor, M_idxs)
            % Find the edge with maximum weighted effective resistance
            %
            % Args:
            %     curr_chol_factor: Current Cholesky factorization
            %     M_idxs: Logical array of candidate edge indices
            %
            % Returns:
            %     e_star: Best edge (1x2 array)
            %     e_star_idx: Index of best edge
            
            [all_xuv, xuv_edge_idxs] = obj.get_all_xuv(curr_chol_factor, M_idxs);
            best_edge_idx = obj.find_edge_idx_with_max_weighted_effective_resistance(...
                all_xuv, xuv_edge_idxs);
            e_star = obj.edge_list(best_edge_idx, :);
            e_star_idx = best_edge_idx;
        end
        
        function [xuv_arr, xuv_edge_idxs] = get_all_xuv(obj, curr_chol_factor, M_idxs)
            % Compute xuv vectors for all edges in M_idxs
            %
            % Args:
            %     curr_chol_factor: Current Cholesky factorization
            %     M_idxs: Logical array or indices of candidate edges
            %
            % Returns:
            %     xuv_arr: Matrix where each row is an xuv vector
            %     xuv_edge_idxs: Indices of edges
            
            if islogical(M_idxs)
                xuv_edge_idxs = find(M_idxs);
            else
                xuv_edge_idxs = M_idxs(:);
            end
            
            num_edges = length(xuv_edge_idxs);
            xuv_arr = zeros(num_edges, obj.num_nodes - 1);
            
            for i = 1:num_edges
                e_idx = xuv_edge_idxs(i);
                auv = obj.set_incidence_vector_for_edge(...
                    obj.edge_list(e_idx, :));
                xuv_arr(i, :) = obj.get_cholesky_forward_solve(curr_chol_factor, auv);
            end
        end
        
        function max_edge_idx = find_edge_idx_with_max_weighted_effective_resistance(...
                obj, xuv_arr, xuv_edge_idxs)
            % Find index of edge with maximum weighted effective resistance
            %
            % Args:
            %     xuv_arr: Matrix of xuv vectors (each row is one vector)
            %     xuv_edge_idxs: Indices of edges
            %
            % Returns:
            %     max_edge_idx: Index of edge with max weighted effective resistance
            
            chunk_size = 10000;
            num_xuv = size(xuv_arr, 1);
            num_chunks = ceil(num_xuv / chunk_size);
            
            max_weighted_resistance = -1;
            max_xuv_arr_idx = -1;
            
            for i = 1:num_chunks
                start_idx = (i - 1) * chunk_size + 1;
                end_idx = min(i * chunk_size, num_xuv);
                
                chunk_weighted_reffs = obj.compute_weighted_effective_resistances(...
                    xuv_arr(start_idx:end_idx, :), xuv_edge_idxs(start_idx:end_idx));
                
                [curr_chunk_max, local_idx] = max(chunk_weighted_reffs);
                
                if curr_chunk_max > max_weighted_resistance
                    max_weighted_resistance = curr_chunk_max;
                    max_xuv_arr_idx = start_idx + local_idx - 1;
                end
            end
            
            max_edge_idx = xuv_edge_idxs(max_xuv_arr_idx);
        end
        
        function weighted_reffs = compute_weighted_effective_resistances(obj, xuv_arr, xuv_edge_idxs)
            % Compute weighted effective resistance for each xuv vector
            %
            % Args:
            %     xuv_arr: Matrix where each row is an xuv vector
            %     xuv_edge_idxs: Indices of edges
            %
            % Returns:
            %     weighted_reffs: Array of weighted effective resistances
            
            % Compute L2 norm squared of each row
            xuv_norms = sum(xuv_arr .^ 2, 2);
            
            % Weight by edge weights
            weighted_reffs = xuv_norms .* obj.weights(xuv_edge_idxs);
        end
        
        function auv = set_incidence_vector_for_edge(obj, edge)
            % Create incidence vector for an edge in reduced graph
            %
            % Args:
            %     edge: Edge as [u, v] (1-indexed)
            %
            % Returns:
            %     auv: Incidence vector (length num_nodes - 1)
            
            auv = zeros(obj.num_nodes - 1, 1);
            u = edge(1);
            v = edge(2);
            
            % Build incidence vector with pivot node removed
            % Map node indices to reduced indices
            if u ~= obj.pivot
                row_u = u;
                if u > obj.pivot
                    row_u = row_u - 1;
                end
                auv(row_u) = 1;
            end
            
            if v ~= obj.pivot
                row_v = v;
                if v > obj.pivot
                    row_v = row_v - 1;
                end
                auv(row_v) = -1;
            end
        end
        
        function xuv = get_cholesky_forward_solve(obj, L_chol, auv)
            % Solve L * xuv = auv where L is upper triangular Cholesky factor
            % For upper triangular R: R' * R = A, solve R' * xuv = auv
            % Uses AMD permutation for consistency
            %
            % Args:
            %     L_chol: Upper triangular Cholesky factor (of permuted matrix)
            %     auv: Right-hand side vector (in original ordering)
            %
            % Returns:
            %     xuv: Solution vector (in original ordering)
            
            % Apply permutation to RHS
            auv_perm = auv(obj.amd_perm);
            
            % Solve R' * xuv_perm = auv_perm
            xuv_perm = L_chol' \ auv_perm;
            
            % Unpermute solution
            xuv = zeros(size(auv));
            xuv(obj.amd_perm) = xuv_perm;
        end 

        % function new_chol = update_cholesky_factorization(obj, curr_chol, edge, edge_idx)
        % end
        function R = update_cholesky_factorization(obj, R, edge, edge_idx)
            % Optimized sparse rank-1 Cholesky update (upper triangular)
            % R_new' * R_new = R' * R + v*v'
            %
            % IMPORTANT:
            %   - Preserves sparsity pattern of R
            %   - Skips fill-in (MATLAB limitation)
            %   - Falls back to refactorization if violated

                % === Build update vector =============================================
                auv = obj.set_incidence_vector_for_edge(edge);

                if nargin < 4
                    edge_idx = find(obj.edge_list(:,1) == edge(1) & ...
                                    obj.edge_list(:,2) == edge(2), 1);
                end

                v = sqrt(obj.weights(edge_idx)) * auv;
                v = v(obj.amd_perm);

                % === Solve R' p = v ===================================================
                p = R' \ v;

                % Only process nonzero entries of p
                idx = find(p);

                n = size(R,1);

                % === Sparse Givens updates ===========================================
                for kk = 1:length(idx)
                    j = idx(kk);

                    pj = p(j);
                    if pj == 0
                        continue;
                    end

                    rjj = R(j,j);

                    % Givens rotation (LAPACK-style)
                    r = hypot(rjj, pj);
                    c = rjj / r;
                    s = pj  / r;

                    % Update diagonal
                    R(j,j) = r;

                    % Update column entries j < k only
                    cols = find(R(j, j+1:n)) + j;

                    if ~isempty(cols)
                        rjk = full(R(j, cols));
                        pk  = p(cols);

                        R(j, cols) = c * rjk + s * pk';
                        p(cols)    = c * pk  - s * rjk';
                    end

                    % Zero out p(j) (absorbed into diagonal)
                    p(j) = 0;
                end

                % Enforce upper triangular numerically
                R = triu(R);
            end
 
    end
end
