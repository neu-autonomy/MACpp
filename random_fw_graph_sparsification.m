% This script sweeps over parameters for the Riemannian Conjugate Gradient solver
% and different linesearch algorithms.

close all; clear all;
addpath("manifolds/")
addpath("fw")
addpath("utils/")
addpath("utils/laplacian/")

% --- Experiment Setup ---
n = 200;
e = 0.6;
nRealization = 10; % Number of random graphs to average over
warning('off', 'all');



linesearch_algs = {[], };
linesearch_names = {'naieve'};
% linesearch_algs = {@fw_bt_step};
% linesearch_names = {'bt'};
for ls_idx = 1:length(linesearch_algs)
    ls_alg = linesearch_algs{ls_idx};
    ls_name = linesearch_names{ls_idx};
    all_results = cell(nRealization, 1);
    rng(2002, "twister");
    for r = 1:nRealization
        fprintf("  Running realization %d of %d\n", r, nRealization);
    
        % --- Graph and Problem Setup ---
        % G = erdosRenyi(n, e, 2);
        G_fixed = generateRandomGraph(n, 100, 42);
        G_candidate = generateRandomGraph(n, 1000, 43);
        G = struct();
        G.Adj = G_fixed.Adj + G_candidate.Adj;
        % G.Adj = G.Adj - diag(diag(G.Adj));
        % for i = 1:(n-1)
        %     if G.Adj(i+1, i) > 0, G.Adj(i+1, i) = 0; end
        %     if G.Adj(i, i+1) == 0, G.Adj(i, i+1) = 1; end
        % end
        % [~, ~, X_st] = kruskal(G.Adj, G.Adj);
        fixed_edges = G_fixed.Adj;
        candidate_edges = G_candidate.Adj;
        pct_candidates = 0.2;
        num_fixed_edges = nnz(fixed_edges);
        num_candidate_edges = nnz(candidate_edges); % n in the K-choice problem
        num_edges = num_candidate_edges + num_fixed_edges;
        num_kept_edges = round(pct_candidates * num_candidate_edges); % k in the K-choice problem

        mac_def = MAC(fixed_edges, candidate_edges, n);
        fw_params = struct('alg', @frank_wolfe, 'eigsolver', 'krylove-chol');
    
        
        cache =struct('Q', []);
        % Solve with frank wolfe
        if isfield(fw_params, 'eigsolver')
            eigsolver = fw_params.eigsolver;
            mac_problem = mac_def.create_problem(cache, true, eigsolver);
            fw_params = rmfield(fw_params, 'eigsolver');
        end
        x0 = ones(num_candidate_edges,1)* num_kept_edges / num_candidate_edges; % Initial guess        
        solve_lp = @(g) solve_subset_box_lp(-1*g, int32(num_kept_edges));
        alg = fw_params.alg;
        fw_params = rmfield(fw_params, {'alg'});
        tic
        [xfw, ufw, logfw] = alg(x0, mac_problem, solve_lp, 'verbose', false, ...
                                                'maxiter', 100, ...
                                                'relative_duality_gap_tol', 1e-4, ...
                                                fw_params);
        time_taken = toc;
        results.y = xfw;
        results.ycost = mac_problem(xfw);
        results.dualupper = ufw;
        results.time_taken = time_taken;
        results.average_time_per_it = mean(logfw.time);
        results.info = struct(...
            'time', num2cell(logfw.time), ...
            'cost', num2cell(logfw.cost));
        all_results{r} = results;

    end

        % --- Process and Plot Results ---
        plot_data.costs = [];
        plot_data.times = [];

        for r = 1:nRealization
            results = all_results{r};
            costs = -1 * [results.info.cost];
            times = [results.info.time];
            plot_data.costs(r, 1:length(costs)) = costs;
            plot_data.times(r, 1:length(times)) = times;
        end

        mean_costs = mean(plot_data.costs, 1);
        std_costs = std(plot_data.costs, 1);
        mean_times = mean(plot_data.times, 1);
        std_times = std(plot_data.times, 1);
        iters = 1:length(mean_costs);

        fig_title_prefix = sprintf('FW (ls: %s)', ls_name);
        fig1 = figure;
        shadedErrorBar(iters, mean_costs, std_costs);
        title([fig_title_prefix, ' Cost vs Iterations']);
        xlabel('Iterations');
        ylabel('Cost');
        grid on;

        fig2 = figure;
        shadedErrorBar(iters, mean_times, std_times);
        title([fig_title_prefix, ' Time vs Iterations']);
        xlabel('Iterations');
        ylabel('Time (s)');
        grid on;

        fig3 = figure;
        shadedErrorBar(mean_times, mean_costs, std_costs);
        title([fig_title_prefix, ' Cost vs Time']);
        xlabel('Time (s)');
        ylabel('Cost');
        grid on 

        fig_base_name = sprintf('figs/%dfrankwolfe_%s_results.mat',n, ls_name);
        savefig(fig1, [fig_base_name, '_Cost_vs_Iterations.fig']);
        savefig(fig2, [fig_base_name, '_Time_vs_Iterations.fig']);
        savefig(fig3, [fig_base_name, '_Cost_vs_Time.fig']);
        % close(fig1); close(fig2); close(fig3);
        solve_info_name = sprintf('solve_info/%dfrankwolfe_%s_results.mat',n, ls_name);

end






fprintf('Finished Running Frank Wolfe.\n');
fprintf('Summary of Results:\n');
fprintf('Average Time per Iteration:\n');
for ls_idx = 1:length(linesearch_algs)
    ls_name = linesearch_names{ls_idx};
    fprintf('  Line Search: %s\n', ls_name);
    all_avg_times = [];
    for r = 1:nRealization
        results = all_results{r};
        all_avg_times = [all_avg_times; results.average_time_per_it];
    end
    overall_avg_time = mean(all_avg_times);
    fprintf('    %.6f seconds\n', overall_avg_time);
end

function [G] = erdosRenyi(nv,p,Kreg)
    % nv: number of vertices
    % p: probability of edge removal
    % Kreg: regularity (each node connected to Kreg neighbors on each side)
A=sparse(nv,nv);
Kreg=fix(abs(Kreg)/2);Kreg=(Kreg<1)+Kreg;
for k=1:Kreg
    A=sparse(A+diag(ones(1,length(diag(A,k))),k)+diag(ones(1,length(diag(A,nv-k))),nv-k));
end
ne0=nnz(A);
[v1,v2]=find(A);
Dis=(rand(length(v1),1)<=p);
A(v1(Dis),v2(Dis))=0;
vDis=unique([v1(Dis),v2(Dis)]);
nDis=ne0-nnz(A);
sum(Dis);
disconPairs=[v1(Dis),v2(Dis)];
for n=1:nDis
    i=ceil(rand*size(disconPairs,1));
    j=logical(1+rand>0.5);
    vDisToRec=disconPairs(i,j);
    adj=[find(A(:,vDisToRec)) ; find(A(vDisToRec,:))'];
    nonAdj=setdiff(1:nv,adj);
    vToRec=nonAdj(ceil(rand*length(nonAdj)));
    S=sort([vDisToRec vToRec]);
    A(S(1),S(2))=1;
end
[x,y]=getNodeCoordinates(nv);
A=A+fliplr((flipud(triu(A))));
G=struct('Adj',A,'x',x','y',y','nv',nv,'ne',nnz(A));
end


% convert this to matlab
% EdgeList generateRandomGraph(int n_nodes, int n_edges, int seed = 42) {
%     std::mt19937 gen(seed);
%     std::uniform_real_distribution<> weight_dist(0.5, 2.0);
%     std::uniform_int_distribution<> node_dist(0, n_nodes - 1);
    
%     EdgeList edges;
%     std::set<std::pair<int, int>> added;
    
%     while (edges.size() < static_cast<size_t>(n_edges)) {
%         int i = node_dist(gen);
%         int j = node_dist(gen);
%         if (i >= j) continue;
        
%         if (added.find({i, j}) == added.end()) {
%             edges.emplace_back(i, j, weight_dist(gen));
%             added.insert({i, j});
%         }
%     }
    
%     return edges;
% }

function [G] = generateRandomGraph(n_nodes, n_edges, seed)
    if nargin < 3
        seed = 42;
    end
    rng(seed);
    edges = [];
    added = containers.Map('KeyType', 'char', 'ValueType', 'logical');
    while size(edges, 1) < n_edges
        i = randi([1, n_nodes]);
        j = randi([1, n_nodes]);
        if i >= j
            continue;
        end
        key = sprintf('%d_%d', i, j);
        if ~isKey(added, key)
            weight = 0.5 + (2.0 - 0.5) * rand();
            edges = [edges; i, j, weight];
            added(key) = true;
        end
    end
    % Adjacency matrix can be constructed if needed
    % Create a sparse matrix for the adjacency representation
    Adj = sparse(n_nodes, n_nodes);
    % for k = 1:size(edges, 1)
    %     Adj(edges(k, 1), edges(k, 2)) = edges(k, 3);
    %     Adj(edges(k, 2), edges(k, 1)) = edges(k, 3); % Undirected graph
    % end

    G = struct('Adj', Adj);
end