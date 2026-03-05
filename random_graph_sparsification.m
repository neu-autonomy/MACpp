clear all;
addpath("manifolds/")
addpath("fw")
addpath("utils/")
addpath("utils/laplacian/")
%% Parameters
rng(2002, "twister");
n = 100;
e = 0.6;
nRealization = 10;
all_results = cell(nRealization, 1);
all_logfw = cell(nRealization, 1);

for r = 1:nRealization
    fprintf("Running realization %d of %d\n", r, nRealization);
    %% Create Graph
    G = erdosRenyi(n, e, 2);
    G.Adj = G.Adj - diag(diag(G.Adj)); % Remove self-loops
    for i = 1:(n-1)
        % Check if edge (i+1, i) exists and remove it
        if G.Adj(i+1, i) > 0
            G.Adj(i+1, i) = 0;
        end
        
        % Check if edge (i, i+1) doesn't exist and add it
        if G.Adj(i, i+1) == 0
            G.Adj(i, i+1) = 1; % Assuming weight = 1
        end
    end
    % G = digraph(G.Adj);
    [w_st, ST, X_st] = kruskal(G.Adj, G.Adj);
    fixed_edges = sparse(X_st);
    candidate_edges = G.Adj-fixed_edges;
    pct_candidates = 0.2;
    num_candidates = pct_candidates * nnz(candidate_edges);

    