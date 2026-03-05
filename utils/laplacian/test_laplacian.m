clc; clear all;
% Build once
n = 1e3;
% Example: path graph
edges = [(1:n-1)' (2:n)'];
% add n more random edges
edges = [edges; randi(n, n, 2)];  % random edges, may include duplicates
edges = unique(sort(edges, 2), 'rows');  % ensure unique edges
% Remove self-loops and ensure edges are valid
edges = edges(edges(:, 1) ~= edges(:, 2), :);  % remove self-loops
edges = edges(all(edges >= 1 & edges <= n, 2), :);  % ensure valid edges
% Ensure edges are valid
assert(size(edges, 2) == 2 && all(edges(:, 1) ~= edges(:, 2)), ...
    'Edges must be m-by-2 with distinct endpoints');
assert(all(edges(:) >= 1 & edges(:) <= n), 'Edge endpoints must be in range [1, n]');

upd = make_laplacian_updater(n, edges);

% Many fast updates
for t = 1:10
    w = 1 + 0.1*randn(size(edges,1),1);  % new weights
    % w = ones(size(w, 1), 1);
    L = upd(w);                          % O(m) numeric update, no new pattern
    Lalt = laplacian_w(n, edges, w);  % for comparison
    assert(isequal(L, Lalt), 'Laplacian mismatch at t=%d', t);
end

disp('All updates verified successfully!');

