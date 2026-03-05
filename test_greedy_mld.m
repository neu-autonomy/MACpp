%% test_greedy.m
clear; close all;
addpath(genpath('utils'))

%% Load data (same as test_mld)
data_dir = 'data/';
path = 'intel';
[odom_edges, lc_edges, num_nodes] = read_edge_file(strcat(data_dir, path));

odom = sparse(odom_edges(:,1), odom_edges(:,2), odom_edges(:,3));
lc   = sparse(lc_edges(:,1),   lc_edges(:,2),   lc_edges(:,3));

%% Build MLD object
mac_def = MLD(odom, lc, num_nodes);

num_candidate_edges = size(lc_edges,1);

%% Initial state
x = zeros(num_candidate_edges,1);

% Baseline logdet (odom only)
f0 = mac_def.evaluate_objective(x);

fprintf("Initial logdet (odom only): %.4f\n", f0);

%% Target logdet (e.g., 90%% of full)
x_full = ones(num_candidate_edges,1);
f_full = mac_def.evaluate_objective(x_full);

tau = f0 + 0.90 * (f_full - f0);
fprintf("Target logdet τ = %.4f\n", tau);

%% Greedy loop
selected = false(num_candidate_edges,1);
f_hist = f0;
k = 0;
cache =struct('Q', []);
mac_problem = mac_def.create_problem(cache, true, 'chol');

while true
    % Evaluate objective and gradient
    [f, grad, ~] = mac_problem(x);

    if f >= tau
        break;
    end

    % Mask already-selected edges
    grad(selected) = -inf;

    % Pick best edge
    [~, e_star] = max(grad);

    % Add edge
    x(e_star) = 1;
    selected(e_star) = true;
    k = k + 1;

    f_hist(end+1) = f;

    fprintf("k = %d | logdet = %.4f\n", k, f);
end

fprintf("\nGreedy finished:\n");
fprintf("  edges selected: %d / %d\n", k, num_candidate_edges);
fprintf("  achieved logdet: %.4f\n", f);

%% Connectivity check
bins = find_connected(x, mac_def);
fprintf("Connected components: %d\n", max(bins));

%% Plot convergence
figure;
plot(f_hist, 'LineWidth', 2);
yline(tau, 'r--', 'Target');
xlabel('Greedy iteration');
ylabel('logdet');
title('Greedy log-det cover');
grid on;
