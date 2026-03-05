% BENCHMARK_EIGSOLVERS.M
% 
% This script benchmarks the performance of different eigensolvers for
% computing the Fiedler vector of a graph Laplacian. It compares the custom
% `tracemin_fiedler` function (using a Cholesky-based solver) against
% MATLAB's built-in `eigs` function.
% 
% The script performs the following steps:
% 1.  **Benchmark Control**: Checks if a recent benchmark result file exists.
%     If so, it prompts the user to either re-run the benchmark or load
%     the existing results.
% 2.  **Run Benchmark**: If a new benchmark is requested, it iterates through
%     a directory of .mat files, each containing one or more graph Laplacians.
%     For each Laplacian, it computes the second smallest eigenvalue (Fiedler
%     value) using both `tracemin_fiedler` and `eigs`. It records the
%     execution time and relative error for each method.
% 3.  **Save Results**: The results (timings, errors, matrix sizes) are saved
%     to a new .mat file with a timestamp.
% 4.  **Analysis and Visualization**:
%     a.  Displays a formatted table summarizing the benchmark results,
%         showing the execution time and relative error for each experiment.
%     b.  Generates and saves bar plots comparing the runtimes of the two
%         methods for each individual experiment. The plots are saved as PNG
%         files in a 'figures' subdirectory.
% 
% -------------------------------------------------------------------------

% Clear workspace, close all figures, and clear command window
clc; clear all; close all;

% --- Benchmark Control ---

% Flag to determine whether to re-run the benchmark. Default is true.
rerun_benchmark = true;
% Placeholder for the name of the latest results file found.
latest_results_file = '';

% Check for existing benchmark result files in the current directory.
% Files are expected to be named 'benchmark_results_*.mat'.
dir_content = dir('benchmark_results_*.mat');
if ~isempty(dir_content)
    % Sort files by date to find the most recent one.
    [~,idx] = sort([dir_content.datenum],'descend');
    latest_results_file = dir_content(idx(1)).name;

    % Prompt the user to decide whether to re-run the benchmark or use existing data.
    prompt = sprintf('Latest results file found (%s). Re-run benchmark? (Y/N) [N]: ', latest_results_file);
    str = input(prompt, 's');

    % If the user presses Enter or types 'Y', proceed to re-run the benchmark.
    % If the user presses Enter or types 'N', load the existing results.
    if isempty(str) || upper(str) == 'N'
        fprintf('Loading existing results from %s...\n', latest_results_file);
        load(latest_results_file, 'results');
        rerun_benchmark = false; % Do not run the benchmark again.
    end
end

% --- Run Benchmark ---

if rerun_benchmark
    fprintf('Starting new benchmark run...\n');

    % Define the path to the directory containing benchmark data (.mat files).
    data_path = './data/eig_benchmarks';
    % If the primary data path does not exist, try a fallback path.
    if ~isfolder(data_path)
        data_path = '../../data/eig_benchmarks'; % Assumes a different directory structure.
        if ~isfolder(data_path)
            error('Could not find the data directory. Please update the `data_path` variable.');
        end
    end

    % Get a list of all .mat files in the data directory.
    dir_info = dir(fullfile(data_path, '*.mat'));
    fnames = {dir_info.name};

    % If no .mat files are found, terminate with an error.
    if isempty(fnames)
        error('No .mat files found in the specified data directory: %s', data_path);
    end

    % Initialize a struct to store the results of the benchmark.
    results = struct();
    result_idx = 0; % Counter for the number of experiments.

    fprintf('Found %d files to process...\n', length(fnames));

    % Loop through each .mat file found.
    for i = 1:length(fnames)
        fprintf('\nProcessing file: %s\n', fnames{i});
        data = load(fullfile(data_path, fnames{i}));

        % The struct containing Laplacian info can have different names.
        % This logic attempts to find it automatically.
        if isfield(data, 'lap_info'), all_lap_info = data.lap_info; else, fields = fieldnames(data); all_lap_info = data.(fields{1}); end

        % Generate a base name for the experiment from the filename.
        exp_name_base = erase(fnames{i}, {'.mat', '_lap_info'});

        % Each .mat file can contain multiple Laplacians. Iterate through them.
        for j = 1:length(all_lap_info)
            lap_info = all_lap_info(j);
            L = lap_info.L; % The Laplacian matrix.
            fiedler_val_gt = lap_info.fiedler_val; % Ground truth Fiedler value.

            % Skip if the Laplacian matrix is empty.
            if isempty(L), fprintf('  Skipping empty Laplacian in %s, iterate %d\n', fnames{i}, j); continue; end

            result_idx = result_idx + 1;
            % Create a unique name for each experiment instance.
            exp_name = sprintf('%s_iter%d', exp_name_base, j);
            fprintf('  Running benchmark for: %s (n=%d)\n', exp_name, size(L,1));

            % --- Solver Execution and Timing ---
            n = size(L, 1);
            X0 = randn(n, 1); % Initial guess for the eigenvector.
            opts.tol = 5e-8;   % Tolerance for the iterative solver.
            opts.verbose = 0;  % Suppress verbose output from the solver.

            % Define the different numbers of guard vectors to test.
            % guard_vec_options = [2, 5, 10, 15, 20];
            guard_vec_options = [20];

            num_options = length(guard_vec_options);
            
            % Initialize storage for tracemin results.
            time_tracemin = NaN(1, num_options);
            err_tracemin = NaN(1, num_options);
            sigma_tracemin = NaN(1, num_options);

            % Benchmark `tracemin_fiedler` for each guard vector option.
            for k = 1:num_options
                opts.num_guard_vecs = guard_vec_options(k);
                try
                    tic;
                    [s_chol, ~] = tracemin_fiedler(L, X0, false, 'chol_solver', opts);
                    time_tracemin(k) = toc;
                    sigma_tracemin(k) = s_chol(1);
                    err_tracemin(k) = abs(s_chol(1) + fiedler_val_gt) / abs(fiedler_val_gt);
                catch ME
                    fprintf('    ERROR running tracemin_chol with %d guard vecs: %s\n', opts.num_guard_vecs, ME.message);
                    % Values will remain NaN.
                end
            end

            % Benchmark fiedler_woodbury_chol.m
            tic
            norm_opts = struct();
            norm_opts.sigma = 1e-5;
            if j == 1
                B = laplacianToIncidence(L);
                % pvec = amd(L);
                % x_f = [];
                [x_f, lambda_f1, pvec, chol_struct] =fiedler_shift_invert_chol(L, B,[], [],norm_opts);
            else
                [x_f, lambda_f1, pvec, chol_struct] = fiedler_shift_invert_chol(L, B,pvec, x_f, norm_opts);

            end


            % [x_f, lambda_f1, cache_out, chol_struct] =fiedler_woodbury_chol1(L, B,pvec, zeros(size(B,2),1), [], [], [], [], norm_opts);
            % [x_f, lambda_f1, cache_out, chol_struct] = fiedler_shift_invert_chol(L, B,pvec, x_f, norm_opts);

            time_wood = toc;
            err_wood = abs(lambda_f1 + fiedler_val_gt) / abs(fiedler_val_gt);

            % if j == 1
            %     Lref = L;
            %     U = triu(Lref,1);
            %     [rows,cols] = find(U);
            %     edge_list = [rows, cols];
            %     inds = sub2ind([n,n], edge_list(:,1),edge_list(:,2));
            %     B = laplacianToIncidence(L);
            %     [x_f, lambda_f1, cache_out, chol_struct] =fiedler_woodbury_chol1(Lref, B, zeros(size(B,2)), [], [], [], norm_opts);
            % elseif mod(j-1,2) == 0
            %     Lref = L;
            %     [x_f, lambda_f1, cache_out, chol_struct] =fiedler_woodbury_chol1(Lref, B, zeros(size(B,2)), [], [], [], norm_opts);
            % else
            %     deltaW = laplacian_edge_diff(Lref, L, inds);
            %     changed_idx = find(deltaW);
            %     [x_f, lambda_f2, cache_out, chol_struct] =fiedler_woodbury_chol1(Lref, B, deltaW, changed_idx, x_f, cache_out, chol_struct, norm_opts);
            % end

            % 2. Benchmark MATLAB's `eigs`.
            try
                tic; % Start timer.
                eigs_opts.isreal = true; % Hint that the matrix is real.
                [~, e_vals] = eigs(L, 2, 'smallestabs', eigs_opts);
                time_eigs = toc; % Stop timer.
                s_eigs = e_vals(2,2); % The second smallest eigenvalue.
                % Calculate the relative error.
                err_eigs = abs(s_eigs + fiedler_val_gt) / abs(fiedler_val_gt);
            catch ME
                fprintf('    ERROR running eigs: %s\n', ME.message);
                time_eigs=NaN; s_eigs=NaN; err_eigs=NaN; % Record failure.
            end

            % Store results for the current experiment.
            results(result_idx).exp_name_base = exp_name_base;
            results(result_idx).exp_name = exp_name;
            results(result_idx).n = n;
            results(result_idx).nnz = nnz(L);
            results(result_idx).time_tracemin = time_tracemin;
            results(result_idx).sigma_tracemin = sigma_tracemin;
            results(result_idx).err_tracemin = err_tracemin;
            results(result_idx).guard_vec_options = guard_vec_options;
            results(result_idx).time_eigs = time_eigs;
            results(result_idx).sigma_eigs = s_eigs;
            results(result_idx).err_eigs = err_eigs;
            results(result_idx).sigma_wood = lambda_f1;
            results(result_idx).time_wood = time_wood;
            results(result_idx).err_wood = err_wood;

        end
    end

    % --- Create and save summary ---
    unique_bases = unique({results.exp_name_base});
    benchmark_summary = struct();
    for i = 1:length(unique_bases)
        base = unique_bases{i};
        idxs = find(strcmp({results.exp_name_base}, base));
        
        % Calculate average times, ignoring any NaN values from failed runs
        avg_time_tracemin = mean([results(idxs).time_tracemin], 'all', 'omitnan');
        avg_time_eigs = mean([results(idxs).time_eigs], 'omitnan');
        avg_time_wood = mean([results(idxs).time_wood], 'omitnan');
        
        % Get graph properties from the first entry for this experiment
        num_nodes = results(idxs(1)).n;
        % For a Laplacian, nnz = n + 2*num_edges, so num_edges = (nnz-n)/2
        num_edges = (results(idxs(1)).nnz - num_nodes) / 2;
        wood_percent_diff = (avg_time_wood - avg_time_eigs)/avg_time_eigs;
        tracemin_percent_diff = (avg_time_tracemin - avg_time_eigs)/avg_time_eigs;
        % Populate summary struct
        benchmark_summary(i).exp_name = base;
        benchmark_summary(i).num_nodes = num_nodes;
        benchmark_summary(i).num_edges = num_edges;
        benchmark_summary(i).avg_time_tracemin = avg_time_tracemin;
        benchmark_summary(i).avg_time_eigs = avg_time_eigs;
        benchmark_summary(i).avg_time_wood = avg_time_wood;
        benchmark_summary(i).wood_percent_diff = wood_percent_diff;
        benchmark_summary(i).tracemin_percent_diff = tracemin_percent_diff;
    end

    % --- Save the results and summary ---
    results_savename = sprintf('benchmark_results_%s.mat', datestr(now, 'yyyymmdd_HHMMSS'));
    fprintf('\nSaving results to %s...\n', results_savename);
    save(results_savename, 'results', 'benchmark_summary');
end

mean_eigs = mean([results(:).time_eigs]);
mean_wood = mean([results(:).time_wood]);



%% --- Analysis and Visualization ---

% Check if the 'results' variable exists and is not empty.
if ~exist('results', 'var') || isempty(results)
    fprintf('No results to analyze.\n');
    return;
end

% 1. Display Results in a Formatted Table
fprintf('\n\n--- Benchmark Results Summary ---\n');
guard_vec_options = results(1).guard_vec_options;
header = sprintf('%-25s | %-8s | ', 'Experiment Name', 'Size (n)');
for gv = guard_vec_options
    header = [header, sprintf('Tracemin (g=%d) | ', gv)];
end
header = [header, sprintf('Eigs (s) | ')];
for gv = guard_vec_options
    header = [header, sprintf('Rel Err (g=%d) | ', gv)];
end
header = [header, sprintf('Rel Err Eigs')];
fprintf('%s\n', header);
fprintf('%s\n', repmat('-', 1, strlength(header)));

for k = 1:length(results)
    line = sprintf('%-25s | %-8d | ', results(k).exp_name, results(k).n);
    for t = results(k).time_tracemin
        line = [line, sprintf('%-15.4f | ', t)];
    end
    line = [line, sprintf('%-15.4f | ', results(k).time_eigs)];
    for e = results(k).err_tracemin
        line = [line, sprintf('%-15.2e | ', e)];
    end
    line = [line, sprintf('%-15.2e', results(k).err_eigs)];
    fprintf('%s\n', line);
end
fprintf('%s\n', repmat('=', 1, strlength(header)));

close all;
% 2. Generate and Save Plots
fprintf('\nGenerating runtime comparison plots...\n');
fig_dir = 'figures'; % Directory to save plots.
if ~isfolder(fig_dir), mkdir(fig_dir); end % Create directory if it doesn't exist.

% Gather the results based on experiment base names.
unique_bases = unique({results.exp_name_base});
for i = 1:length(unique_bases)
    base = unique_bases{i};
    idxs = find(strcmp({results.exp_name_base}, base));
    if isempty(idxs), continue; end

    % Extract data for plotting.
    exp_names = {results(idxs).exp_name};
    times_tracemin_all = cat(1, results(idxs).time_tracemin);
    times_eigs = [results(idxs).time_eigs];
    times_wood = [results(idxs).time_wood];

    guard_vec_options = results(1).guard_vec_options;

    % from each name get the iteration number - this will be used so we can make
    % a line plot
    for j = 1:length(exp_names)
        iter_str = extractAfter(exp_names{j}, 'iter');
        iter_num = str2double(iter_str);
        if isnan(iter_num), iter_num = j; end
        exp_names{j} = sprintf('Iter %d', iter_num);
    end

    % order by iteration number
    [~, order] = sort(cellfun(@(s) sscanf(s, 'Iter %d'), exp_names));
    exp_names = exp_names(order);
    times_tracemin_all = times_tracemin_all(order, :);
    times_eigs = times_eigs(order);
    times_wood = times_wood(order);
    % Create plots comparing the two methods. On the left, we will show the
    % time for each iterate. On the right, we will show the cumulative time.
    figure(i); % Create figure without displaying it.
    iters = 1:length(exp_names);

    subplot(1,2,1);
    hold on;
    for k = 1:length(guard_vec_options)
        plot(iters, times_tracemin_all(:, k), '-o', 'LineWidth', 2, 'DisplayName', sprintf('Tracemin (g=%d)', guard_vec_options(k)));
    end
    plot(iters, times_eigs, '-s', 'LineWidth', 2, 'DisplayName', 'Eigs');
    plot(iters, times_wood, '-s', 'LineWidth', 2, 'DisplayName', 'Ours');

    hold off;
    % set(gca, 'XTick', iters, 'XTickLabel', exp_names, 'XTickLabelRotation', 45);
    xlabel('Experiment Iteration');
    ylabel('Time (seconds)');
    title(sprintf('Runtime Comparison for %s', base), 'Interpreter', 'none');
    legend('Location', 'northwest');
    % grid on;
    ylim([0, max([times_tracemin_all(:); times_eigs(:)]) * 1.2]); % Add some headroom on y-axis.

    subplot(1,2,2);
    hold on;
    for k = 1:length(guard_vec_options)
        cumulative_tracemin = cumsum(times_tracemin_all(:, k));
        plot(iters, cumulative_tracemin, '-o', 'LineWidth', 2, 'DisplayName', sprintf('Cumulative Tracemin (g=%d)', guard_vec_options(k)));
    end
    cumulative_eigs = cumsum(times_eigs);
    plot(iters, cumulative_eigs, '-s', 'LineWidth', 2, 'DisplayName', 'Cumulative Eigs');
    cumulative_wood = cumsum(times_wood);
    plot(iters, cumulative_wood, '-s', 'LineWidth', 2, 'DisplayName', 'Cumulative Wood');
    hold off;
    % set(gca, 'XTick', iters, 'XTickLabel', exp_names, 'XTickLabelRotation', 45);
    xlabel('Experiment Iteration');
    ylabel('Cumulative Time (seconds)');
    title(sprintf('Cumulative Runtime for %s', base), 'Interpreter', 'none');
    % legend('Location', 'NorthWest');
    % grid on;
    % all_cumulative_times = [cumsum(times_tracemin_all, 1); cumsum(times_eigs, 2)'];
    % ylim([0, max(all_cumulative_times(:)) * 1.2]); % Add some headroom on y-axis.

    % Save the plot as a PNG file.
    saveas(gcf, fullfile(fig_dir, sprintf('%s_runtime_comparison.png', base)));
    % close(gcf); % Close the figure to free up memory.
end

fprintf("Saved %d plots to the ''%s'' directory.\n", length(results), fig_dir);