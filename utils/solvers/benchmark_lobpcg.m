% BENCHMARK_LOBPCG.M
% 
% This script benchmarks the performance of the LOBPCG algorithm against
% MATLAB's built-in `eigs` function for computing the Fiedler vector of a
% graph Laplacian. It sweeps over different block sizes for the initial
% eigenvector guess in LOBPCG.
% 
% The script performs the following steps:
% 1.  **Benchmark Control**: Checks if a recent benchmark result file exists.
%     If so, it prompts the user to either re-run the benchmark or load
%     the existing results.
% 2.  **Run Benchmark**: If a new benchmark is requested, it iterates through
%     a directory of .mat files, each containing one or more graph Laplacians.
%     For each Laplacian, it computes the second smallest eigenvalue (Fiedler
%     value) using both `lobpcg` (with different block sizes) and `eigs`.
%     It records the execution time and relative error for each method.
% 3.  **Save Results**: The results (timings, errors, matrix sizes) are saved
%     to a new .mat file with a timestamp.
% 4.  **Analysis and Visualization**:
%     a.  Displays a formatted table summarizing the benchmark results.
%     b.  Generates and saves plots comparing the runtimes of the
%         methods for each individual experiment.
% 
% -------------------------------------------------------------------------

% Clear workspace, close all figures, and clear command window
clc; clear all; close all;
global R p n

% --- Benchmark Control ---

% Flag to determine whether to re-run the benchmark. Default is true.
rerun_benchmark = true;
% Placeholder for the name of the latest results file found.
latest_results_file = '';

% Check for existing benchmark result files in the current directory.
% Files are expected to be named 'benchmark_lobpcg_results_*.mat'.
dir_content = dir('benchmark_lobpcg_results_*.mat');
if ~isempty(dir_content)
    % Sort files by date to find the most recent one.
    [~,idx] = sort([dir_content.datenum],'descend');
    latest_results_file = dir_content(idx(1)).name;

    % Prompt the user to decide whether to re-run the benchmark or use existing data.
    prompt = sprintf('Latest results file found (%s). Re-run benchmark? (Y/N) [N]: ', latest_results_file);
    str = input(prompt, 's');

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
            n = size(L,1);
            fprintf('  Running benchmark for: %s (n=%d)\n', exp_name, n);

            % --- Solver Execution and Timing ---
            
            % Define the different block sizes to test.
            block_size_options = [2, 5, 10, 15];
            num_options = length(block_size_options);
            
            % Initialize storage for lobpcg results.
            time_lobpcg = NaN(1, num_options);
            err_lobpcg = NaN(1, num_options);
            sigma_lobpcg = NaN(1, num_options);

            % Setup preconditioner
            alpha = 1e-6;
            L_reg = L + alpha * speye(n);
            p = amd(L_reg)' ;
            R = chol(L_reg(p,p));
            preconditioner = 'precond';

            % Benchmark `lobpcg` for each block size option.
            for k = 1:num_options
                block_size = block_size_options(k);
                X0 = randn(n, block_size); % Initial guess for the eigenvectors.
                try
                    tic;
                    [X_blopex, lambda_blopex] = lobpcg(X0, L, [], preconditioner, 1e-6, 200);
                    time_lobpcg(k) = toc;
                    % The eigenvalues are returned in lambda. The second smallest is the Fiedler value.
                    fiedler_val_blopex = lambda_blopex(2);
                    sigma_lobpcg(k) = fiedler_val_blopex;
                    err_lobpcg(k) = abs(fiedler_val_blopex - fiedler_val_gt) / abs(fiedler_val_gt);
                catch ME
                    fprintf('    ERROR running lobpcg with block size %d: %s\n', block_size, ME.message);
                    % Values will remain NaN.
                end
            end

            % 2. Benchmark MATLAB's `eigs`.
            try
                tic; % Start timer.
                eigs_opts.isreal = true; % Hint that the matrix is real.
                [~, e_vals] = eigs(L, 2, 'smallestabs', eigs_opts);
                time_eigs = toc; % Stop timer.
                s_eigs = e_vals(2,2); % The second smallest eigenvalue.
                % Calculate the relative error.
                err_eigs = abs(s_eigs - fiedler_val_gt) / abs(fiedler_val_gt);
            catch ME
                fprintf('    ERROR running eigs: %s\n', ME.message);
                time_eigs=NaN; s_eigs=NaN; err_eigs=NaN; % Record failure.
            end

            % Store results for the current experiment.
            results(result_idx).exp_name_base = exp_name_base;
            results(result_idx).exp_name = exp_name;
            results(result_idx).n = n;
            results(result_idx).time_lobpcg = time_lobpcg;
            results(result_idx).sigma_lobpcg = sigma_lobpcg;
            results(result_idx).err_lobpcg = err_lobpcg;
            results(result_idx).block_size_options = block_size_options;
            results(result_idx).time_eigs = time_eigs;
            results(result_idx).sigma_eigs = s_eigs;
            results(result_idx).err_eigs = err_eigs;
        end
    end

    % --- Save the results ---
    results_savename = sprintf('benchmark_lobpcg_results_%s.mat', datestr(now, 'yyyymmdd_HHMMSS'));
    fprintf('\nSaving results to %s...\n', results_savename);
    save(results_savename, 'results');
end

%%
% --- Analysis and Visualization ---

% Check if the 'results' variable exists and is not empty.
if ~exist('results', 'var') || isempty(results)
    fprintf('No results to analyze.\n');
    return;
end

% 1. Display Results in a Formatted Table
fprintf('\n\n--- Benchmark Results Summary ---\n');
block_size_options = results(1).block_size_options;
header = sprintf('%-25s | %-8s | ', 'Experiment Name', 'Size (n)');
for bs = block_size_options
    header = [header, sprintf('LOBPCG (b=%d)  | ', bs)];
end
header = [header, sprintf('Eigs (s)      | ')];
for bs = block_size_options
    header = [header, sprintf('Rel Err (b=%d) | ', bs)];
end
header = [header, sprintf('Rel Err Eigs')];
fprintf('%s\n', header);
fprintf('%s\n', repmat('-', 1, strlength(header)));

for k = 1:length(results)
    line = sprintf('%-25s | %-8d | ', results(k).exp_name, results(k).n);
    for t = results(k).time_lobpcg
        line = [line, sprintf('%-15.4f | ', t)];
    end
    line = [line, sprintf('%-15.4f | ', results(k).time_eigs)];
    for e = results(k).err_lobpcg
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
    times_lobpcg_all = cat(1, results(idxs).time_lobpcg);
    times_eigs = [results(idxs).time_eigs];
    block_size_options = results(1).block_size_options;

    for j = 1:length(exp_names)
        iter_str = extractAfter(exp_names{j}, 'iter');
        iter_num = str2double(iter_str);
        if isnan(iter_num), iter_num = j; end
        exp_names{j} = sprintf('Iter %d', iter_num);
    end

    % order by iteration number
    [~, order] = sort(cellfun(@(s) sscanf(s, 'Iter %d'), exp_names));
    exp_names = exp_names(order);
    times_lobpcg_all = times_lobpcg_all(order, :);
    times_eigs = times_eigs(order);

    figure(i);
    iters = 1:length(exp_names);

    subplot(1,2,1);
    hold on;
    for k = 1:length(block_size_options)
        plot(iters, times_lobpcg_all(:, k), '-o', 'LineWidth', 2, 'DisplayName', sprintf('LOBPCG (b=%d)', block_size_options(k)));
    end
    plot(iters, times_eigs, '-s', 'LineWidth', 2, 'DisplayName', 'Eigs');
    hold off;
    set(gca, 'XTick', iters, 'XTickLabel', exp_names, 'XTickLabelRotation', 45);
    xlabel('Experiment Iteration');
    ylabel('Time (seconds)');
    title(sprintf('Runtime Comparison for %s', base), 'Interpreter', 'none');
    legend('Location', 'NorthWest');
    grid on;
    ylim([0, max([times_lobpcg_all(:); times_eigs(:)]) * 1.2]);

    subplot(1,2,2);
    hold on;
    for k = 1:length(block_size_options)
        cumulative_lobpcg = cumsum(times_lobpcg_all(:, k));
        plot(iters, cumulative_lobpcg, '-o', 'LineWidth', 2, 'DisplayName', sprintf('Cumulative LOBPCG (b=%d)', block_size_options(k)));
    end
    cumulative_eigs = cumsum(times_eigs);
    plot(iters, cumulative_eigs, '-s', 'LineWidth', 2, 'DisplayName', 'Cumulative Eigs');
    hold off;
    set(gca, 'XTick', iters, 'XTickLabel', exp_names, 'XTickLabelRotation', 45);
    xlabel('Experiment Iteration');
    ylabel('Cumulative Time (seconds)');
    title(sprintf('Cumulative Runtime for %s', base), 'Interpreter', 'none');
    legend('Location', 'NorthWest');
    grid on;

    saveas(gcf, fullfile(fig_dir, sprintf('%s_lobpcg_runtime_comparison.png', base)));
end

fprintf("Saved %d plots to the ''%s'' directory.\n", length(unique_bases), fig_dir);
