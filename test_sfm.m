clear all, close all;
addpath('fw')
addpath(genpath('utils'))
%% Read File
data_dir = 'data/';

paths = {
    'bal-93.txt',...
    'Replica-REPoffice1_100.txt',...
    'Replica-REPoffice0_100.txt',...
    'Replica-REProom1_100.txt',...
    'Replica-REProom0_100.txt',...
    'bal-392.txt',...
    'MipNerf-garden.txt',...
    'IMC-gate.txt', ...
    'MipNerf-room.txt', ...
    'TUM-computer-R.txt',...
    'TUM-desk.txt',...
    'MipNerf-kitchen.txt',...
    'TUM-room.txt',...
    'bal-1934.txt',...
    'city10k_snl.txt'
    };


% pct_candidates_sweep = 0.2:0.2:1.0;
% pct_candidates_sweep = [0.0];

% pct_candidates_sweep = [0.1,0.3,0.5,0.56, 0.7,0.8,0.9,1.0];
% pct_candidates_sweep = [0.5,0.7,0.8,1.0];

% pct_candidates_sweep = [0.75];
% pct_candidates_sweep = [0.1,0.97, 0.975,1.0];


set_weights_to_1 = false;

for path_idx =1:length(paths)
    path = paths{path_idx};   
    fprintf(path+"\n")
    raw_data = readlines(strcat(data_dir, path));
    num_edges = nnz(~cellfun(@isempty, raw_data));
    edge_list = zeros(num_edges,3);
    count = 0;
    num_nodes = 0;
    for i = 1:length(raw_data)
        
        if ~isempty(raw_data{i}) 
            count = count + 1;
            edge = split(raw_data{i});
            head = str2double(edge{1})+1; % +1 is to account for 1s indexing
            tail = str2double(edge{2})+1;
            max_pair = max(head,tail);
            num_nodes = max(num_nodes, max_pair);
            weight = str2double(edge{3});
            edge_list(count, 1) = head;
            edge_list(count,2) = tail;
            edge_list(count,3) = weight;
        end
    end
    if set_weights_to_1
        edge_list(:,3) = 1;
    end
    G = graph(edge_list(:,1), edge_list(:,2), edge_list(:,3), num_nodes);
    T = minspantree(G);

    % most_connected_subgraph = mode(conncomp(G));
    % if max(conncomp(G)) ~= 1
    %     edge_list = edge_list(find(conncomp(G)==most_connected_subgraph),:);
    %     G = graph(edge_list(:,1), edge_list(:,2), edge_list(:,3), num_nodes);
    % end
    [min_st_backbone, min_st_lc]= split_mst(edge_list, num_nodes);

    % negate the weights of the odom and lc edges and then use split mst to gat max spanning tree
    negative_edge_list = [edge_list(:,1:2), -1*edge_list(:,3)];
    [max_st_backbone, max_st_lc] = split_mst(negative_edge_list, num_nodes);
    max_st_backbone(:,3) = -max_st_backbone(:,3);
    max_st_lc(:,3) = -max_st_lc(:,3);
    


    results_free = struct();
    parameter_sets_free = {};

   
    parameter_sets_free{end+1}= struct('name', 'OriginalMSTMadow', 'rounding', 'mst_madow','use_original_weight_mst', true); % naieve with krylove (eigs) solver
    parameter_sets_free{end+1}= struct('name', 'MSTMadow', 'rounding', 'mst_madow'); % naieve with krylove (eigs) solver
    parameter_sets_free{end+1}= struct('name', 'OriginalMST', 'rounding', 'mst','use_original_weight_mst', true); % naieve with krylove (eigs) solver
    parameter_sets_free{end+1}= struct('name', 'MST', 'rounding', 'mst'); % naieve with krylove (eigs) solver

    parameter_sets_maxst = {};
    parameter_sets_maxst{end+1}= struct('name', 'Madow MaxST', 'rounding', 'madow'); % naieve with krylove (eigs) solver
    % parameter_sets_maxst{end+1}= struct('name', 'Nearest MaxST', 'rounding', 'nearest'); % naieve with krylove (eigs) solver

    parameter_sets_minst = {};
    parameter_sets_minst{end+1}= struct('name', 'Madow MinST', 'rounding', 'madow'); % naieve with krylove (eigs) solver
    % parameter_sets_minst{end+1}= struct('name', 'Nearest MinST', 'rounding', 'nearest'); % naieve with krylove (eigs) solver

    parameter_sets_mm = {};
    parameter_sets_mm{end+1}= struct('name', 'Madow M&M', 'rounding', 'madow'); % naieve with krylove (eigs) solver
    
    parameter_sets_mm_wk = {};
    parameter_sets_mm_wk{end+1}= struct('name', 'Madow M&M w/k', 'rounding', 'madow'); % naieve with 
    % parameter_sets_mm{end+1}= struct('name', 'Nearest M&M', 'rounding', 'nearest'); % naieve with krylove (eigs) solver

    
    pct_min = (num_nodes-1)/ (size(max_st_backbone,1) + size(max_st_lc,1));
    %% Solve using no fixed edges
    % pct_candidates_free = [flip(pct_min-logspace(log10(pct_min/50), log10(pct_min-0.1), 2)), linspace(pct_min,1,7)]; 
    pct_candidates_free = linspace(pct_min,1.0,5);
    fprintf("Running Free MAC\n")
    results_free = solve_mac(false, pct_candidates_free, max_st_backbone, max_st_lc, num_nodes, parameter_sets_free);

    %% Solve using fixed edges
    pct_candidates_mm = linspace(0.0,1.0,5);
    fprintf("Running MAC&MAC\n")
    results_mm = solve_mac_mac(false, pct_candidates_mm, max_st_backbone, max_st_lc, num_nodes, parameter_sets_mm);
    results_mm_wk = solve_mac_mac(true, pct_candidates_mm, max_st_backbone, max_st_lc, num_nodes, parameter_sets_mm_wk);

    pct_candidates_fixed = linspace(0.0,1.0,5);
    fprintf("Running MAC w/ maxst backbone\n")
    results_maxst = solve_mac(true, pct_candidates_fixed, max_st_backbone, max_st_lc, num_nodes, parameter_sets_maxst);

    fprintf("Running MAC w/ minst backbone\n")
    results_minst = solve_mac(true, pct_candidates_fixed, min_st_backbone, min_st_lc, num_nodes, parameter_sets_minst);


    colors = ["r","b"];


    %% Plot
    close all
    figure(1)
    grid on 
    hold on

    max_f_round = 0;
    for i = 1:length(parameter_sets_free)
            name = parameter_sets_free{i}.name;
            name = matlab.lang.makeValidName(name);
            f_rounds = -[results_free.(name).f_round];
            max_f_round = max(max_f_round, max(f_rounds));

            figure(1)
            plot(pct_candidates_free, f_rounds,'Marker','o',   'DisplayName', name)

    end

    for i = 1:length(parameter_sets_maxst)
        name = parameter_sets_maxst{i}.name;
        name = matlab.lang.makeValidName(name);
        f_rounds = -[results_maxst.(name).f_round];
        max_f_round = max(max_f_round, max(f_rounds));
        figure(1)
        plot(pct_candidates_fixed*(1-pct_min)+pct_min, f_rounds, 'Marker','*','DisplayName', name)

    end
    for i = 1:length(parameter_sets_minst)
            name = parameter_sets_minst{i}.name;
            name = matlab.lang.makeValidName(name);
            f_rounds = -[results_minst.(name).f_round];
            max_f_round = max(max_f_round, max(f_rounds));
            figure(1)
            plot(pct_candidates_fixed*(1-pct_min)+pct_min, f_rounds,'Marker','.',  'DisplayName', name)

    end
    for i = 1:length(parameter_sets_mm)
            name = parameter_sets_mm{i}.name;
            name = matlab.lang.makeValidName(name);
            f_rounds = -[results_mm.(name).f_round];
            max_f_round = max(max_f_round, max(f_rounds));

            figure(1)

            plot(pct_candidates_mm*(1-pct_min)+pct_min, f_rounds, 'Marker','x','DisplayName', name)
    end
    for i = 1:length(parameter_sets_mm_wk)
            name = parameter_sets_mm_wk{i}.name;
            name = matlab.lang.makeValidName(name);
            f_rounds = -[results_mm_wk.(name).f_round];
            max_f_round = max(max_f_round, max(f_rounds));

            figure(1)

            plot(pct_candidates_mm*(1-pct_min)+pct_min, f_rounds, 'Marker',"square",'DisplayName', name)
    end 
    solve_info_name = sprintf('mac_sfm_info/%s_info.mat', path);
    fig_base_name = sprintf('mac_sfm_figs/%s', path);

    if set_weights_to_1
        solve_info_name = sprintf('mac_sfm_info_unweighted/%s_info.mat', path);
        fig_base_name = sprintf('mac_sfm_figs_unweighted/%s', path);
    end
    save(solve_info_name, 'results_free', 'results_mm', 'results_minst', 'results_maxst', 'results_mm_wk')
    figure(1)
    plot(pct_candidates_free, results_free.ufw, 'DisplayName','Dual')
    xline(pct_min, 'r--', 'LineWidth',2, 'DisplayName', 'pct min')
    ylim([-max_f_round/10,max_f_round*1.10])

    fig1=figure(1);
    if set_weights_to_1
        title(sprintf("%s Cost vs %% Candidates (unweighted)", path))
    else
        title(sprintf("%s Cost vs %% Candidates", path))
    end
    legend('Location','southeast')

    savefig(fig1, strcat(fig_base_name,'_Cost_vs_pct.fig'))
    saveas(fig1, strcat(fig_base_name,'_Cost_vs_pct.png'))


end


