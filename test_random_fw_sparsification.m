clear all, close all;
addpath('fw')
addpath(genpath('utils'))
%% Read File
% n = [100,1000,10000];
ns = 5000;
% es = [0.4, 0.5, 0.6];
es = [ 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95];

set_weights_to_1 = true;

for idx =1:length(es)
    fprintf(es(idx)+"\n")
    G = erdosRenyi(ns, es(idx), 2);
    G.Adj = G.Adj - diag(diag(G.Adj)); % Remove self-loops
    for i = 1:(ns-1)
        % Check if edge (i+1, i) exists and remove it
        % if G.Adj(i+1, i) > 0
        %     G.Adj(i+1, i) = 0;
        % end
        
        % Check if edge (i, i+1) doesn't exist and add it
        if G.Adj(i, i+1) == 0
            G.Adj(i, i+1) = 1; % Assuming weight = 1
        end
    end
    num_nodes=ns;
    num_total_edges = G.ne;
    % create edge_list (mx3) from Adjacency matrix
    [row, col, val] = find(triu(G.Adj)); % Use triu to avoid duplicate edges in undirected graph
    edge_list = [row,col,val];
    edge_list(:, 3) = 1+abs(randn(size(edge_list,1),1)*10); % random weighst, maintain connectivity
    
    if set_weights_to_1
        edge_list(:,3) = 1;
    end
    [min_st_backbone, min_st_lc]= split_mst(edge_list, num_nodes);

    % negate the weights of the odom and lc edges and then use split mst to gat max spanning tree
    max_edge_list = edge_list;
    max_edge_list(:,3) = -max_edge_list(:,3);

    [max_st_backbone, max_st_lc] = split_mst(max_edge_list, num_nodes);
    max_st_backbone(:,3) = -max_st_backbone(:,3);
    max_st_lc(:,3) = -max_st_lc(:,3);
    
    [spectral_backbone, spectral_lc] = find_spectral_backbone(edge_list, num_nodes);
    [spectral_backbone_effR, spectral_lc_effR] = find_spectral_backbone_effR(edge_list, num_nodes);

    parameter_sets_free = {};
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
    
    parameter_sets_spectral_backbone = {};
    parameter_sets_spectral_backbone{end+1}= struct('name', 'Madow Spectral BB', 'rounding', 'madow'); % naieve with 
    
    parameter_sets_spectral_backbone_effR = {};
    parameter_sets_spectral_backbone_effR{end+1}= struct('name', 'MadowSpectralBBeffR', 'rounding', 'madow'); % naieve with 
    pct_min = (num_nodes-1)/ (size(edge_list,1));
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

    fprintf("Running MAC w/ spectral backbone\n")
    results_spect = solve_mac(true, pct_candidates_fixed, spectral_backbone, spectral_lc, num_nodes, parameter_sets_spectral_backbone);
    
    fprintf("Running MAC w/ spectral backbone effR \n")
    results_specteffR = solve_mac(true, pct_candidates_fixed, spectral_backbone_effR, spectral_lc_effR, num_nodes, parameter_sets_spectral_backbone_effR);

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
            plot(pct_candidates_free, f_rounds,'Marker','o',  'DisplayName', name)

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
    for i = 1:length(parameter_sets_spectral_backbone)
            name = parameter_sets_spectral_backbone{i}.name;
            name = matlab.lang.makeValidName(name);
            f_rounds = -[results_spect.(name).f_round];
            max_f_round = max(max_f_round, max(f_rounds));
            figure(1)
            plot(pct_candidates_fixed*(1-pct_min)+pct_min, f_rounds,'Marker','+', 'DisplayName', name)

    end
    for i = 1:length(parameter_sets_spectral_backbone_effR)
            name = parameter_sets_spectral_backbone_effR{i}.name;
            name = matlab.lang.makeValidName(name);
            f_rounds = -[results_specteffR.(name).f_round];
            max_f_round = max(max_f_round, max(f_rounds));
            figure(1)
            plot(pct_candidates_fixed*(1-pct_min)+pct_min, f_rounds,'Marker','+', 'DisplayName', name)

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
    solve_info_name = sprintf('random_graph_info/Random_Graph_%f.2_info.mat', es(idx));
    fig_base_name = sprintf('random_graph_figs/Random_Graph_%f.2', es(idx));

    if set_weights_to_1
        solve_info_name = sprintf('random_graph_info_unweighted/Random_Graph_%f.2_info.mat', es(idx));
        fig_base_name = sprintf('random_graph_figs_unweighted/Random_Graph_%f.2', es(idx));
    end
    save(solve_info_name, 'results_free', 'results_mm', 'results_minst', 'results_maxst','results_mm_wk',...
        'results_spect','results_specteffR')
    figure(1)
    plot(pct_candidates_free, results_free.ufw, 'DisplayName','Dual')
    xline(pct_min, 'r--', 'LineWidth',2, 'DisplayName', 'pct min')
    ylim([-max_f_round/10,max_f_round*1.10])

    fig1=figure(1);
    if set_weights_to_1
        title(sprintf("%.2f Cost vs %% Candidates (unweighted)", es(idx)))
    else
        title(sprintf("%.2f Cost vs %% Candidates", es(idx)))
    end
    legend('Location','southeast')

    savefig(fig1, strcat(fig_base_name,'_Cost_vs_pct.fig'))
    saveas(fig1, strcat(fig_base_name,'_Cost_vs_pct.png'))


end
