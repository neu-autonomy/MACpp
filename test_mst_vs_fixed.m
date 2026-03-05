        clear all, close all;
addpath('fw')
addpath(genpath('utils'))
%% Read File
data_dir = 'data/';
% paths = { 'plaza2', 'city10000', 'intel', 'grid3D','input_INTEL',  'single_drone', 'tiers'};
% paths = {'plaza1', 'mrclam7', 'all_nclt_sessions'};
% paths = {'ais2klinik', 'sphere2500'};
% paths = {'sphere2500'};
% paths = {'single_drone'};
% paths = { 'ais2klinik', ...
%          'all_nclt_sessions', ...
%          'city10000', ...
%          'grid3D', ...
%          'input_INTEL',  ...
%          'intel', ...
%          'mrclam7',...
%          'plaza1', ...
%          'plaza2',...
%          'single_drone',...
%          'sphere2500',...
%          'tiers'
         % };
paths = { 
    'MIT_snl', ...
         'intel_snl', ...
         'M3500_snl', ...
         'city10k_snl', ...
         'torus3D_snl',...
         'sphere2500_snl',...
         'grid3D_snl',...
         'smallGrid3D_snl',...
         'parking-garage_snl',...
        'all_nclt_sessions', ...
        'ais2klinik', ...
         'city10000', ...
         'grid3D', ...
         'input_INTEL',  ...
         'intel', ...
         'mrclam7',...
         'plaza1', ...
         'plaza2',...
         'sphere2500',...
         'tiers',...
          'single_drone'
         };
paths = {
    'M3500'
};
% paths = {'bal-93.txt',...
%     'Replica-REPoffice0.txt',...
%     'TUM-room.txt',...
%     'TUM-desk.txt',...
%     'TUM-computer-T.txt',...
%     'TUM-computer-R.txt',...
%     'Replica-REProom1_100.txt',...
%     'Replica-REProom1.txt',...
%     'Replica-REProom0_100.txt',...
%     'Replica-REProom0.txt',...
%     'Replica-REPoffice1_100.txt',...
%     'Replica-REPoffice1.txt',...
%     'Replica-REPoffice0_100.txt',...
%     'MipNerf-room.txt',...
%     'MipNerf-kitchen.txt',...
%     'MipNerf-garden.txt',...
%     'IMC-temple.txt',...
%     'IMC-rome.txt',...
%     'IMC-gate.txt',...
%     'bal-392.txt',...
%     'bal-1934.txt'
    % };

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
    [odom_edges, lc_edges, num_nodes] = read_edge_file(strcat(data_dir, path));
    if set_weights_to_1
        odom_edges(:,3) = 1;
        lc_edges(:,3) = 1;
    end
    edge_list=[odom_edges; lc_edges];
    % G = graph(edge_list(:,1), edge_list(:,2), edge_list(:,3), num_nodes);
    % most_connected_subgraph = mode(conncomp(G));
    % if max(conncomp(G)) ~= 1
    %     edge_list = edge_list(find(conncomp(G)==most_connected_subgraph),:);
    %     G = graph(edge_list(:,1), edge_list(:,2), edge_list(:,3), num_nodes);
    % end
    [min_st_backbone, min_st_lc]= split_mst([odom_edges; lc_edges], num_nodes);

    % negate the weights of the odom and lc edges and then use split mst to gat max spanning tree
    max_odom_edges = odom_edges;
    max_odom_edges(:,3) = -max_odom_edges(:,3);
    max_lc_edges = lc_edges;
    max_lc_edges(:,3) = -max_lc_edges(:,3);

    [max_st_backbone, max_st_lc] = split_mst([max_odom_edges; max_lc_edges], num_nodes);
    max_st_backbone(:,3) = -max_st_backbone(:,3);
    max_st_lc(:,3) = -max_st_lc(:,3);
    
    [spectral_backbone, spectral_lc] = find_spectral_backbone([odom_edges; lc_edges], num_nodes);
    [spectral_backbone_effR, spectral_lc_effR] = find_spectral_backbone_effR([odom_edges; lc_edges], num_nodes, true, true);

    parameter_sets_free = {};

    parameter_sets_free{end+1}= struct('name', 'OriginalMSTMadow', 'rounding', 'mst_madow','use_original_weight_mst', true); % naieve with krylove (eigs) solver
    parameter_sets_free{end+1}= struct('name', 'MSTMadow', 'rounding', 'mst_madow'); % naieve with krylove (eigs) solver
    parameter_sets_free{end+1}= struct('name', 'OriginalMST', 'rounding', 'mst','use_original_weight_mst', true); % naieve with krylove (eigs) solver
    parameter_sets_free{end+1}= struct('name', 'MST', 'rounding', 'mst'); % naieve with krylove (eigs) solver


    parameter_sets_fixed = {};
    parameter_sets_fixed{end+1}= struct('name', 'Madow Fixed', 'rounding', 'madow'); % naieve with krylove (eigs) solver
    % parameter_sets_fixed{end+1}= struct('name', 'Nearest Fixed', 'rounding', 'nearest'); % naieve with krylove (eigs) solver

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
    pct_min = (num_nodes-1)/ (size(lc_edges,1) + size(odom_edges,1));
    %% Solve using no fixed edges
    % pct_candidates_free = [flip(pct_min-logspace(log10(pct_min/50), log10(pct_min-0.1), 2)), linspace(pct_min,1,7)]; 
    pct_candidates_free = linspace(pct_min,1.0,10);
    fprintf("Running Free MAC\n")
    results_free = solve_mac(false, pct_candidates_free, odom_edges, lc_edges, num_nodes, parameter_sets_free);


    %% Solve using  M&M
    pct_candidates_mm = linspace(0.0,1.0,10);
    fprintf("Running MAC&MAC\n")
    results_mm = solve_mac_mac(false, pct_candidates_mm, odom_edges, lc_edges, num_nodes, parameter_sets_mm);
    results_mm_wk = solve_mac_mac(true, pct_candidates_mm, odom_edges, lc_edges, num_nodes, parameter_sets_mm_wk);

    %% Solve using Fixed
    pct_candidates_fixed = linspace(0.0,1.0,10);
    fprintf("Running MAC w/ odom backbone\n")
    results_fixed = solve_mac(true, pct_candidates_fixed, odom_edges, lc_edges, num_nodes, parameter_sets_fixed);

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
            f_rounds = -[results_free.(name).f_mean];
            max_f_round = max(max_f_round, max(f_rounds));

            figure(1)
            plot(pct_candidates_free, f_rounds, 'Marker','o', 'DisplayName', name)

    end
    for i = 1:length(parameter_sets_fixed)
            name = parameter_sets_fixed{i}.name;
            name = matlab.lang.makeValidName(name);
            f_rounds = -[results_fixed.(name).f_mean];
            max_f_round = max(max_f_round, max(f_rounds));
            figure(1)
            plot(pct_candidates_fixed*(1-pct_min)+pct_min, f_rounds, 'Marker','+', 'DisplayName', name)

    end
    for i = 1:length(parameter_sets_maxst)
        name = parameter_sets_maxst{i}.name;
        name = matlab.lang.makeValidName(name);
        f_rounds = -[results_maxst.(name).f_mean];
        max_f_round = max(max_f_round, max(f_rounds));
        figure(1)
        plot(pct_candidates_fixed*(1-pct_min)+pct_min, f_rounds, 'Marker','+','DisplayName', name)

    end
    for i = 1:length(parameter_sets_minst)
            name = parameter_sets_minst{i}.name;
            name = matlab.lang.makeValidName(name);
            f_rounds = -[results_minst.(name).f_mean];
            max_f_round = max(max_f_round, max(f_rounds));
            figure(1)
            plot(pct_candidates_fixed*(1-pct_min)+pct_min, f_rounds,'Marker','+', 'DisplayName', name)

    end
    for i = 1:length(parameter_sets_spectral_backbone)
            name = parameter_sets_spectral_backbone{i}.name;
            name = matlab.lang.makeValidName(name);
            f_rounds = -[results_spect.(name).f_mean];
            max_f_round = max(max_f_round, max(f_rounds));
            figure(1)
            plot(pct_candidates_fixed*(1-pct_min)+pct_min, f_rounds,'Marker','+', 'DisplayName', name)

    end
    for i = 1:length(parameter_sets_spectral_backbone_effR)
            name = parameter_sets_spectral_backbone_effR{i}.name;
            name = matlab.lang.makeValidName(name);
            f_rounds = -[results_specteffR.(name).f_mean];
            max_f_round = max(max_f_round, max(f_rounds));
            figure(1)
            plot(pct_candidates_fixed*(1-pct_min)+pct_min, f_rounds,'Marker','+', 'DisplayName', name)

    end
    for i = 1:length(parameter_sets_mm)
            name = parameter_sets_mm{i}.name;
            name = matlab.lang.makeValidName(name);
            f_rounds = -[results_mm.(name).f_mean];
            max_f_round = max(max_f_round, max(f_rounds));

            figure(1)

            plot(pct_candidates_mm*(1-pct_min)+pct_min, f_rounds, 'Marker','x','DisplayName', name)
    end
    for i = 1:length(parameter_sets_mm_wk)
            name = parameter_sets_mm_wk{i}.name;
            name = matlab.lang.makeValidName(name);
            f_rounds = -[results_mm_wk.(name).f_mean];
            max_f_round = max(max_f_round, max(f_rounds));

            figure(1)

            plot(pct_candidates_mm*(1-pct_min)+pct_min, f_rounds, 'Marker',"square",'DisplayName', name)
    end
    solve_info_name = sprintf('mac_pgo_info/%s_info.mat', path);
    fig_base_name = sprintf('mac_pgo_figs/%s', path);

    if set_weights_to_1
        solve_info_name = sprintf('mac_pgo_info_unweighted/%s_info.mat', path);
        fig_base_name = sprintf('mac_pgo_figs_unweighted/%s', path);
    end
    save(solve_info_name, 'results_fixed', 'results_free', 'results_mm', 'results_minst', 'results_maxst','results_mm_wk', 'results_spect', 'results_specteffR')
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
