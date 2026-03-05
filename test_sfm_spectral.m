clear all, close all;
addpath('fw')
addpath(genpath('utils'))
%% Read File
data_dir = 'data/';

paths = {
    % 'bal-93.txt',...
    % 'Replica-REPoffice1_100.txt',...
    % 'Replica-REPoffice0_100.txt',...
    % 'Replica-REProom1_100.txt',...
    % 'Replica-REProom0_100.txt',...
    % 'bal-392.txt',...
    % 'MipNerf-garden.txt',...
    % 'IMC-gate.txt', ...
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

    [spectral_backbone, spectral_lc] = find_spectral_backbone(edge_list, num_nodes);
    [spectral_backbone_effR, spectral_lc_effR] = find_spectral_backbone_effR(edge_list, num_nodes);

    parameter_sets_spectral_backbone = {};
    parameter_sets_spectral_backbone{end+1}= struct('name', 'Madow Spectral BB', 'rounding', 'madow'); % naieve with 

    parameter_sets_spectral_backbone_effR = {};
    parameter_sets_spectral_backbone_effR{end+1}= struct('name', 'MadowSpectralBBeffR', 'rounding', 'madow'); % naieve with 


    pct_min = (num_nodes-1)/ (size(edge_list,1));
    %% Solve using no fixed edges
    % % pct_candidates_free = [flip(pct_min-logspace(log10(pct_min/50), log10(pct_min-0.1), 2)), linspace(pct_min,1,7)]; 
    % pct_candidates_free = linspace(pct_min,1.0,5);
    % fprintf("Running Free MAC\n")
    % results_free = solve_mac(false, pct_candidates_free, max_st_backbone, max_st_lc, num_nodes, parameter_sets_free);

    %% Solve using fixed edges

    pct_candidates_fixed = linspace(0.0,1.0,5);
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

    solve_info_name = sprintf('mac_sfm_info/%s_info.mat', path);
    fig_base_name = sprintf('mac_sfm_figs/%s', path);

    if set_weights_to_1
        solve_info_name = sprintf('mac_sfm_info_unweighted/%s_info.mat', path);
        fig_base_name = sprintf('mac_sfm_figs_unweighted/%s', path);
    end
    save(solve_info_name, 'results_spect', 'results_specteffR', '-append')
    figure(1)
    xline(pct_min, 'r--', 'LineWidth',2, 'DisplayName', 'pct min')
    ylim([-max_f_round/10,max_f_round*1.10])

    fig1=figure(1);
    if set_weights_to_1
        title(sprintf("%s Cost vs %% Candidates (unweighted)", path))
    else
        title(sprintf("%s Cost vs %% Candidates", path))
    end
    legend('Location','southeast')


end


