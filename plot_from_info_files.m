close all

max_f_round = 0;
% solve_info_path = "mac_sfm_info";
solve_info_path = "mac_pgo_info";

plot_styles = ["o","square", '^', '*','x', '+', "diamond", "pentagram", 'hexagram', '|'];

runs_to_ignore={'OriginalMST', 'OriginalMSTMadow'};

plot_dual_bounds = false;
plot_costs = true;
plot_hist = false;
names_to_capitalize = {'mrclam7', 'tiers'};
for file = dir(fullfile(solve_info_path, '*_info.mat'))'
    colormap jet

    [~, name, ~] = fileparts(file.name);
    data = load(fullfile(solve_info_path, file.name));

    try
    path = extractBefore(name, '_info');
    raw_data = readlines(strcat('data/', path));
    num_edges = nnz(~cellfun(@isempty, raw_data));
    num_nodes = 0;
    for i = 1:length(raw_data)
        if ~isempty(raw_data{i}) 
            edge = split(raw_data{i});
            head = str2double(edge{1})+1; % +1 is to account for 1s indexing
            tail = str2double(edge{2})+1;
            max_pair = max(head,tail);
            num_nodes = max(num_nodes, max_pair);
        end
    end

    catch

        results_free = data.results_free;
        num_edges = size(results_free.xfw{1},1);
        num_nodes = 5000;
    end
    
    % results_set = {'results_free', 'results_mm', 'results_minst', 'results_maxst', 'results_spect', 'results_speceffR'};
    results_set = { 'results_free','results_speceffR'};

    results_free = data.results_free;
    results_mm = data.results_mm;
    results_minst = data.results_minst;
    results_maxst = data.results_maxst;
    results_spect = data.results_spect;
    results_speceffR = data.results_specteffR;

    shared_fields = {'fw_log', 'xfw', 'ufw', 'backbone_unrounded_f', 'backbone_rounded_f', 'f_cost', 'backend_f'};
    if isfield(data, 'results_fixed')
        results_fixed = data.results_fixed;
        results_set{end+1} = 'results_fixed';
    end


    % results_mm_wk = data.results_mm_wk;
    
    if plot_dual_bounds
        figure
        
        c = hot(12);
        colormap(c);
        subplot(2,1,1);
        grid on 
        hold on
        plot(1:length(results_fixed.f_cost), results_fixed.ufw, 'DisplayName', "Fixed")
        plot(1:length(results_free.f_cost), results_free.ufw,'DisplayName', "Free")
        plot(1:length(results_mm.f_cost), results_mm.ufw,'DisplayName', "Mm")
        % plot(1:length(results_mm_wk.f_cost), results_mm_wk.ufw,'DisplayName', "Mm_wk")
    
        plot(1:length(results_minst.f_cost), results_minst.ufw,'DisplayName', "MinST")
        plot(1:length(results_maxst.f_cost), results_maxst.ufw,'DisplayName', "MaxST")
        title("%s Unrounded Cost (Dual)", path) 
        legend
        subplot(2,1,2);
        grid on 
        hold on
        plot(1:length(results_fixed.f_cost), -results_fixed.f_cost, 'DisplayName', "Fixed")
        plot(1:length(results_free.f_cost), -results_free.f_cost,'DisplayName', "Free")
        plot(1:length(results_mm.f_cost), -results_mm.f_cost,'DisplayName', "Mm")
        % plot(1:length(results_mm_wk.f_cost), -results_mm_wk.f_cost,'DisplayName', "Mm_wk")
    
        plot(1:length(results_minst.f_cost), -results_minst.f_cost,'DisplayName', "MinST")
        plot(1:length(results_maxst.f_cost), -results_maxst.f_cost,'DisplayName', "MaxST")
        title("%s Unrounded Cost (Primal)", path)
        legend
    end
    if plot_costs

        % results_set = {results_fixed, results_free, results_mm, results_mm_wk, results_minst, results_maxst};
        % results_set = {'results_fixed', 'results_free', 'results_mm', 'results_minst', 'results_maxst', 'results_speceffR'};

        max_f_round = 0;
        figure
        grid off
        hold on
        n = get(gcf, 'Number');
        numPlotted = 1;
        pct_min = (num_nodes-1) / num_edges;
        all_xrounded = {};
        for i = 1:length(results_set)
            results = eval(results_set{i});
            fields = fieldnames(results);
            names = setdiff(fields, shared_fields);
            names = setdiff(names, runs_to_ignore);

            for j = 1:length(names)
                name = names{j};
                f_rounds = -[results.(name).f_mean];
                f_std = [results.(name).f_std];
                xrounded = results.(name).xrounded;
                max_f_round = max(max_f_round, max(f_rounds));
                nnz_xrounded = [];
                for k = 1:length(xrounded)
                    nnz_xrounded = [nnz_xrounded, nnz(xrounded{k})];
                end
                if contains(results_set{i},"free")
                    nnz_xrounded = nnz_xrounded - round(pct_min*num_edges);
                end
                all_xrounded{end+1} = nnz_xrounded;

                figure(n)
                colors = get(gca, 'ColorOrder');         % Get the current color order
                currentIndex = get(gca, 'ColorOrderIndex'); % Get the index of the next color to use
                nextColor = colors(currentIndex, :);  
                x = linspace(0.0,1.0,length(f_rounds))*(1-pct_min)+pct_min;
                % plot(x, f_rounds, 'Marker', plot_styles(i),'DisplayName', name,'Color',nextColor);
                name = strrep(name,'SpectralBBeffR','EffR');
                shadedErrorBar(x,f_rounds, f_std, 'DisplayName','', 'DisplayName',name,'Marker', plot_styles(i), 'LineWidth',3);
                numPlotted = numPlotted + 1;
            end
        end

        ylim( [-max_f_round/10,max_f_round*1.10])
        path = strrep(path, '_', '-');
        if ismember(lower(path), names_to_capitalize)
            path = upper(path);
        end
        path = capitalizeFirst(path);
        path = strrep(path,'snl','SNL');
        path = strrep(path,'sfm','SFM');
        path = strrep(path,'pgo','PGO');
        path = strrep(path,'All-nclt-sessions','NCLT');

        ylabel("Algebraic Connectivity")
        xlabel("% Edges Added")
        fontsize(gcf, scale=1.5);
        xline(pct_min,'r--', 'DisplayName','Min % edges', 'LineWidth',2.0)
        leg = legend('Location','best', 'FontSize', 12);
        title(leg, sprintf("%s", path))

        axis padded

        % savename = sprintf('mac_pgo_figs/final/%s',path);
        savename = sprintf('final_figures/final_pgo/%s',path);

        saveas(gcf, savename+".jpg")
        savefig(gcf, savename+".fig")

    end
    if plot_hist
        results_set = {'results_fixed', 'results_free', 'results_mm', 'results_minst', 'results_maxst', 'results_spect', 'results_specteffR'};
        % results_set = {results_fixed, results_free, results_mm, results_minst, results_maxst};
        figure
       
        n = get(gcf, 'Number');
        for i = 1:length(results_set)
            subplot(length(results_set),1, i)   
            hold on
            grid on
            results = eval(results_set{i});
            fields = fieldnames(results);
            names = setdiff(fields, shared_fields);
            xfw = results.xfw;
            for j = 1:length(xfw)
                % histogram with color (red), increasing in intensity as j as increases
                color = [j/length(xfw), 0, 0];
                bin_edges = [0.0,0.005, 0.01, 0.05,linspace(0.1,0.9,10),0.95,0.99, 0.995, 1.0];
                % bin_edges = [logspace(log10(0.01),log10(0.4),5), flip(1-logspace(log10(0.01),log10(0.4),5))];

                histogram(xfw{j}, 'BinEdges', bin_edges,  'EdgeColor', color, 'LineWidth', 1.5, 'FaceColor',color);
            end
            title(results_set{i});
        end
         sgtitle(path)
    end
end

function propermsg = capitalizeFirst(impropermsg)
propermsg = strcat(upper(impropermsg(1)),impropermsg(2:end));
end