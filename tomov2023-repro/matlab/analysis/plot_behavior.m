clear all;
close all;

%conn = repro_mongo()
if strcmpi(getenv('TOMOV2023_MONGO'), 'off'), conn = []; else, conn = repro_mongo(), end % REPRO: Mongo off -> every scores function reads its cache
%conn = repro_mongo()
%conn = repro_mongo()

%game_names = get_game_names_ordered(11);
%subj_ids = 1:11;
game_names = get_game_names_ordered(12);
subj_ids = 12:32;
subj_ids = [12];

run_ids = 1:6;
levels = 1:9;

%{
agents(1).name = 'Human';
agents(2).name = 'EMPA';
%agents(2).tag = 'attempt_1_states'; % 1..11
agents(2).tag = 'attempt_3_colors';  % 12..32
agents(3).name = 'DQN';
%agents(3).tag = '';   % 1..11
agents(4).name = 'Random';
agents(4).tag = 'attempt_1_states';
%agents(3).name = 'EMPA';
%agents(3).tag = 'attempt_1_states';
%}

agents(1).name = 'EMPA';
agents(1).tag = 'attempt_3_colors';  % 12..32
agents(2).name = 'EMPA';
agents(2).tag = 'ablation_AGH3_attempt_1';  % 12..32
agents(3).name = 'EMPA';
agents(3).tag = 'ablation_IW_attempt_1';  % 12..32
agents(4).name = 'EMPA';
agents(4).tag = 'ablation_greedy_attempt_1';  % 12..32
agents(5).name = 'EMPA';
agents(5).tag = 'ablation_nodes_attempt_1';  % 12..32
agents(6).name = 'EMPA';
agents(6).tag = 'ablation_lessnodes_attempt_1';  % 12..32

% REPRO: Fig 2C configurations, selected by repro_t2_behavior via TOMOV2023_PLOT_BEHAVIOR
% ('1-11' or '12-32'; agents read from the hand-saved show_figure/plot_behavior_*_dqn1200.mat).
% Unset (default) = the configuration above.
switch getenv('TOMOV2023_PLOT_BEHAVIOR')
    case ''
    case {'1-11', '12-32'}
        clear agents;
        if strcmp(getenv('TOMOV2023_PLOT_BEHAVIOR'), '1-11')
            game_names = get_game_names_ordered(11); subj_ids = 1:11; empa_tag = 'attempt_1_states';
        else
            game_names = get_game_names_ordered(12); subj_ids = 12:32; empa_tag = 'attempt_3_colors';
        end
        agents(1).name = 'Human';
        agents(2).name = 'EMPA';
        agents(2).tag = empa_tag;
        agents(3).name = 'DQN';
        agents(4).name = 'Random';
        agents(4).tag = 'attempt_1_states';
        clear empa_tag;
    otherwise
        error('TOMOV2023_PLOT_BEHAVIOR must be 1-11 or 12-32');
end

%plot_what = 'success_rates'
%plot_what = 'wins'
plot_what = 'success_rates'
plot_whats = {'scores', 'wins', 'success', 'success_rates'};
assert(ismember(plot_what, plot_whats));
y_label = get_plot_what_label(plot_what);

%% gather relevant data in a table

tbl_game_ix = [];
tbl_level = [];
tbl_agent_ix = [];
tbl_subj_id = [];
tbl_scores = [];
tbl_wins = [];
tbl_success = [];
tbl_success_rates = [];

for g = 1:length(game_names)
    game_name = game_names{g};
    game_name
        
    for a = 1:length(agents)
        agent_name = agents(a).name;
        agent_tag = agents(a).tag;
        agent_name

        % count levels that were never played as lost / 0 core / zero success rate (nan -> zero)
        scores{g, a} = zeros(length(subj_ids), length(levels));
        wins{g, a} = zeros(length(subj_ids), length(levels));
        success{g, a} = zeros(length(subj_ids), length(levels));
        success_rates{g, a} = zeros(length(subj_ids), length(levels));
        for s = 1:length(subj_ids)
            subj_id = subj_ids(s);

            if strcmp(agent_name, 'Human')
                [instance_scores, instance_wins, instance_success, instance_success_rates, instance_game_names, instance_levels] = get_instance_scores(conn, subj_id, run_ids, true);
            elseif strcmp(agent_name, 'DQN')
                [instance_scores, instance_wins, instance_success, instance_success_rates, instance_game_names, instance_levels] = get_dqn_level_scores(game_name, subj_id, levels, false);
            else
                [instance_scores, instance_wins, instance_success, instance_success_rates, instance_game_names, instance_levels] = get_agent_level_scores(conn, agent_name, subj_id, levels, agent_tag, true);
            end
            which_instances = strcmp(instance_game_names, game_name);
            %assert(sum(which_instances) >= 6);
            instance_scores = instance_scores(which_instances);
            instance_wins = instance_wins(which_instances);
            instance_success = instance_success(which_instances);
            instance_success_rates = instance_success_rates(which_instances);
            instance_levels = instance_levels(which_instances);

            %assert(length(instance_scores) == length(levels)); -- not true if subject missed runs, e.g. subj 9
            assert(all(ismember(instance_levels, levels)));
            scores{g, a}(s, instance_levels) = instance_scores; % {game, agent}(subject, level) = average score
            wins{g, a}(s, instance_levels) = instance_wins;
            success{g, a}(s, instance_levels) = instance_success;
            success_rates{g, a}(s, instance_levels) = instance_success_rates;

            tbl_game_ix = [tbl_game_ix, g * ones(1, length(instance_levels))];
            tbl_level = [tbl_level, instance_levels];
            tbl_agent_ix = [tbl_agent_ix, a * ones(1, length(instance_levels))];
            tbl_subj_id = [tbl_subj_id, subj_id * ones(1, length(instance_levels))];
            tbl_scores = [tbl_scores, instance_scores];
            tbl_wins = [tbl_wins, instance_wins];
            tbl_success = [tbl_success, instance_success];
            tbl_success_rates = [tbl_success_rates, instance_success_rates];
        end
    end

end

tbl = table(tbl_game_ix, tbl_level, tbl_agent_ix, tbl_subj_id, tbl_scores, tbl_wins, tbl_success, tbl_success_rates, 'VariableNames', {'game', 'level', 'agent', 'subj', 'score', 'win', 'success', 'success_rate'})


%% plot stuff
%

overall_width = 0.6; % width of violin plots for all agents
agent_width = 0.6 / length(agents); % width per agent, / 2 because Violin()
agent_center_offsets = - overall_width / 2 + agent_width * ((1:length(agents)) - 0.5); % center of each violin, for each agent

cmap = colormap(jet(length(agents)));


%% per level 

figure;

for g = 1:length(game_names)
    game_name = game_names{g};

    subplot(2, 3, g);
    hold on;

    for l = 1:length(levels)
        level = levels(l);

        clear ys;
        for a = 1:length(agents)
            s = eval(plot_what);
            s = s{g, a}(:, level);
            Violin(s, l + agent_center_offsets(a), 'ShowMean', true, 'Width', 0.1, 'ViolinColor', cmap(a, :));
            ys{a} = s;
        end

        % significance ***
        p = ranksum(ys{1}, ys{2}); % Mann Whitney U test across subjects
        if isnan(p), p = 1; end
        y = max([max(ys{1}) max(ys{2})]) + 0.5;
        plot(l + [agent_center_offsets(1) agent_center_offsets(2)], [y y], 'color', 'black');
        text(l, y + 0.3 + 0.3 * (p >= 0.05), significance(p), 'HorizontalAlignment', 'center', 'fontsize', 15);
    end

    % dividers
    ax = gca;
    for l = 0:length(levels)
        plot([l + 0.5, l + 0.5], ax.YLim, '--', 'color', [0.3 0.3 0.3]);
    end

    xticks(levels);
    xlabel('level');
    ylabel(y_label);
    title(game_name, 'interpreter', 'none');

    % hacky custom legend
    h = zeros(length(agents), 1);
    for a = 1:length(agents)
        h(a) = plot(NaN, NaN, 'color', cmap(a,:));
    end
    legend(h, {agents.name});

    hold off;
end



%% per game


figure('pos', [370 585 2033 627]) ;

for pw = 1:length(plot_whats)
    plot_what = plot_whats{pw};

    subplot(1, length(plot_whats), pw);

    hold on;

    for g = 1:length(game_names)
        % average across levels for each subject
        clear ys;
        for a = 1:length(agents)
            s = eval(plot_what);
            s = nanmean(s{g, a}, 2); % average across levels
            Violin(s, g + agent_center_offsets(a), 'ShowMean', true, 'Width', 0.1, 'ViolinColor', cmap(a, :));
            ys{a} = s;
        end

        % significance ***
        p = ranksum(ys{1}, ys{2}); % Mann Whitney U test across subjects
        if isnan(p), p = 1; end
        y = max([max(ys{1}) max(ys{2})]) + 0.5;
        plot(g + [agent_center_offsets(1) agent_center_offsets(2)], [y y], 'color', 'black');
        text(g, y + 0.3 + 0.3 * (p >= 0.05), significance(p), 'HorizontalAlignment', 'center', 'fontsize', 15);
    end

    % dividers
    ax = gca;
    for g = 0:length(game_names)
        plot([g + 0.5, g + 0.5], ax.YLim, '--', 'color', [0.3 0.3 0.3]);
    end

    xticks(1:length(game_names));
    xticklabels(game_names);
    set(gca,'TickLabelInterpreter','none');
    xtickangle(30);
    xlabel('game');
    ylabel(plot_what);
    title(sprintf('Subjects %d..%d', min(subj_ids), max(subj_ids)), 'interpreter', 'none');

    % hacky custom legend
    h = zeros(length(agents), 1);
    for a = 1:length(agents)
        h(a) = plot(NaN, NaN, 'color', cmap(a,:));
    end
    legend(h, {agents.name});

    hold off;
end




%% all games

figure('pos', [370 585 2033 627]) ;

for pw = 1:length(plot_whats)
    plot_what = plot_whats{pw};

    subplot(1, length(plot_whats), pw);
    hold on;

    clear ys;
    maxy = 0;
    for a = 1:length(agents)
        s = eval(plot_what);
        clear ss;
        for g = 1:length(game_names)
            ss(:,g) = nanmean(s{g, a}, 2); % average across levels
        end
        s = mean(ss, 2); % and average across games too
        Violin(s, 0 + agent_center_offsets(a), 'ShowMean', true, 'Width', 0.1, 'ViolinColor', cmap(a, :));
        ys{a} = s;
        maxy = max(maxy, max(ys{a}));
    end

    % significance ***
    for a1 = 1:length(agents)
        for a2 = a1+1:length(agents)
            if all(isnan(ys{a1})) || all(isnan(ys{a2}))
                continue
            end
            p = ranksum(ys{a1}, ys{a2}); % Mann Whitney U test across subjects
            if isnan(p), p = 1; end
            maxy = maxy + 0.05;
            y = maxy;
            x = mean([agent_center_offsets(a1) agent_center_offsets(a2)]);
            plot(0 + [agent_center_offsets(a1) agent_center_offsets(a2)], [y y], 'color', 'black');
            text(x, y + 0.01 + 0.0 * (p >= 0.05), significance(p), 'HorizontalAlignment', 'center', 'fontsize', 15);
        end
    end

    ylabel(get_plot_what_label(plot_what));
    set(gca, 'xtick', []);

    % hacky custom legend
    hh = zeros(length(agents), 1);
    for a = 1:length(agents)
        hh(a) = plot(NaN, NaN, 'color', cmap(a,:));
    end
    legend(hh, {agents.name});

    title(sprintf('Subjects %d..%d', min(subj_ids), max(subj_ids)), 'interpreter', 'none');
    hold off;
end


function y_label = get_plot_what_label(plot_what)
    switch (plot_what)
        case 'scores'
            y_label = 'expected payout';
        case 'wins'
            y_label = '# wins / level';
        case 'success'
            y_label = 'solved levels';
        case 'success_rates'
            y_label = 'success rate';
        otherwise
            assert(false);
    end
end
