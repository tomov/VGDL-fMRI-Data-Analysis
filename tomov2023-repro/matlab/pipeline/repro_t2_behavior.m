function files = repro_t2_behavior(panels, s1a_snapshot)
% REPRO_T2_BEHAVIOR  Tier 2: behavioural scores behind Fig 2C and Fig S1A, without MongoDB.
%
%   files = repro_t2_behavior()                 both panels
%   files = repro_t2_behavior({'2C'})           only show_figure/plot_behavior_{1-11,12-32}_dqn1200.mat
%   files = repro_t2_behavior({'S1A'})          only plot_learning_subj12_ablations2.mat
%   files = repro_t2_behavior({'S1A'}, false)   ... from the complete caches (see below)
%
% The original files were saved by hand from the workspace of the scripts plot_behavior.m (Fig 2C)
% and plot_learning.m (Fig S1A), which have no `save`. This driver runs those scripts unchanged in
% the base workspace (TOMOV2023_MONGO=off: every get_*_scores call hits its cache) and saves the
% workspace under the original names in get_mat_dir():
%   <mat>/show_figure/plot_behavior_1-11_dqn1200.mat    subj 1:11,  agents Human, EMPA (attempt_1_states),
%                                                       DQN, Random (attempt_1_states); games vgfmri3_*
%   <mat>/show_figure/plot_behavior_12-32_dqn1200.mat   subj 12:32, agents Human, EMPA (attempt_3_colors),
%                                                       DQN, Random (attempt_1_states); games vgfmri4_*
%       (selected with TOMOV2023_PLOT_BEHAVIOR, see the REPRO block in plot_behavior.m; the agents were
%       read from the `agents` variable of the hand-saved files). Saved: the whole script workspace,
%       except conn (Mongo handle) and the graphics objects ans/ax. h, hh are figure-handle numbers.
%   <mat>/plot_learning_subj12_ablations2.mat           plot_learning.m as committed (subj 12; Human,
%       EMPA attempt_3_colors, DQN, EMPA ablation_{AGH3,IW,epsgreedy}_attempt_1). Saved: agents, results
%       (the only variables of the hand-saved file).
%       s1a_snapshot (default true): the hand-saved file (2023-01-02 19:39) predates the last
%       ablation_epsgreedy_attempt_1 episodes (vgfmri4_zelda, level 9: 19 episodes, 16 wins) reaching
%       MongoDB; the shipped cache (22:43) contains them. With s1a_snapshot=true those episodes are
%       dropped (TOMOV2023_PLOT_LEARNING_SNAPSHOT=ablations2, REPRO block in plot_learning.m), which
%       reproduces the paper's file exactly; false uses all cached episodes (results(6) then differs
%       in vgfmri4_zelda only, after step 1703, i.e. outside the range plotted in Fig S1A).
%
% Inputs (tier2_model_outputs/, read-only):
%   behavior/caches/  get_{instance,play}_scores_subj<S>_runs1_2_3_4_5_6_.mat (humans; Mongo runs/plays)
%                     get_agent_{level,play}_scores_agent=<A>_subj=<S>_..._tag=<T>.mat (EMPA/Random;
%                     Mongo sim_results); linked into the mat dir (input group 'behavior')
%   behavior/ddqn_reward_histories_25M_eval_1200/<game>_reward_history_fmri_trial<S>.csv  (DDQN
%                     evaluation, 1200-s budget = "dqn1200"); used via TOMOV2023_DQN_REWARD_DIR, which
%                     is set to this directory when unset. DDQN scores are always recomputed from the
%                     CSVs: plot_behavior calls get_dqn_level_scores with do_cache=false, and any
%                     get_dqn25m_play_scores_*_subj=12_* cache in the mat dir is removed before
%                     plot_learning runs (the cache name does not encode the evaluation budget).
% Cost: ~2 min, <4 GB, 1 core.
    if nargin < 1 || isempty(panels), panels = {'2C', 'S1A'}; end
    if ischar(panels), panels = {panels}; end
    if nargin < 2 || isempty(s1a_snapshot), s1a_snapshot = true; end
    if isempty(getenv('TOMOV2023_DQN_REWARD_DIR'))
        setenv('TOMOV2023_DQN_REWARD_DIR', fullfile(repro_config('model_dir'), 'behavior', 'ddqn_reward_histories_25M_eval_1200'));
    end
    clear repro_config;                          % re-read the environment (persistent cfg)
    dqn_dir = repro_config('dqn_reward_dir');
    assert(exist(fullfile(dqn_dir, 'vgfmri3_chase_reward_history_fmri_trial1.csv'), 'file') > 0, ...
        'TOMOV2023_DQN_REWARD_DIR (%s) must directly contain the 25M eval_1200 DDQN CSVs', dqn_dir);
    repro_t2_env({'behavior'});
    set(0, 'DefaultFigureVisible', 'off');
    mat = get_mat_dir(false);
    files = {};

    if ismember('2C', panels)
        if ~exist(fullfile(mat, 'show_figure'), 'dir'), mkdir(fullfile(mat, 'show_figure')); end
        for grp = {'1-11', '12-32'}
            f = fullfile(mat, 'show_figure', sprintf('plot_behavior_%s_dqn1200.mat', grp{1}));
            setenv('TOMOV2023_PLOT_BEHAVIOR', grp{1});
            evalin('base', 'plot_behavior;');    % script: clear all, gather scores, plot
            close all;
            evalin('base', sprintf('clear conn ans ax; save(''%s'');', f));
            evalin('base', 'clear all;');
            setenv('TOMOV2023_PLOT_BEHAVIOR', '');
            fprintf('wrote %s\n', f); files{end + 1} = f; %#ok<AGROW>
        end
    end

    if ismember('S1A', panels)
        stale = dir(fullfile(mat, 'get_dqn25m_play_scores_game=*_subj=12_levels=*.mat'));
        for i = 1:numel(stale), delete(fullfile(stale(i).folder, stale(i).name)); end
        f = fullfile(mat, 'plot_learning_subj12_ablations2.mat');
        if s1a_snapshot, setenv('TOMOV2023_PLOT_LEARNING_SNAPSHOT', 'ablations2'); end
        evalin('base', 'plot_learning;');        % script: clear all, gather play scores, plot
        close all;
        setenv('TOMOV2023_PLOT_LEARNING_SNAPSHOT', '');
        evalin('base', sprintf('save(''%s'', ''agents'', ''results'');', f));
        evalin('base', 'clear all;');
        fprintf('wrote %s\n', f); files{end + 1} = f;
    end
end
