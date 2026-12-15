function filename = repro_t2_learning()
% REPRO_T2_LEARNING  Tier 2: Fig S5 -- EMPA theory-update time courses per game and level
% (neuron_R1_learning.m @702671c, 2022-09-05: 40 Hz, 60-s levels, sigma = 1 s; output
% neuron_R1_learning.mat). The original queried MongoDB `runs` only to pass the run document to
% get_regressors, which uses nothing but run.run_id once its cache exists; here the cached
% get_regressors files are used directly (TOMOV2023_MONGO=off), so no database is needed.
% Inputs: glm_inputs/get_regressors/get_regressors_subj<S>_run<R>.mat (184 files, 85 MB).
% Cost: ~5 min, 4 GB.
    repro_t2_env({'learning'});
    conn = []; %#ok<NASGU>
    filename = fullfile(get_mat_dir(false), 'neuron_R1_learning.mat');
    frequency = 40;  % Hz
    level_duration = 60;  % min
    sigma = 1 * frequency; % filter std
    EXPT = vgdl_expt;
    clear learning;
    for g = 1:6
        for l = 1:9
            learning(g, l).tcf_stretched = nan(length(EXPT.subject), frequency * level_duration); %#ok<AGROW>
            learning(g, l).tcf_smooth = nan(length(EXPT.subject), frequency * level_duration); %#ok<AGROW>
        end
    end
    for subj_id = 1:length(EXPT.subject)
        for SPM_run_id = 1:length(EXPT.subject(subj_id).functional)
            run_id = get_behavioral_run_id(subj_id, SPM_run_id);
            run = struct('subj_id', num2str(subj_id), 'run_id', run_id);  % REPRO: stands in for the Mongo `runs` document
            regs = get_regressors(subj_id, run, [], true);
            game_ids = unique(regs.game_ids)';
            for g = game_ids
                instance_ids = unique(regs.instance_ids(regs.game_ids == g))';
                for i = instance_ids
                    level = get_level_from_run_and_instance(run_id, i);
                    tcf = regs.theory_change_flag((regs.game_ids == g) & (regs.instance_ids == i));
                    tcf_stretched = imresize(tcf, [frequency * level_duration, 1], 'nearest');
                    tcf_smooth = imgaussfilt(tcf_stretched, sigma);
                    learning(g, level).tcf_stretched(subj_id, :) = tcf_stretched;
                    learning(g, level).tcf_smooth(subj_id, :) = tcf_smooth;
                end
            end
        end
    end
    clear conn;
    save(filename);
end
