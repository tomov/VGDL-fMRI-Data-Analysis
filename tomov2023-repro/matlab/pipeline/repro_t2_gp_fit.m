function out = repro_t2_gp_fit(subj, preset, game)
% REPRO_T2_GP_FIT  Tier 2, stage 4: per-subject GP encoding fit (fit_gp_CV) with the paper's settings,
% saved under the file name the downstream aggregation / PETH code expects.
%
%   repro_t2_gp_fit(1, 'EMPA_theory')            Fig 3B/C, S3C, S4A-C, 6A
%   repro_t2_gp_fit(1, 'EMPA_theory_Yhat')       Fig 6B/C (Y_hat for gen_PETHs 'GP', gp_fits='2021')
%   repro_t2_gp_fit(1, 'EMPA_theory_Yhat_2022')  Fig S8C/D (gen_PETHs 'GP', Sept-2022 fits)
%   repro_t2_gp_fit(1, 'EMPA_theory_bygame', 'vgfmri3_chase')   Fig S4D-G (one of 6 games)
%   repro_t2_gp_fit(1, 'list')                   print all presets
%
% All fits: glmodel=1 (GLM 1 provides K, W and the game-identity residual-forming matrix R),
% smoothed BOLD, whole-brain masks/mask.nii, fast=1 (sigma=1, no hyperparameter search), CV over
% 3 partitions of 2 runs. The computation is deterministic (no random numbers).
%
% Inputs: <expt_dir>/glmOutput/model1/subjN/SPM.mat (repro_t2_glm(1, N)) + preprocessed BOLD;
%         kernels linked from <model_dir> (hrr_kernels/ncf2021 | cannon_repro, feature_kernels);
%         by-game fits also glm_inputs/game_for_TR.
% Cost:   ~0.5 h, <= 20 GB per whole-brain fit (saveYhat=1: more memory, ~5 GB file); by-game ~0.1 h.
    P = presets();
    if strcmp(preset, 'list'), disp(struct2table(P)); return; end
    i = find(strcmp({P.name}, preset)); assert(numel(i) == 1, 'unknown preset %s', preset); p = P(i);
    if nargin < 3, game = ''; end
    assert(isempty(game) == isempty(strfind(p.name, 'bygame')), 'game argument is required for (only) by-game presets');

    repro_t2_env(p.inputs);
    setenv('TOMOV2023_HRR_KERNEL', p.hrr);  % read by load_HRR_kernel (REPRO switch); '' = cannon_repro
    games = {}; if ~isempty(game), games = {game}; end
    t0 = tic;
    fit_gp_CV(subj, true, 1, 'masks/mask.nii', p.model, p.what, p.project, 1, 0, 1, true, p.saveYhat, [1 2 3], games);
    fprintf('fit_gp_CV subject %d preset %s: %.1f min\n', subj, preset, toc(t0) / 60);
    setenv('TOMOV2023_HRR_KERNEL', '');
    % fit_gp_CV (HEAD) names its output in the 2022 convention; rename to the paper-era name
    games_str = 'all'; if ~isempty(game), games_str = game; end
    hrr_tag = ''; if strcmp(p.hrr, 'ncf2021') && strcmp(p.model, 'EMPA'), hrr_tag = '_hrr=ncf2021'; end  % see fit_gp_CV REPRO
    src = fullfile(get_mat_dir(2), sprintf(['fit_gp_CV_subj=%d_us=1_glm=1_mask=mask_model=%s_%s_nsamples=100_project=%d_norm=1_concat=0_novelty=1' ...
        '_fast=1_saveYhat=%d_parts=123_games=%s%s.mat'], subj, p.model, p.what, p.project, p.saveYhat, games_str, hrr_tag));
    if isempty(game)
        out = fullfile(get_mat_dir(), sprintf(p.out, subj));
    else
        out = fullfile(get_mat_dir(), sprintf(p.out, subj, game));
    end
    if ~strcmp(src, out), movefile(src, out); end
    fprintf('-> %s\n', out);
end

function P = presets()
    % name, model, what, project, saveYhat, HRR kernel generation, input groups, output name (paper era)
    hrr = {'hrr_ncf2021'}; hrr2 = {'hrr_cannon_repro'}; fk = {'feature_kernels'};
    old = 'fit_gp_CV_HRR_subj=%%d_us=1_glm=1_mask=mask_model=%s_nsamples=100_project=%d%s.mat';
    new = 'fit_gp_CV_subj=%%d_us=1_glm=1_mask=mask_model=%s_nsamples=100_project=1_norm=1_concat=0_novelty=1_fast=1_saveYhat=%d_parts=123%s.mat';
    P = struct('name', {}, 'model', {}, 'what', {}, 'project', {}, 'saveYhat', {}, 'hrr', {}, 'inputs', {}, 'out', {}, 'used_for', {});
    for w = {'theory', 'sprite', 'interaction', 'termination'}
        % Oct-2021 fits (fit_gp_CV @657298c), 2021-08 NCF HRR kernels
        P(end+1) = row(['EMPA_' w{1}], 'EMPA', w{1}, 1, 0, 'ncf2021', hrr, sprintf(old, ['EMPA_' w{1}], 1, '_fast=1'), 'Fig 3B/C, S3C, S4A-C, 6A (agg_gp_CV, gp_CV_rois)');
        % Nov-2021 saveYhat fits (fit_gp_CV @14fa24b), same kernels -> Y_hat for gen_PETHs (gp_fits='2021')
        P(end+1) = row(['EMPA_' w{1} '_Yhat'], 'EMPA', w{1}, 1, 1, 'ncf2021', hrr, sprintf(old, ['EMPA_' w{1}], 1, '_norm=1_fast=1_saveYhat=1'), 'Fig 6B/C (theory), S8E/F (components)');
    end
    P(end+1) = row('EMPA_theory_noproject', 'EMPA', 'theory', 0, 0, 'ncf2021', hrr, sprintf(old, 'EMPA_theory', 0, '_norm=1_fast=1_saveYhat=0'), 'Fig S3B');
    P(end+1) = row('game_noproject', 'game', 'all', 0, 0, '', {}, sprintf(old, 'game_all', 0, '_norm=1_fast=1_saveYhat=0'), 'Fig S3A');
    P(end+1) = row('PCA', 'PCA', 'all', 1, 0, '', fk, sprintf(old, 'PCA_all', 1, '_norm=1_fast=1'), 'Fig 3B/C, S4A/B');
    P(end+1) = row('VAE_e1k', 'VAE', '', 1, 0, '', fk, sprintf(new, 'VAE_', 0, '_games=all'), 'Fig 3B/C, S4A/B');
    % Sept-2022 fits: cannon-repro HRR kernels
    P(end+1) = row('EMPA_theory_Yhat_2022', 'EMPA', 'theory', 1, 1, '', hrr2, sprintf(new, 'EMPA_theory', 1, ''), 'Fig S8C/D (gen_PETHs Brodmann / AAL3v1_neuron)');
    % (the paper's by-game EMPA fits were run with saveYhat=1; r_CV does not depend on it, and saving
    %  Y/Y_hat for 192 fits would take ~1 TB, so tier 2 fits with saveYhat=0 -- see repro_t2_gp_rois)
    P(end+1) = row('EMPA_theory_bygame', 'EMPA', 'theory', 1, 0, '', [hrr2 {'game_for_TR'}], sprintf(new, 'EMPA_theory', 0, '_games=%s'), 'Fig S4D-G');
    P(end+1) = row('PCA_bygame', 'PCA', '', 1, 0, '', [fk {'game_for_TR'}], sprintf(new, 'PCA_', 0, '_games=%s'), 'Fig S4D-G');
    P(end+1) = row('VAE_bygame', 'VAE', '', 1, 0, '', [fk {'game_for_TR'}], sprintf(new, 'VAE_', 0, '_games=%s'), 'Fig S4D-G');
    % DDQN (tier 3 kernels: dqn_layers/DQN25M_PCA_subject_kernel_subj=N_sigma_w=1.000_norm=1_comp=100.mat)
    for w = {'all', 'conv1', 'conv2', 'conv3', 'linear1', 'linear2'}
        P(end+1) = row(['DQN25M_PCA_' w{1}], 'DQN25M_PCA', w{1}, 1, 0, '', {}, sprintf(new, ['DQN25M_PCA_' w{1}], 0, '_games=all'), 'Fig 3C, S4A/B (needs tier-3 kernels)');
    end
    P(end+1) = row('DQN25M_PCA_all_bygame', 'DQN25M_PCA', 'all', 1, 0, '', {'game_for_TR'}, sprintf(new, 'DQN25M_PCA_all', 0, '_games=%s'), 'Fig S4D-G (needs tier-3 kernels)');
end

function r = row(name, model, what, project, saveYhat, hrr, inputs, out, used_for)
    r = struct('name', name, 'model', model, 'what', what, 'project', project, 'saveYhat', saveYhat, ...
               'hrr', hrr, 'inputs', {inputs}, 'out', out, 'used_for', used_for);
end
