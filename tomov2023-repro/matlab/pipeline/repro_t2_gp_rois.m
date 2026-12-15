function agg_filename = repro_t2_gp_rois(variant, atlas, subjects)
% REPRO_T2_GP_ROIS  Tier 2, stage 6: fraction of significant GP-encoding voxels per anatomical ROI
% (gp_CV_rois.m / gp_CV_rois_by_game.m), with the paper's regressor sets.
%
%   repro_t2_gp_rois('neuron', 'AAL2_GP_EMPA2')          -> gp_CV_rois_alpha=0.050_atlas=AAL2_GP_EMPA2_neuron.mat (3C, S4A)
%   repro_t2_gp_rois('neuron', 'AAL2_GP_EMPA2_grouped')  -> ..._grouped_neuron.mat (S4B; S4C uses its EMPA columns)
%   repro_t2_gp_rois('by_game', 'AAL2_GP_EMPA2_grouped') -> gp_CV_rois_by_game_..._grouped_project=1_neuron.mat (S4D-G)
%   repro_t2_gp_rois('approachavoid', 'AAL2_GP_EMPA2_grouped') -> ..._grouped_neuron_approachavoid.mat (S4H)
%   repro_t2_gp_rois('s4c', 'AAL2_GP_EMPA2_grouped')     -> ..._grouped_25M_e1k.mat (S4C; old DDQN columns from tier 1)
%
% 'neuron' = gp_CV_rois.m @d64d214 ("THIS IS IT" block, 13 regressors); 'by_game' = gp_CV_rois_by_game.m
% (HEAD); 'approachavoid' = gp_CV_rois.m @HEAD. The computation below is copied verbatim.
% A regressor whose per-subject fits are absent can be taken from the rs matrix of its group
% aggregate (agg_gp_CV saves rs(s,:) = mean(r_CV,1), the only quantity fs/rs/zs depend on); lmes/bics
% are then NaN (they are not used by any figure). This is how the DDQN-PCA and approach-avoid columns
% are produced when the tier-3 kernels have not been regenerated.
% Cost: ~20-40 min, ~8 GB (13 x 32 fits of 37 MB).
    if nargin < 3 || isempty(subjects), subjects = 1:32; end
    g = {}; if exist(fullfile(repro_config('model_dir'), 'gp_fits'), 'dir'), g = {'gp_fits'}; end
    repro_t2_env(g);   % + shipped fallback aggregates (DDQN-PCA, approach-avoid, ...) when present
    EXPT = vgdl_expt();
    alpha = 0.05;
    m0 = get_mat_dir(); f21 = 'fit_gp_CV_HRR_subj=%d_us=1_glm=1_mask=mask_model=';
    f22 = 'fit_gp_CV_subj=%d_us=1_glm=1_mask=mask_model='; t22 = '_nsamples=100_project=1_norm=1_concat=0_novelty=1_fast=1_saveYhat=0_parts=123';
    a22 = 'agg_gp_CV_us=1_glm=1_model=';
    switch variant
        case 'neuron'
            agg_filename = fullfile(m0, sprintf('gp_CV_rois_alpha=%.3f_atlas=%s_neuron.mat', alpha, atlas));
            regressor_names = {'theory', 'sprite', 'interaction', 'termination', 'DQN', 'conv1', 'conv2', 'conv3', 'linear1', 'linear2', 'PCA', 'VAE', 'game'};
            src = cell(1, 13); fb = cell(1, 13);
            for i = 1:4, src{i} = [f21 'EMPA_' regressor_names{i} '_nsamples=100_project=1_fast=1.mat']; end
            dq = {'all', 'conv1', 'conv2', 'conv3', 'linear1', 'linear2'};
            % DDQN-PCA per-subject fits need tier-3 kernels. Without them, the DDQN columns are copied from
            % the shipped tier-1 ROI file of the same name: the shipped DDQN-PCA aggregates (fb) reproduce
            % only 4 of the 6 columns (all and linear1 differ; the paper's ROI file was computed from fits
            % that were not archived), so they are the fallback only if the tier-1 file is absent.
            cfg = repro_config(); fbcol = cell(1, 13);
            t1roi = fullfile(cfg.dataset, 'derivatives', 'tomov2023repro', 'tier1_figure_source', ...
                             sprintf('gp_CV_rois_alpha=%.3f_atlas=%s_neuron.mat', alpha, atlas));
            for i = 1:6
                src{4+i} = [f22 'DQN25M_PCA_' dq{i} t22 '_games=all.mat'];
                fb{4+i} = [a22 'DQN25M_PCA_' dq{i} '_nsamples=100_project=1_norm=1_concat=0_novelty=1_fast=1_parts=123.mat'];
                if exist(t1roi, 'file'), fbcol{4+i} = t1roi; end
            end
            src{11} = [f21 'PCA_all_nsamples=100_project=1_norm=1_fast=1.mat'];
            src{12} = [f22 'VAE_' t22 '_games=all.mat'];  % e1k
            fb{12} = [a22 'VAE_e1k__nsamples=100_project=1_norm=1_concat=0_novelty=1_fast=1.mat'];
            src{13} = [f22 'game_' t22 '.mat'];
            fb{13} = [a22 'game__nsamples=100_project=1_norm=1_concat=0_novelty=1_fast=1_parts=123.mat'];
            by_game = false;
        case 's4c'
            % Fig S4C loads the initial-submission ROI file (..._25M_e1k.mat). Its EMPA, PCA, VAE and
            % linear2 columns equal those of the 'neuron' file (verified bit-identical on the shipped
            % files); its other DDQN columns came from raw-DDQN25M fits that were later replaced by
            % DDQN-PCA and are not regenerated: they are copied from the tier-1 file (S4C plots only
            % the EMPA columns).
            agg_filename = fullfile(m0, sprintf('gp_CV_rois_alpha=%.3f_atlas=%s_25M_e1k.mat', alpha, atlas));
            regressor_names = {'theory', 'sprite', 'interaction', 'termination', 'DQN', 'conv1', 'conv2', 'conv3', 'linear1', 'linear2', 'PCA', 'VAE'};
            src = cell(1, 12); fb = cell(1, 12); fbcol = cell(1, 12);   % (no game column in the original)
            for i = 1:4, src{i} = [f21 'EMPA_' regressor_names{i} '_nsamples=100_project=1_fast=1.mat']; end
            dq = {'', 'conv1', 'conv2', 'conv3', 'linear1', 'linear2'};
            cfg = repro_config();
            for i = 1:6
                src{4+i} = [f22 'DQN25M_' dq{i} '_nsamples=100_project=1_norm=1_concat=0_novelty=1_fast=1_saveYhat=0.mat'];
                fbcol{4+i} = fullfile(cfg.dataset, 'derivatives', 'tomov2023repro', 'tier1_figure_source', ...
                                      sprintf('gp_CV_rois_alpha=%.3f_atlas=%s_25M_e1k.mat', alpha, atlas));
            end
            src{11} = [f21 'PCA_all_nsamples=100_project=1_norm=1_fast=1.mat'];
            src{12} = [f22 'VAE_' t22 '_games=all.mat'];
            fb{12} = [a22 'VAE_e1k__nsamples=100_project=1_norm=1_concat=0_novelty=1_fast=1.mat'];
            by_game = false;
        case 'approachavoid'
            agg_filename = fullfile(m0, sprintf('gp_CV_rois_alpha=%.3f_atlas=%s_neuron_approachavoid.mat', alpha, atlas));
            regressor_names = {'sprite_attributes', 'approach_avoid'};
            src = {[f21 'EMPA_theory_nsamples=100_project=1_fast=1.mat'], [f22 'EMPA_approachavoid_theory' t22 '_games=all.mat']};
            fb = {'', [a22 'EMPA_approachavoid_theory_nsamples=100_project=1_norm=1_concat=0_novelty=1_fast=1_parts=123.mat']};
            by_game = false;
        case 'by_game'
            agg_filename = fullfile(m0, sprintf('gp_CV_rois_by_game_alpha=%.3f_atlas=%s_project=1_neuron.mat', alpha, atlas));
            regressor_names = {'theory', 'DQN', 'PCA', 'VAE'};
            % (original EMPA template: ..._saveYhat=1_...; tier 2 refits with saveYhat=0, identical r_CV)
            src = {[f22 'EMPA_theory' t22 '_games=%s.mat'], ...
                   [f22 'DQN25M_PCA_all' t22 '_games=%s.mat'], [f22 'PCA_' t22 '_games=%s.mat'], [f22 'VAE_' t22 '_games=%s.mat']};
            fb = cell(1, 4);
            % DDQN by-game fits need the tier-3 DDQN-PCA kernels; without them the DQN column is copied
            % from the shipped tier-1 figure-source file (the only by-game quantity not regenerated).
            cfg = repro_config();
            fbcol = {'', fullfile(cfg.dataset, 'derivatives', 'tomov2023repro', 'tier1_figure_source', ...
                     sprintf('gp_CV_rois_by_game_alpha=%.3f_atlas=%s_project=1_neuron.mat', alpha, atlas)), '', ''};
            by_game = true;
        otherwise
            error('unknown variant %s', variant);
    end
    % ---- gp_CV_rois.m @d64d214 / gp_CV_rois_by_game.m, verbatim computation ----
    [whole_brain_mask, Vwhole_brain_mask] = ccnl_load_mask('masks/mask.nii'); %#ok<ASGLU>
    [mask_filenames, roi_names, roi_masks] = get_anatomical_masks(atlas);
    roi_names = roi_names'; %#ok<NASGU>
    nROIs = length(mask_filenames);
    for m = 1:nROIs
        roi_masks_flattened{m} = roi_masks{m}(whole_brain_mask); %#ok<AGROW>
    end
    filename_templates = cellfun(@(x) fullfile(m0, x), src, 'UniformOutput', false);
    nregressors = length(filename_templates);
    nsubjects = length(subjects);
    ngames = 1; if by_game, ngames = 6; end
    rs = nan(ngames, nROIs, nregressors, nsubjects); zs = rs; fs = rs; lmes = rs; bics = rs;
    if ~exist('fbcol', 'var'), fbcol = cell(1, nregressors); end
    for reg = 1:nregressors
        agg_rs = [];
        if ~isempty(fbcol{reg})
            if by_game, g1 = get_game_names_ordered(subjects(1)); probe = sprintf(filename_templates{reg}, subjects(1), g1{1});
            else, probe = sprintf(filename_templates{reg}, subjects(1)); end
            if ~exist(probe, 'file')
                % column copied from a shipped tier-1 ROI file (by-game: [game x ROI x reg x subj];
                % otherwise saved as [ROI x reg x subj], i.e. after the shiftdim below)
                fprintf('regressor %s: per-subject fits absent; copying its column from %s\n', regressor_names{reg}, fbcol{reg});
                B = load(fbcol{reg}, 'rs', 'zs', 'fs', 'lmes', 'bics');
                for v = {'rs', 'zs', 'fs', 'lmes', 'bics'}
                    x = eval(v{1});
                    if by_game, x(:,:,reg,:) = B.(v{1})(:,:,reg,subjects);
                    else, x(1,:,reg,:) = reshape(B.(v{1})(:,reg,subjects), [1 nROIs 1 nsubjects]); end
                    eval([v{1} ' = x;']);
                end
                continue;
            end
        end
        for s = 1:nsubjects
            subj_id = subjects(s);
            game_names = {''}; if by_game, game_names = get_game_names_ordered(subj_id); end
            for g = 1:length(game_names)
                if by_game
                    filename = sprintf(filename_templates{reg}, subj_id, game_names{g});
                else
                    filename = sprintf(filename_templates{reg}, subj_id);
                end
                if exist(filename, 'file')
                    load(filename, 'r_CV', 'logmarglik');
                    r = mean(r_CV, 1);
                else
                    assert(~isempty(fb{reg}), 'missing %s (and no aggregate fallback)', filename);
                    if isempty(agg_rs)
                        fprintf('regressor %s: per-subject fits absent; using rs from %s\n', regressor_names{reg}, fb{reg});
                        A = load(fullfile(m0, fb{reg}), 'rs'); agg_rs = A.rs;
                    end
                    r = agg_rs(subj_id, :); logmarglik = nan(size(r));
                end
                n = EXPT.nTRs * 2; % number of data points per partition (two runs)
                t = r .* sqrt(n - 2) ./ sqrt(1 - r.^2);
                p = 2 * (1 - tcdf(t, n - 2));
                significant = p < alpha;
                for m = 1:nROIs
                    rs(g,m,reg,s) = mean(r(roi_masks_flattened{m}));
                    zs(g,m,reg,s) = mean(atanh(r(roi_masks_flattened{m})));
                    fs(g,m,reg,s) = mean(significant(roi_masks_flattened{m}));
                    lmes(g,m,reg,s) = sum(logmarglik(roi_masks_flattened{m}));
                    bics(g,m,reg,s) = 1 * log(EXPT.nTRs) - 2 * lmes(g,m,reg,s);
                end
            end
        end
    end
    if ~by_game   % original arrays are [ROI x regressor x subject]
        rs = shiftdim(rs, 1); zs = shiftdim(zs, 1); fs = shiftdim(fs, 1); lmes = shiftdim(lmes, 1); bics = shiftdim(bics, 1);
    end
    clear A B g x v probe t1roi agg_rs r_CV src fb fbcol g1 cfg dq f21 f22 t22 a22 m0
    disp(agg_filename);
    save(agg_filename);
end
