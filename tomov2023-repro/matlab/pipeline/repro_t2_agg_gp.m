function agg_filename = repro_t2_agg_gp(preset, subjects)
% REPRO_T2_AGG_GP  Tier 2, stage 5: group t-map of GP encoding results (agg_gp_CV.m) for one model.
%
%   repro_t2_agg_gp('EMPA_theory')       -> agg_gp_CV_us=1_glm=1_model=EMPA_theory_nsamples=100_project=1_fast=1.mat (3B, S3C, 6A)
%   repro_t2_agg_gp('EMPA_theory_noproject'), ('game_noproject'), ('PCA'), ('VAE_e1k'), ('DQN25M_all')
%
% agg_gp_CV.m is a single-configuration script (left in its last, approach-avoid state). This driver
% runs the same computation as agg_gp_CV.m @657298c (Oct 2021; unchanged in substance through HEAD)
% with the per-preset input/output names below (the names were hardcoded per run in the original).
% Inputs: 32 per-subject fits (repro_t2_gp_fit with the same preset). Output: whole workspace saved,
% like the original (rs = per-subject mean CV r, zs, ts/tmap, R2map, adjR2map, loglikmap, mask ...).
% Cost: ~10 min, ~16 GB (32 x 37 MB fits).
    if nargin < 2 || isempty(subjects), subjects = 1:32; end
    repro_t2_env();
    EXPT = vgdl_expt(); %#ok<NASGU> (saved, as in the original workspace save)
    fit = 'fit_gp_CV_HRR_subj=%d_us=1_glm=1_mask=mask_model=';
    fit22 = 'fit_gp_CV_subj=%d_us=1_glm=1_mask=mask_model=';
    agg = 'agg_gp_CV_us=1_glm=1_model=';
    switch preset
        case {'EMPA_theory', 'EMPA_sprite', 'EMPA_interaction', 'EMPA_termination'}
            in = [fit preset '_nsamples=100_project=1_fast=1.mat'];
            out = [agg preset '_nsamples=100_project=1_fast=1.mat'];
        case 'EMPA_theory_noproject'
            in = [fit 'EMPA_theory_nsamples=100_project=0_norm=1_fast=1_saveYhat=0.mat'];
            out = [agg 'EMPA_theory_nsamples=100_project=0_norm=1_concat=0_novelty=1_fast=1.mat'];
        case 'game_noproject'
            in = [fit 'game_all_nsamples=100_project=0_norm=1_fast=1_saveYhat=0.mat'];
            out = [agg 'game__nsamples=100_project=0_norm=1_concat=0_novelty=1_fast=1.mat'];
        case 'PCA'
            in = [fit 'PCA_all_nsamples=100_project=1_norm=1_fast=1.mat'];
            out = [agg 'PCA_all_nsamples=100_project=1_norm=1_fast=1.mat'];
        case 'VAE_e1k'
            in = [fit22 'VAE__nsamples=100_project=1_norm=1_concat=0_novelty=1_fast=1_saveYhat=0_parts=123_games=all.mat'];
            out = [agg 'VAE_e1k__nsamples=100_project=1_norm=1_concat=0_novelty=1_fast=1.mat'];
        case 'EMPA_theory_2022'
            in = [fit22 'EMPA_theory_nsamples=100_project=1_norm=1_concat=0_novelty=1_fast=1_saveYhat=1_parts=123.mat'];
            out = [agg 'EMPA_theory_nsamples=100_project=1_norm=1_concat=0_novelty=1_fast=1_parts=123.mat'];
        otherwise
            if startsWith(preset, 'DQN25M_PCA_')   % tier-3 kernels needed for the fits
                in = [fit22 preset '_nsamples=100_project=1_norm=1_concat=0_novelty=1_fast=1_saveYhat=0_parts=123_games=all.mat'];
                out = [agg preset '_nsamples=100_project=1_norm=1_concat=0_novelty=1_fast=1_parts=123.mat'];
            else
                error('unknown preset %s', preset);
            end
    end
    agg_filename = fullfile(get_mat_dir(), out);
    % ---- agg_gp_CV.m @657298c, verbatim computation ----
    for s = 1:length(subjects)
        subj_id = subjects(s);
        filename = fullfile(get_mat_dir(), sprintf(in, subj_id));
        disp(filename);
        load(filename, 'n', 'logmarglik', 'adjR2', 'R2_CV', 'sigma', 'mask', 'r', 'r_CV', 'MSE', 'SMSE', 'MSE_CV', 'SMSE_CV', 'partition_id');
        k = 1; % 1 param = sigma
        n = length(partition_id); % # TRs
        bic = k*log(n) - 2*logmarglik; %#ok<NASGU>
        if s == 1
            logBF = nan(length(subjects), size(r,2)); %#ok<NASGU>
            rs = nan(length(subjects), size(r,2));
            adjR2s = nan(length(subjects), size(r,2));
            R2s = nan(length(subjects), size(r,2));
            MSEs = nan(length(subjects), size(r,2));
            SMSEs = nan(length(subjects), size(r,2));
            log_group_marglik = zeros(1, size(r,2));
        end
        log_group_marglik = log_group_marglik + logmarglik;
        MSEs(s,:) = mean(MSE_CV, 1);
        SMSEs(s,:) = mean(SMSE_CV, 1); %#ok<AGROW>
        R2s(s,:) = mean(R2_CV, 1);
        adjR2s(s,:) = adjR2;
        rs(s,:) = mean(r_CV, 1);
    end
    zs = atanh(rs);
    [h,p,ci,stats] = ttest(zs); %#ok<ASGLU>
    ts = stats.tstat;
    R2map = zeros(size(mask)); R2map(mask) = mean(R2s,1); %#ok<NASGU>
    adjR2map = zeros(size(mask)); adjR2map(mask) = mean(adjR2s,1); %#ok<NASGU>
    tmap = zeros(size(mask)); tmap(mask) = ts; %#ok<NASGU>
    loglikmap = zeros(size(mask)); loglikmap(mask) = log_group_marglik; %#ok<NASGU>
    clear in out fit fit22 agg
    disp(agg_filename);
    save(agg_filename);
end
