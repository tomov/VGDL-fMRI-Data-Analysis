function filename = repro_t2_tetrad_betas(subjects)
% REPRO_T2_TETRAD_BETAS  Tier 2: Fig 7 inputs -- ROI-averaged beta series of the theory-update events
% from the beta-series GLMs 109 (lag 0; Fig 7A), 120 (lag 2 s; Fig 7B), 121, 122, in the 12
% AAL2_TETRAD_GLM_109 ROIs. Same computation as get_betas_for_tetrad.m (HEAD = paper version, 12 ROIs).
% Outputs (mat dir): get_betas_for_tetrad_atlas=AAL2_TETRAD_GLM_109.mat and the Tetrad input tables
%   get_betas_for_tetrad_theory_change_flag_GLM_<109|120|121|122>_SPMsubj=<N>.txt, and the same tables as
%   tetrad/GLM_<g>/get_betas_for_tetrad_theory_change_flag_SPMsubj=<N>.txt (input layout of fig7_tetrad/run_fig7.sh)
% Inputs: glmOutput/model{109,120,121,122}/subj*/{SPM.mat, beta_*.nii} (repro_t2_glm).
% Cost: ~1-2 h, 8 GB for 32 subjects.
    if nargin < 1 || isempty(subjects), subjects = 1:32; end
    repro_t2_env();
    EXPT = vgdl_expt();
    atlas = 'AAL2_TETRAD_GLM_109';
    filename = fullfile(get_mat_dir(false), sprintf('get_betas_for_tetrad_atlas=%s.mat', atlas));
    [mask_filenames, roi_names, roi_masks] = get_anatomical_masks(atlas); %#ok<ASGLU>
    nROIs = length(mask_filenames);
    nsubjects = length(subjects);
    for s = 1:nsubjects
        subj_id = subjects(s);
        for m = 1:nROIs
            B_tcf_109{s}(:, m) = mean(ccnl_get_beta_series(EXPT, 109, subj_id, 'theory_change_flag', mask_filenames{m}), 2); %#ok<AGROW>
            B_tcf_120{s}(:, m) = mean(ccnl_get_beta_series(EXPT, 120, subj_id, 'theory_change_flag', mask_filenames{m}), 2); %#ok<AGROW>
            B_tcf_121{s}(:, m) = mean(ccnl_get_beta_series(EXPT, 121, subj_id, 'theory_change_flag', mask_filenames{m}), 2); %#ok<AGROW>
            B_tcf_122{s}(:, m) = mean(ccnl_get_beta_series(EXPT, 122, subj_id, 'theory_change_flag', mask_filenames{m}), 2); %#ok<AGROW>
        end
        B_tcf_109{s} = array2table(B_tcf_109{s}, 'VariableNames', roi_names);
        B_tcf_120{s} = array2table(B_tcf_120{s}, 'VariableNames', roi_names);
        B_tcf_121{s} = array2table(B_tcf_121{s}, 'VariableNames', roi_names);
        B_tcf_122{s} = array2table(B_tcf_122{s}, 'VariableNames', roi_names);
    end
    save(filename, '-v7.3');
    for s = 1:nsubjects
        subj_id = subjects(s);
        for g = [109 120 121 122]
            B = eval(sprintf('B_tcf_%d', g));
            writetable(B{s}, fullfile(get_mat_dir(false), sprintf('get_betas_for_tetrad_theory_change_flag_GLM_%d_SPMsubj=%d.txt', g, subj_id)), 'Delimiter', '\t');
            % same table in the tier-1 / Tetrad-runner layout: <mat>/tetrad/GLM_<g>/ (fig7_tetrad/run_fig7.sh <mat>/tetrad)
            d = fullfile(get_mat_dir(false), 'tetrad', sprintf('GLM_%d', g)); if ~exist(d, 'dir'), mkdir(d); end
            copyfile(fullfile(get_mat_dir(false), sprintf('get_betas_for_tetrad_theory_change_flag_GLM_%d_SPMsubj=%d.txt', g, subj_id)), ...
                     fullfile(d, sprintf('get_betas_for_tetrad_theory_change_flag_SPMsubj=%d.txt', subj_id)));
        end
    end
end
