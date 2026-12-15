function filename = repro_t2_glm_bic_bms(subjects)
% REPRO_T2_GLM_BIC_BMS  Tier 2: GLM comparison (Fig 5B, Table 1): BIC of GLMs 102-106 in the 16
% AAL2_GLM_102 ROIs and Bayesian model selection (mfit bms).
% Same computation as glm_bic_bms.m @e8503f4 (2021-11-15; HEAD has a later block active).
% Output: glm_bic_bms_atlas=AAL2_GLM_102_multiplex_with_controls.mat (bics, pxps, ...).
% Inputs: glmOutput/model{102..106}/subj*/{SPM.mat, ResMS.nii} (repro_t2_glm).
% NOTE: bics are deterministic; bms() estimates exceedance probabilities by Monte-Carlo sampling
% (unseeded in the original), so pxps/xp/bor vary slightly from run to run.
% Cost: ~30-60 min, 8 GB.
    if nargin < 1 || isempty(subjects), subjects = 1:32; end
    repro_t2_env();
    EXPT = vgdl_expt();
    atlas_name = 'AAL2_GLM_102';
    [mask_filenames, regions] = get_anatomical_masks(atlas_name);
    glms = [102 103 104 105 106]; % with controls
    glm_names = {'th', 's', 'i', 't', 's+i+t'}; %#ok<NASGU>
    filename = fullfile(get_mat_dir(false), sprintf('glm_bic_bms_atlas=%s_multiplex_with_controls.mat', atlas_name));
    for c = 1:length(mask_filenames)
        mask_filename = mask_filenames{c};
        bics{c} = []; %#ok<AGROW>
        for i = 1:length(glms)
            glmodel = glms(i);
            bic = ccnl_bic(EXPT, glmodel, mask_filename, subjects);
            bics{c} = [bics{c} bic];
        end
        lme = -0.5 * bics{c};
        [alpha, exp_r, xp, pxp, bor] = bms(lme); %#ok<ASGLU>
        pxps(c,:) = pxp; %#ok<AGROW>
        bors(c,:) = bor; %#ok<AGROW>
    end
    disp(table(regions, pxps));
    save(filename);
end
