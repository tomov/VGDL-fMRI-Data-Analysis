function repro_t2_corr_hrr(subjects)
% REPRO_T2_CORR_HRR  Tier 2: Fig S8A/B -- PCA of the EMPA theory HRR features (cannon-repro kernels,
% theory_Xx) and correlation of the top 100 PCs with the GLM-102 theory-update regressor.
% Runs corr_theory_HRR_theory_update.m (unchanged; loops over subjects 1:32).
% Inputs: hrr_kernels/cannon_repro (32 x 254 MB), glmOutput/model102/subj*/SPM.mat.
% Output: corr_theory_HRR_theory_update.mat (explaineds, rs, ps). Deterministic.
% Cost: ~30 min, 8 GB.
    repro_t2_env({'hrr_cannon_repro'});
    if nargin >= 1 && ~isempty(subjects), warning('corr_theory_HRR_theory_update always runs subjects 1:32'); end
    corr_theory_HRR_theory_update;
end
