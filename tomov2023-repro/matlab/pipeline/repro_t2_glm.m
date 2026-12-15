function repro_t2_glm(model, subjects)
% REPRO_T2_GLM  Tier 2, stage 2: first-level GLM(s) with ccnl-fmri / SPM12, no MongoDB.
%
%   repro_t2_glm(102, 1)          GLM 102 for subject 1
%   repro_t2_glm([1 9 102], 1:32)
%
% Paper GLMs: 1 (game identity; GP projection), 9 (nuisance; PETH data paths), 102 (theory update),
% 103-106 (components / multiplex; Fig 5B, Table 1), 109/120-122 (beta series; Fig 7), 196 (partitions; S7B-D).
%
% Inputs:  <expt_dir>/subjects/<subj>/preproc/{swurunNNN.nii, rp_runNNN.txt}  (repro_t2_preproc)
%          <model_dir>/preproc_params/sub-NN/wBrain.nii   (explicit SPM mask; copied into preproc/)
%          <model_dir>/glm_inputs/multi/vgdl_create_multi_glm<M>_subj<S>_run<R>.mat
%            vgdl_create_multi() cannot reach MongoDB in tier 2 (TOMOV2023_MONGO=off) and falls back
%            to exactly these cached multis (behavioural run numbering), which are the multiN.mat
%            files SPM used for the paper's GLMs.
% Output:  <expt_dir>/glmOutput/model<M>/subj<S>/{SPM.mat, beta_*.nii, ResMS.nii, mask.nii, RPV.nii, multi*.mat}
% Cost:    ~10-25 min and ~4 GB RAM per subject per GLM (measured: see REPRODUCIBILITY.md).
    repro_t2_env({'multi'});
    EXPT = vgdl_expt();
    [~, subjdirs] = vgdl_getSubjectsDirsAndRuns();
    for s = subjects(:)'
        pp = EXPT.subject(s).datadir;
        if ~exist(fullfile(pp, 'wBrain.nii'), 'file')
            src = fullfile(repro_config('model_dir'), 'preproc_params', sprintf('sub-%02d', s), 'wBrain.nii');
            assert(exist(src, 'file') > 0, 'missing %s (subject %d, %s)', src, s, subjdirs{s});
            copyfile(src, fullfile(pp, 'wBrain.nii'));
        end
        for m = model(:)'
            t0 = tic;
            ccnl_fmri_glm(EXPT, m, s);
            fprintf('GLM %d subject %d done in %.1f min\n', m, s, toc(t0) / 60);
        end
    end
end
