function repro_t2_con(model, subjects)
% REPRO_T2_CON  Tier 2, stage 3: subject contrasts + group (second-level) t-maps with ccnl_fmri_con,
% using the original contrast lists in run_ccnl_fmri_con.m (unchanged).
%
%   repro_t2_con(102)   20 contrasts, 32 subjects; con1 = theory_change_flag (Fig 4B, 6A, S7A, Table S3)
%   repro_t2_con(196)   5 contrasts (part1, part2, part3, part1-part3, part3-part1), 31 subjects:
%                       subject 15 was excluded (ccnl_fmri_con.sh), as in the paper's S7B-D
%
% Inputs:  <expt_dir>/glmOutput/model<M>/subj*/  from repro_t2_glm(M, subjects)
% Outputs: <expt_dir>/glmOutput/model<M>/{contrasts.mat, con<j>/{SPM.mat, spmT_0001.nii, ...}}
%          (also con_*.nii / spmT_*.nii in each subject dir; SPM.mat gains xCon)
% Cost:    ~30-40 min, 8 GB (mostly loading 32 subject SPM.mat files); one job per model.
    if nargin < 2 || isempty(subjects)
        % The original launcher (ccnl_fmri_con.sh) shuffled the subject order; the group design is the
        % same, but the scan order changes float summation order (spmT differences <= 1e-6). These are
        % the orders recorded in the original con1/SPM.mat (xY.P), so the defaults reproduce them.
        switch model
            case 102, subjects = [18 10 25 28 30 11 16 21 3 26 31 5 24 8 9 23 32 1 14 13 22 29 12 17 27 2 7 19 4 15 6 20];
            case 196, subjects = [27 31 12 29 26 5 30 18 17 19 2 28 6 1 9 24 32 14 3 21 22 23 4 7 10 16 11 8 13 25 20]; % no 15
            otherwise, subjects = 1:32;
        end
    end
    repro_t2_env();
    t0 = tic;
    run_ccnl_fmri_con(model, subjects);
    fprintf('ccnl_fmri_con GLM %d (%d subjects) done in %.1f min\n', model, numel(subjects), toc(t0) / 60);
end
