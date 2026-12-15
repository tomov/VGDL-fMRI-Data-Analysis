function repro_t2_preproc(subj, keep_intermediates)
% REPRO_T2_PREPROC  Tier 2, stage 1: preprocess one subject from the OpenNeuro BIDS BOLD runs,
% reproducing the paper's preprocessed images (swurunNNN.nii) exactly (validated on sub-01:
% motion parameters within 3e-7, all voxels within 1 unit of int16 rounding, r = 1.00000000).
%
%   repro_t2_preproc(subj)           subj = 1..32 (BIDS sub-NN)
%   repro_t2_preproc(subj, true)     keep run*.nii, urun*.nii, mean images (default: delete them)
%
% Inputs:  <dataset>/sub-NN/func/sub-NN_task-gameplay_run-0R_bold.nii.gz
%          <model_dir>/preproc_params/sub-NN/{urunNNN.mat, y_struct.nii, rp_runNNN.txt}
%          (the original coregistration headers and normalisation deformation; the BIDS T1w is
%           defaced, so segmentation/coregistration cannot be redone identically from it)
% Output:  <expt_dir>/subjects/<lab subject dir>/preproc/swurunNNN.nii (+ rp_runNNN.txt)
% Runtime: ~1.5 h and ~8 GB RAM per subject; ~15 GB scratch per subject while running, ~5 GB kept.
    if nargin < 2, keep_intermediates = false; end
    [~, subjdirs, goodRuns] = vgdl_getSubjectsDirsAndRuns();
    sub = sprintf('sub-%02d', subj);
    out = fullfile(repro_config('expt_dir'), 'subjects', subjdirs{subj}, 'preproc');
    if ~exist(out, 'dir'), mkdir(out); end
    shipped = fullfile(repro_config('model_dir'), 'preproc_params', sub);
    assert(exist(fullfile(shipped, 'y_struct.nii'), 'file') > 0, 'missing %s', fullfile(shipped, 'y_struct.nii'));
    nruns = numel(goodRuns{subj});
    bids = fullfile(repro_config('dataset'), sub, 'func');
    for r = 1:nruns
        gz = fullfile(bids, sprintf('%s_task-gameplay_run-%02d_bold.nii.gz', sub, r));
        dst = fullfile(out, sprintf('run%03d.nii', r));
        if ~exist(dst, 'file')
            if ~exist(gz, 'file') && ~goodRuns{subj}(r), continue; end   % excluded run not in BIDS (sub-09 run 6)
            assert(exist(gz, 'file') > 0, 'missing BIDS run %s (DataLad users: datalad get it first)', gz);
            gunzip(gz, out);
            movefile(fullfile(out, sprintf('%s_task-gameplay_run-%02d_bold.nii', sub, r)), dst);
        end
    end
    % runs absent from BIDS (e.g. sub-09 run 6, excluded via goodRuns) are skipped
    present = arrayfun(@(r) exist(fullfile(out, sprintf('run%03d.nii', r)), 'file') > 0, 1:nruns);
    assert(all(present | ~goodRuns{subj}), 'a good run is missing for %s', sub);
    nr = find(present, 1, 'last');
    repro_preproc_exact(out, shipped, nr);
    % explicit GLM mask (normalised brain mask from the original, non-defaced T1 segmentation)
    if exist(fullfile(shipped, 'wBrain.nii'), 'file'), copyfile(fullfile(shipped, 'wBrain.nii'), out); end
    if ~keep_intermediates
        for pat = {'run%03d.nii', 'urun%03d.nii', 'meanurun%03d.nii', 'run%03d.mat', 'urun%03d_uw.mat'}
            for r = 1:nr
                f = fullfile(out, sprintf(pat{1}, r)); if exist(f, 'file'), delete(f); end
            end
        end
    end
    fprintf('%s preprocessed -> %s\n', sub, out);
end
