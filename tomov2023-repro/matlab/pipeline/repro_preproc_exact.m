function repro_preproc_exact(datadir, shipped_dir, nruns)
% REPRO_PREPROC_EXACT  Reproduce the paper's SPM12 preprocessing from the
% OpenNeuro BIDS BOLD runs *exactly*, without the (defaced) T1w.
%
% Same steps/settings as ccnl_fmri_preproc.m (realign -> unwarp -> coregister ->
% normalise -> smooth), except segmentation and coregistration are replaced by
% the original results shipped in derivatives (per subject):
%   urunNNN.mat      coregistered voxel-to-world matrices of the unwarped runs
%   y_struct.nii     forward deformation from the original segmentation
%   rp_runNNN.txt    original motion parameters (used to verify realignment)
%
% datadir     - subject preproc dir containing runNNN.nii (gunzipped BIDS BOLD, in run order)
% shipped_dir - dir with the shipped files above
    def = spm_get_defaults;
    f = arrayfun(@(r) fullfile(datadir, sprintf('run%03d.nii', r)), 1:nruns, 'UniformOutput', false);
    spm_realign(f);
    for r = 1:nruns  % verify realignment matches the original
        a = load(fullfile(datadir, sprintf('rp_run%03d.txt', r)));
        b = load(fullfile(shipped_dir, sprintf('rp_run%03d.txt', r)));
        fprintf('run %d: max |rp - rp_original| = %g\n', r, max(abs(a(:) - b(:))));
    end
    for r = 1:nruns
        ds = spm_uw_estimate(f{r});
        spm_uw_apply(ds);
    end
    u = spm_file(f, 'prefix', 'u');
    for r = 1:nruns   % "coregistration": install original coregistered headers
        copyfile(fullfile(shipped_dir, sprintf('urun%03d.mat', r)), spm_file(u{r}, 'ext', '.mat'));
    end
    job = []; job.woptions = def.normalise.write;
    job.subj.resample = u(:); job.subj.def{1} = fullfile(shipped_dir, 'y_struct.nii');
    out = spm_run_norm(job);
    job = def.smooth; job.data = out.files; job.dtype = 0; job.im = 0;
    spm_run_smooth(job);
end
