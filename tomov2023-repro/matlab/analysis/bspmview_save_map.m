function filename = bspmview_save_map(EXPT, map, filename)

if ~exist('filename', 'var') || isempty(filename)
    % REPRO: was fullfile(EXPT.rsadir, 'temp_map.nii'); EXPT may be a stale copy loaded from an
    % old workspace .mat, and the experiment dir may be read-only.
    filename = fullfile(repro_out_dir(), 'temp_map.nii');
end

%V = spm_vol(fullfile('masks', 'spmT_0001_pilot.nii'));
V = spm_vol(fullfile('masks', 'spmT_0001.nii')); 

% hacks to make it save the t-map as a t-map
V.fname = filename; % change immediately! SPM.mat file needs to be there too, to allow cluster FWE correction
V.dt = [16 0];
V.private.dat.dtype = 'FLOAT32-LE';
V.private.dat.fname = V.fname;

% save map
V.fname
spm_write_vol(V, map);

% REPRO: cluster FWE correction (ccnl_extract_clusters/bspmview) needs an SPM.mat next to the map
% for smoothness/resel estimates. The original analysis used VGDL_fMRI/rsaOutput/SPM.mat, a copy of
% glmOutput/model3/con1_all/SPM.mat (32-subject group contrast).
spm_src = fullfile(repro_config('expt_dir'), 'rsaOutput', 'SPM.mat');
spm_dst = fullfile(fileparts(filename), 'SPM.mat');
if ~exist(spm_dst, 'file') && exist(spm_src, 'file'), copyfile(spm_src, spm_dst); end


