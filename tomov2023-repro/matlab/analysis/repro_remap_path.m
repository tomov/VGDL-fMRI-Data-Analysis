function p = repro_remap_path(p)
% REPRO_REMAP_PATH  Map an absolute path recorded on the original cluster
% (e.g. inside SPM.mat: /ncf/gershman/Lab/VGDL_fMRI/subjects/...) to the
% configured experiment directory (repro_config('expt_dir')).
    key = 'VGDL_fMRI/';
    k = strfind(p, key);
    if ~isempty(k)
        p = fullfile(repro_config('expt_dir'), p(k(end) + length(key):end));
    end
end
