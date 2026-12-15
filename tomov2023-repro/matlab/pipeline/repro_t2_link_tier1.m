function fallbacks = repro_t2_link_tier1()
% REPRO_T2_LINK_TIER1  Before make_figures in a tier-2 run: symlink every tier-1 figure-source file
% that tier 2 did NOT regenerate into the tier-2 mat / experiment dirs, and list them.
%
% Tier 2 regenerates the fMRI-derived figure-source files (GLM t-maps, GP maps and ROI fractions,
% PETHs, BIC/BMS, S5, S6, S8A/B, Fig 7 tables). The rest (behaviour, DDQN learning curves, model-only
% panels, the DDQN-PCA GP results that need tier-3 kernels, ...) still come from
% derivatives/tomov2023repro/tier1_figure_source. Regenerated files are never replaced: a file that
% exists in the work dirs wins. The list is printed and written to <mat_dir>/tier1_fallbacks.txt so
% it is explicit which figure inputs were taken from tier 1.
    cfg = repro_config();
    t1 = fullfile(cfg.dataset, 'derivatives', 'tomov2023repro', 'tier1_figure_source');
    assert(exist(t1, 'dir') > 0, 'tier-1 figure-source dir missing: %s', t1);
    files = dir(fullfile(t1, '**', '*'));
    files = files(~[files.isdir]);
    fallbacks = {};
    for i = 1:numel(files)
        src = fullfile(files(i).folder, files(i).name);
        rel = src(numel(t1) + 2:end);
        if startsWith(rel, ['VGDL_fMRI' filesep])
            dst = fullfile(cfg.expt_dir, rel(numel('VGDL_fMRI') + 2:end));
        else
            dst = fullfile(cfg.mat_dir, rel);
        end
        if exist(dst, 'file') || is_link(dst), continue; end
        d = fileparts(dst);
        if ~exist(d, 'dir'), mkdir(d); end
        [st, out] = system(sprintf('ln -s "%s" "%s"', src, dst));
        assert(st == 0, 'ln failed: %s', out);
        fallbacks{end + 1, 1} = rel; %#ok<AGROW>
    end
    fid = fopen(fullfile(cfg.mat_dir, 'tier1_fallbacks.txt'), 'w');
    fprintf(fid, '%s\n', fallbacks{:});
    fclose(fid);
    fprintf('tier 2: %d figure-source files not regenerated, linked from tier 1 (listed in %s):\n', ...
        numel(fallbacks), fullfile(cfg.mat_dir, 'tier1_fallbacks.txt'));
    fprintf('   %s\n', fallbacks{:});
end

function tf = is_link(f)
    [st, ~] = system(sprintf('test -L "%s"', f));
    tf = st == 0;
end
