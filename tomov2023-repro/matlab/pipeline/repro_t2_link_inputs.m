function n = repro_t2_link_inputs(groups)
% REPRO_T2_LINK_INPUTS  Symlink shipped tier-2 inputs (TOMOV2023_MODEL_DIR, read-only) into the
% flat work mat dir (TOMOV2023_MAT_DIR = get_mat_dir()) under the file names the analysis code expects.
% Existing files in the mat dir are never replaced (regenerated outputs win over shipped inputs).
%
%   repro_t2_link_inputs({'multi', 'events'})
%
% group            shipped location (under tier2_model_outputs/)       used by
% multi            glm_inputs/multi/vgdl_create_multi_glm<M>_subj<S>_run<R>.mat   vgdl_create_multi (all GLMs)
% events           glm_inputs/events/get_{regressors,visuals,onoff}_subj<S>_run<R>.mat   gen_PETHs
% game_for_TR      glm_inputs/game_for_TR/get_game_for_each_TR_subj=<S>.mat     fit_gp_CV by-game
% learning         glm_inputs/get_regressors/get_regressors_subj<S>_run<R>.mat  -> <mat>/get_regressors/
%                                                                               (neuron_R1_learning)
% hrr_ncf2021      hrr_kernels/ncf2021/HRR_subject_kernel_subj=<S>_..._norm=1.mat   EMPA GP fits (paper)
% hrr_cannon_repro hrr_kernels/cannon_repro/HRR_cannon_repro_subject_kernel_..._novelty=1.mat
% feature_kernels  feature_kernels/{PCA,VAE_e1k}_subject_kernel_subj=<S>_sigma_w=1.000_norm=1.mat
% gp_fits          gp_fits/fit_gp_CV*.mat  (optional: shipped per-subject fits instead of refitting)
% behavior         behavior/caches/get_{instance,play,agent_level,agent_play}_scores*.mat   plot_behavior,
%                                                                               plot_learning (repro_t2_behavior)
    if ischar(groups), groups = {groups}; end
    md = repro_config('model_dir'); mat = repro_config('mat_dir');
    map = struct( ...
        'multi',            {{'glm_inputs/multi', ''}}, ...
        'events',           {{'glm_inputs/events', ''}}, ...
        'game_for_TR',      {{'glm_inputs/game_for_TR', ''}}, ...
        'learning',         {{'glm_inputs/get_regressors', 'get_regressors'}}, ...
        'hrr_ncf2021',      {{'hrr_kernels/ncf2021', ''}}, ...
        'hrr_cannon_repro', {{'hrr_kernels/cannon_repro', ''}}, ...
        'feature_kernels',  {{'feature_kernels', ''}}, ...
        'gp_fits',          {{'gp_fits', ''}}, ...
        'behavior',         {{'behavior/caches', ''}});
    n = 0;
    for g = 1:numel(groups)
        assert(isfield(map, groups{g}), 'unknown input group %s', groups{g});
        m = map.(groups{g});
        for k = 1:size(m, 1)
            src = fullfile(md, m{k, 1}); dst = fullfile(mat, m{k, 2});
            assert(exist(src, 'dir') > 0, 'shipped input dir missing: %s', src);
            if ~exist(dst, 'dir'), mkdir(dst); end
            d = dir(src); d = d(~[d.isdir]);
            for i = 1:numel(d)
                t = fullfile(dst, d(i).name);
                if ~exist(t, 'file') && ~islink(t)
                    [st, out] = system(sprintf('ln -s "%s" "%s"', fullfile(src, d(i).name), t));
                    assert(st == 0 || islink(t), 'ln failed: %s', out);   % (a parallel job may have linked it)
                    n = n + 1;
                end
            end
        end
        fprintf('linked input group %s\n', groups{g});
    end
end

function tf = islink(f)
    [st, ~] = system(sprintf('test -L "%s"', f)); tf = st == 0;
end
