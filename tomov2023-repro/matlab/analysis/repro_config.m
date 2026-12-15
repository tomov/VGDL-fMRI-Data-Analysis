function val = repro_config(key)
% REPRO_CONFIG  Central path configuration for the tomov2023 reproduction code.
%
% Replaces the original hostname-based path logic (get_mat_dir.m, vgdl_expt.m,
% load_BOLD.m and various hardcoded cluster paths). Every location can be set
% with an environment variable; defaults assume the OpenNeuro dataset layout:
%
%   <dataset root>/                    TOMOV2023_DATASET   (BIDS root of ds004323)
%   <dataset root>/derivatives/tomov2023repro/
%        tier1_figure_source/          TOMOV2023_MAT_DIR   (cached .mat inputs; tier 1)
%        tier2_model_outputs/          TOMOV2023_MODEL_DIR (EMPA/DDQN/HRR/regressor artifacts)
%   <work dir>/                        TOMOV2023_WORK_DIR  (regenerated outputs; tiers 2-3)
%        VGDL_fMRI/subjects/<subj>/preproc   preprocessed BOLD (SPM)
%        VGDL_fMRI/glmOutput/                GLM outputs
%   <out dir>/                         TOMOV2023_OUT_DIR   (figures)
%
% USAGE: p = repro_config('mat_dir');  s = repro_config();  (struct of all)

    persistent cfg
    if isempty(cfg)
        here = fileparts(mfilename('fullpath'));
        repo = fileparts(fileparts(here));                       % .../code/repro
        dataset_default = fileparts(fileparts(repo));            % ds root if repo is <ds>/code/repro
        cfg.dataset   = env_or('TOMOV2023_DATASET', dataset_default);
        deriv         = fullfile(cfg.dataset, 'derivatives', 'tomov2023repro');
        cfg.mat_dir   = env_or('TOMOV2023_MAT_DIR',   fullfile(deriv, 'tier1_figure_source'));
        cfg.model_dir = env_or('TOMOV2023_MODEL_DIR', fullfile(deriv, 'tier2_model_outputs'));
        cfg.work_dir  = env_or('TOMOV2023_WORK_DIR',  fullfile(pwd, 'tomov2023_work'));
        cfg.expt_dir  = env_or('TOMOV2023_EXPT_DIR',  fullfile(cfg.work_dir, 'VGDL_fMRI'));
        % Tier 1: if no experiment tree has been built (tiers 2/3), fall back to the read-only
        % subset of glmOutput/rsaOutput shipped inside the tier-1 figure-source directory.
        if isempty(getenv('TOMOV2023_EXPT_DIR')) && ~exist(cfg.expt_dir, 'dir') && exist(fullfile(cfg.mat_dir, 'VGDL_fMRI'), 'dir')
            cfg.expt_dir = [fullfile(cfg.mat_dir, 'VGDL_fMRI') filesep];
        end
        cfg.out_dir   = env_or('TOMOV2023_OUT_DIR',   fullfile(cfg.work_dir, 'figures'));
        cfg.dqn_reward_dir = env_or('TOMOV2023_DQN_REWARD_DIR', fullfile(cfg.model_dir, 'ddqn', 'reward_histories'));
        cfg.repo      = repo;
        cfg.masks_dir = fullfile(here, 'masks');
    end
    if nargin == 0
        val = cfg;
    else
        assert(isfield(cfg, key), 'repro_config: unknown key "%s"', key);
        val = cfg.(key);
    end
end

function v = env_or(name, default)
    v = getenv(name);
    if isempty(v), v = default; end
    if ~isempty(v) && v(end) ~= filesep, v = [v filesep]; end
end
