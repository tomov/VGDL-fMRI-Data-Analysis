function cfg = repro_t2_env(groups)
% REPRO_T2_ENV  Prepare a MATLAB session for a tier-2 stage (stages 2+).
%
%   cfg = repro_t2_env()                 check config, disable MongoDB, cd into the run dir
%   cfg = repro_t2_env({'multi', ...})   ... and link shipped tier-2 inputs into the mat dir
%
% Directory roles (all from repro_config / environment):
%   TOMOV2023_MODEL_DIR  derivatives/tomov2023repro/tier2_model_outputs  shipped inputs, READ-ONLY
%   TOMOV2023_WORK_DIR   scratch root for everything tier 2 writes
%   TOMOV2023_MAT_DIR    = get_mat_dir(); MUST be a work dir (e.g. <work>/mat). The analysis code
%                          reads its cached inputs from and writes its outputs to this one flat
%                          directory, so the shipped inputs are symlinked into it (see
%                          repro_t2_link_inputs); outputs never land in the shipped data.
%   TOMOV2023_EXPT_DIR   experiment tree (subjects/*/preproc from repro_t2_preproc, glmOutput/)
%
% The analysis code resolves 'masks/...' relative to pwd and get_anatomical_masks writes
% masks/<roi>.nii, so stages run from <work>/run (or TOMOV2023_RUN_DIR; use one per concurrent job),
% which holds a copy of matlab/analysis/masks.
    if nargin < 1, groups = {}; end
    cfg = repro_config();
    ship = {cfg.model_dir, fullfile(cfg.dataset, 'derivatives')};
    for i = 1:numel(ship)
        assert(~startsWith(cfg.mat_dir, ship{i}), ...
            'tier 2: TOMOV2023_MAT_DIR (%s) must be a work directory, not inside the shipped data (%s)', cfg.mat_dir, ship{i});
    end
    if ~exist(cfg.mat_dir, 'dir'), mkdir(cfg.mat_dir); end
    setenv('TOMOV2023_MONGO', 'off');            % every Mongo call falls back to a shipped cache
    run_dir = getenv('TOMOV2023_RUN_DIR');      % set a separate one per concurrent job (masks/ is rewritten)
    if isempty(run_dir), run_dir = fullfile(cfg.work_dir, 'run'); end
    if ~exist(fullfile(run_dir, 'masks', 'mask.nii'), 'file')
        mkdir(fullfile(run_dir, 'masks'));
        copyfile(fullfile(cfg.masks_dir, '*'), fullfile(run_dir, 'masks'));
    end
    cd(run_dir);
    if ~isempty(groups), repro_t2_link_inputs(groups); end
    fprintf('tier 2: model_dir=%s\n        mat_dir=%s\n        expt_dir=%s\n        run_dir=%s\n', ...
        cfg.model_dir, cfg.mat_dir, cfg.expt_dir, run_dir);
end
