function repro_setup(repo, discover)
% REPRO_SETUP  Put the analysis code and toolboxes on the MATLAB path.
% Toolbox locations: <repo>/matlab/toolboxes/<name>, or TOMOV2023_SPM_DIR for SPM12.
    if nargin < 1 || isempty(repo), repo = fileparts(fileparts(mfilename('fullpath'))); end
    if nargin < 2, discover = false; end
    if isdeployed, return; end
    tb = fullfile(repo, 'matlab', 'toolboxes');
    spmdir = getenv('TOMOV2023_SPM_DIR'); if isempty(spmdir), spmdir = fullfile(tb, 'spm12'); end
    addpath(spmdir); addpath(fullfile(spmdir, 'config'));
    for t = {'ccnl-fmri', 'mfit', 'helper', 'third_party'}
        d = fullfile(tb, t{1}); if exist(d, 'dir'), addpath(d); end
    end
    if exist(fullfile(tb, 'gpml'), 'dir'), addpath(genpath(fullfile(tb, 'gpml'))); end
    addpath(fullfile(repo, 'matlab', 'analysis'));
    addpath(fullfile(repo, 'matlab', 'pipeline'));
    addpath(fullfile(repo, 'figures'));
    addpath(fullfile(repo, 'matlab', 'headless'));      % must shadow ccnl_view/bspmview
    if discover, addpath(fullfile(repo, 'matlab', 'discovery')); end
    if ~exist(fullfile(spmdir, 'spm.m'), 'file')
        warning('repro:spm', 'SPM12 not found in %s. Run tools/get_spm12.sh or set TOMOV2023_SPM_DIR.', spmdir);
    elseif ~strcmp(fileparts(which('spm')), spmdir) && ~strcmp(fileparts(which('spm')), strip(spmdir, 'right', filesep))
        warning('repro:spm', 'spm.m resolves to %s, not %s; results may differ.', which('spm'), spmdir);
    elseif ~strcmp(spm('Ver'), 'SPM12') || ~exist(fullfile(spmdir, 'spm_est_non_sphericity.m'), 'file')
        warning('repro:spm', 'Unexpected SPM version in %s (paper used SPM12 r6906).', spmdir);
    end
end
