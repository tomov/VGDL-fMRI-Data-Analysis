function results = make_figures(panels, varargin)
% MAKE_FIGURES  Regenerate the paper's data figures from cached inputs.
%
%   make_figures()                 all panels in manifest.tsv
%   make_figures({'4C','4D'})      selected panels
%   make_figures([], 'discover', true)   also log every file loaded (tier-1 discovery)
%
% Inputs come from repro_config('mat_dir') (cached .mat files) and
% repro_config('expt_dir') (group-level GLM maps). Outputs (PNG + SVG per open
% figure, plus console logs and brain-map renders) go to repro_config('out_dir')/<panel>/.
    p = inputParser; addParameter(p, 'discover', false); parse(p, varargin{:});
    here = fileparts(mfilename('fullpath')); repo = fileparts(here);
    if ~isdeployed, repro_setup(repo, p.Results.discover); end
    M = readtable(fullfile(here, 'manifest.tsv'), 'FileType', 'text', 'Delimiter', '\t', 'TextType', 'char');
    if nargin < 1 || isempty(panels), panels = M.panel; end
    out_root = repro_config('out_dir'); if ~exist(out_root, 'dir'), mkdir(out_root); end
    global REPRO_PANEL REPRO_LOADLOG
    if p.Results.discover, REPRO_LOADLOG = fullfile(out_root, 'loaded_files.tsv'); end
    % run inside a scratch dir that mimics the original working directory
    rundir = fullfile(out_root, '_rundir');
    for d = {'svg/figure2','svg/figure3','svg/figure4','svg/figure6','svg/neuron_revision','pdf'}
        if ~exist(fullfile(rundir, d{1}), 'dir'), mkdir(fullfile(rundir, d{1})); end
    end
    if ~exist(fullfile(rundir, 'masks'), 'dir'), system(sprintf('ln -sfn "%s" "%s"', repro_config('masks_dir'), fullfile(rundir, 'masks'))); end
    expt = repro_config('expt_dir'); if ~exist(fullfile(expt, 'rsaOutput'), 'dir'), mkdir(fullfile(expt, 'rsaOutput')); end
    old = cd(rundir); cleanup = onCleanup(@() cd(old));
    set(0, 'DefaultFigureVisible', 'off');
    results = table();
    for i = 1:numel(panels)
        row = M(strcmp(M.panel, panels{i}), :);
        if isempty(row), warning('Unknown panel %s', panels{i}); continue; end
        REPRO_PANEL = row.panel{1}; pdir = repro_out_dir();
        if p.Results.discover   % marker file: lets an strace of this run attribute file reads to panels
            mk = fullfile(out_root, '_markers'); if ~exist(mk, 'dir'), mkdir(mk); end
            fclose(fopen(fullfile(mk, ['PANEL_' REPRO_PANEL]), 'w'));
        end
        close all; t0 = tic; status = 'ok'; msg = '';
        diary(fullfile(pdir, 'console.log')); diary on
        try
            feval(row.script{1}, row.casename{1});
        catch e
            status = 'error'; msg = e.message; disp(getReport(e));
            for k = 1:numel(e.stack)   % full stack (deployed getReport omits it)
                fprintf('  at %s (line %d) in %s\n', e.stack(k).name, e.stack(k).line, e.stack(k).file);
            end
        end
        diary off
        figs = findobj(0, 'Type', 'figure');
        for k = 1:numel(figs)
            base = fullfile(pdir, sprintf('%s_%d', row.panel{1}, k));
            try, print(figs(k), [base '.png'], '-dpng', '-r150'); print(figs(k), [base '.svg'], '-dsvg'); catch, end
        end
        close all
        fprintf('[%s] %-5s %-60s %5.1fs %s\n', status, row.panel{1}, row.casename{1}, toc(t0), msg);
        results = [results; table(row.panel, {status}, {msg}, numel(figs), toc(t0), 'VariableNames', {'panel','status','message','nfigs','seconds'})]; %#ok<AGROW>
    end
    REPRO_PANEL = '';
    writetable(results, fullfile(out_root, 'make_figures_summary.csv'));
end
