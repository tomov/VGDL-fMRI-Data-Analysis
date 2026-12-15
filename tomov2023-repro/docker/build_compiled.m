function build_compiled(repo, spmdir, outdir)
% Compile tomov2023.m (+ all analysis code, toolboxes, SPM12) into a
% standalone app for the MATLAB Runtime. Follows spm_make_standalone.m.
% Run from a MATLAB with MATLAB Compiler, e.g. R2021a.
    restoredefaultpath;  % ignore any user startup.m paths (other SPM/toolbox copies)
    addpath(spmdir); addpath(fullfile(spmdir, 'config')); addpath(fullfile(spmdir, 'matlabbatch'));
    spm('defaults', 'fmri');
    % --- SPM's own standalone preparation (writes into spmdir; use a private copy) ---
    fid = fopen(fullfile(spmdir, 'config', 'spm_cfg_static_tools.m'), 'wt');
    fprintf(fid, 'function values = spm_cfg_static_tools\nvalues = {};\n'); fclose(fid);
    cfg_util('dumpcfg');
    copyfile(fullfile(spmdir, 'Contents.m'), fullfile(spmdir, 'Contents.txt'));
    % FieldTrip's external/{stats,signal,images} hold replacements for MathWorks functions
    % (e.g. tcdf, which underflows to p = 0 where the Statistics Toolbox gives 3e-17). In a
    % compiled app everything added with -a is on the path and would shadow the real
    % toolboxes, so drop them (only SPM's M/EEG code uses FieldTrip).
    ftx = fullfile(spmdir, 'external', 'fieldtrip', 'external');
    if exist(ftx, 'dir'), rmdir(ftx, 's'); end
    % --- our code ---
    m = fullfile(repo, 'matlab'); tb = fullfile(m, 'toolboxes');
    dirs = {fullfile(m, 'analysis'), fullfile(m, 'headless'), fullfile(m, 'pipeline'), fullfile(m, 'deployed_shims'), ...
            fullfile(repo, 'figures'), fullfile(tb, 'ccnl-fmri'), fullfile(tb, 'mfit'), ...
            fullfile(tb, 'helper'), fullfile(tb, 'gpml'), fullfile(tb, 'third_party')};
    dirs = dirs(cellfun(@(d) exist(d, 'dir') == 7, dirs));
    a = cellfun(@(d) {'-a', d}, dirs, 'UniformOutput', false); a = [a{:}];
    if ~exist(outdir, 'dir'), mkdir(outdir); end
    mcc('-m', '-v', '-o', 'tomov2023', '-d', outdir, '-R', '-nodisplay', ...
        '-a', spmdir, a{:}, fullfile(m, 'tomov2023.m'));
end
