function tomov2023(varargin)
% TOMOV2023  Single entry point for the compiled (MATLAB Runtime) build and
% for plain MATLAB. Each argument is a MATLAB statement, evaluated in order
% after the paths/toolboxes are set up, e.g.
%
%   tomov2023 "make_figures({'4C','4D'})"
%   tomov2023 "repro_preproc_exact('/work/.../preproc', '/deriv/.../sub-01', 6)"
%   tomov2023 "ccnl_fmri_glm(vgdl_expt(), 102, 1)"
%
% Configuration is via environment variables (see repro_config.m).
    if ~isdeployed
        repro_setup(fileparts(fileparts(mfilename('fullpath'))));
    else
        spm('defaults', 'fmri'); spm_jobman('initcfg');
    end
    if nargin == 0
        fprintf(['Usage: tomov2023 "<MATLAB statement>" ["<statement>" ...]\n' ...
                 '  e.g. tomov2023 "make_figures()"            all figure panels (tier 1)\n' ...
                 '       tomov2023 "make_figures({''4B'',''4C''})"\n' ...
                 'Paths are configured with TOMOV2023_* environment variables (see repro_config.m).\n']);
        return
    end
    status = 0;
    for i = 1:nargin
        fprintf('>> %s\n', varargin{i});
        try
            evalin('base', varargin{i});
        catch e
            disp(getReport(e)); status = 1; break
        end
    end
    if isdeployed, exit(status); end
end
