function save(varargin)
% Discovery-mode shadow of SAVE: never write into the (shared, read-only)
% figure-source or experiment directories. Any save whose target lies under
% repro_config('mat_dir') or repro_config('expt_dir') is redirected to
% <out_dir>/_redirected_saves/ and logged, so that discovery runs cannot
% modify the original data even through symlinks.
    global REPRO_PANEL
    args = varargin;
    if isempty(args)
        error('discovery save: bare SAVE (matlab.mat) not supported');
    end
    f = char(args{1});
    if ~startsWith(f, '-')
        [d, n, e] = fileparts(f); if isempty(e), e = '.mat'; end
        if isempty(d), d = pwd; end
        full = fullfile(d, [n e]);
        protected = {repro_config('mat_dir'), repro_config('expt_dir')};
        if any(cellfun(@(p) startsWith(full, strip(p, 'right', filesep)), protected)) || is_symlink(full)
            red = fullfile(repro_config('out_dir'), '_redirected_saves');
            if ~exist(red, 'dir'), mkdir(red); end
            newf = fullfile(red, [n e]);
            fid = fopen(fullfile(red, 'redirected.tsv'), 'a');
            fprintf(fid, '%s\t%s\t%s\n', REPRO_PANEL, full, newf); fclose(fid);
            args{1} = newf;
        end
    end
    q = cellfun(@(a) ['''' strrep(char(a), '''', '''''') ''''], args, 'UniformOutput', false);
    evalin('caller', ['builtin(''save'', ' strjoin(q, ', ') ');']);
end

function tf = is_symlink(f)
    [st, ~] = system(sprintf('test -L "%s"', f));
    tf = (st == 0);
end
