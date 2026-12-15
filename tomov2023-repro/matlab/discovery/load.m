function varargout = load(varargin)
% Discovery-mode shadow of LOAD: logs every file loaded (with the current
% panel id) so the minimal tier-1 file set can be determined automatically.
    global REPRO_LOADLOG REPRO_PANEL
    if ~isempty(varargin) && (ischar(varargin{1}) || isstring(varargin{1})) && ~isempty(REPRO_LOADLOG)
        f = char(varargin{1});
        w = which(f); if isempty(w), w = f; end
        fid = fopen(REPRO_LOADLOG, 'a'); fprintf(fid, '%s\t%s\n', REPRO_PANEL, w); fclose(fid);
    end
    if nargout > 0
        [varargout{1:nargout}] = builtin('load', varargin{:});
    else
        S = builtin('load', varargin{:});
        if isstruct(S)
            fn = fieldnames(S);
            for i = 1:numel(fn), assignin('caller', fn{i}, S.(fn{i})); end
        else
            [~, nm] = fileparts(char(varargin{1})); assignin('caller', matlab.lang.makeValidName(nm), S);
        end
    end
end
