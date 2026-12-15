function fig = statdisptable(tbl, dispname, figname, tblname, varargin) %#ok<INUSD>
% Compiled-app replacement for the Statistics Toolbox ANOVA table display,
% which MATLAB Compiler does not package. Prints the same table as text
% (the original opens it in a figure window). Only on the path of the compiled build.
    if nargin < 3 || isempty(figname), figname = 'ANOVA table'; end
    fprintf('\n%s\n', figname);
    for r = 1:size(tbl, 1)
        for c = 1:size(tbl, 2)
            v = tbl{r, c};
            if isnumeric(v) || islogical(v)
                if isempty(v), s = ''; else, s = num2str(v, 6); end
            else
                s = char(v);
            end
            fprintf('%-14s', s);
        end
        fprintf('\n');
    end
    fig = [];
end
