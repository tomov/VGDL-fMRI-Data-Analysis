function T = repro_t2_compare_tier1(files)
% REPRO_T2_COMPARE_TIER1  Compare regenerated tier-2 figure-source files with the shipped tier-1 ones.
%
%   repro_t2_compare_tier1()            every regenerated (non-symlink) .mat in the work mat dir
%                                       that has a same-named file in tier1_figure_source
%   repro_t2_compare_tier1({'PETHs_atlas=AAL2_GLM_102_BOLD.mat'})
%
% For each file, every numeric variable (and every numeric field of struct variables, e.g.
% activations(m).theory_change_flag) present in both files is compared. Prints one line per file
% (worst variable, max |diff|, max |diff| / max |tier-1 value|) and writes
% <mat_dir>/compare_tier1.csv with one row per variable. What to expect (REPRODUCIBILITY.md):
% bit-identical or float rounding (rel <= 1e-6) everywhere except Monte-Carlo BMS quantities
% (pxp, xp, bor; ~1e-4) and the ill-conditioned S8A/B PCs 94-100.
    cfg = repro_config();
    t1 = fullfile(cfg.dataset, 'derivatives', 'tomov2023repro', 'tier1_figure_source');
    if nargin < 1 || isempty(files)
        d = dir(fullfile(cfg.mat_dir, '*.mat'));
        files = {};
        for i = 1:numel(d)
            f = fullfile(d(i).folder, d(i).name);
            [st, ~] = system(sprintf('test -L "%s"', f));
            if st ~= 0 && exist(fullfile(t1, d(i).name), 'file'), files{end + 1} = d(i).name; end %#ok<AGROW>
        end
    end
    rows = cell(0, 5);
    if isempty(files), fprintf('no regenerated files with a tier-1 counterpart in %s\n', cfg.mat_dir); end
    for i = 1:numel(files)
        A = load(fullfile(cfg.mat_dir, files{i})); B = load(fullfile(t1, files{i}));
        [names, a, b] = numeric_leaves(A, B, '');
        worst = ''; wabs = 0; wrel = 0;
        for k = 1:numel(names)
            if ~isequal(size(a{k}), size(b{k}))
                rows(end + 1, :) = {files{i}, names{k}, NaN, NaN, 'size differs'}; %#ok<AGROW>
                worst = names{k}; wabs = Inf; wrel = Inf; continue;
            end
            x = double(a{k}(:)); y = double(b{k}(:));
            dd = abs(x - y); dd(isnan(x) & isnan(y)) = 0;
            mabs = max([dd; 0]); scale = max([abs(y(~isnan(y))); eps]);
            rel = mabs / scale;
            rows(end + 1, :) = {files{i}, names{k}, mabs, rel, ''}; %#ok<AGROW>
            if rel > wrel || isnan(rel), worst = names{k}; wabs = mabs; wrel = rel; end
        end
        fprintf('%-90s %3d vars  worst %-30s max|d| %-10.3g rel %-10.3g\n', files{i}, numel(names), worst, wabs, wrel);
    end
    T = cell2table(rows, 'VariableNames', {'file', 'variable', 'max_abs_diff', 'max_rel_diff', 'note'});
    writetable(T, fullfile(cfg.mat_dir, 'compare_tier1.csv'));
    fprintf('details: %s\n', fullfile(cfg.mat_dir, 'compare_tier1.csv'));
end

function [names, a, b] = numeric_leaves(A, B, prefix)
% numeric arrays common to A and B (structs descended one level per call, arrays of structs by element)
    names = {}; a = {}; b = {};
    if ~isstruct(A) || ~isstruct(B), return; end
    f = intersect(fieldnames(A), fieldnames(B));
    if numel(A) ~= numel(B), return; end
    for e = 1:numel(A)
        for i = 1:numel(f)
            x = A(e).(f{i}); y = B(e).(f{i});
            nm = f{i}; if numel(A) > 1, nm = sprintf('%s(%d).%s', prefix, e, f{i}); elseif ~isempty(prefix), nm = [prefix '.' f{i}]; end
            if (isnumeric(x) || islogical(x)) && (isnumeric(y) || islogical(y))
                names{end + 1} = nm; a{end + 1} = x; b{end + 1} = y; %#ok<AGROW>
            elseif isstruct(x) && isstruct(y) && numel(x) <= 1000
                [n2, a2, b2] = numeric_leaves(x, y, nm);
                names = [names n2]; a = [a a2]; b = [b b2]; %#ok<AGROW>
            end
        end
    end
end
