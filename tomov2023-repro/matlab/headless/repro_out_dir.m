function out = repro_out_dir()
% Current panel output directory (set by make_figures.m via REPRO_PANEL global).
    global REPRO_PANEL
    out = repro_config('out_dir');
    if ~isempty(REPRO_PANEL), out = fullfile(out, REPRO_PANEL); end
    if ~exist(out, 'dir'), mkdir(out); end
end
