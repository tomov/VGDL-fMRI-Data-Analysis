function bspmview_wrapper(EXPT, map)
% Headless replacement: save the map (as the original did) and render it.
    global REPRO_PANEL
    name = 'map'; if ~isempty(REPRO_PANEL), name = REPRO_PANEL; end
    filename = bspmview_save_map(EXPT, map, fullfile(repro_out_dir(), [name '_tmap.nii']));
    v = map(~isnan(map) & map ~= 0);
    if ~isempty(v) && all(v == round(v)) && all(v > 0) && max(v) <= 10
        repro_render_overlap(filename, name);   % integer overlap/label map (e.g. Fig 6A)
    else
        repro_render_tmap(filename, name);
    end
end
