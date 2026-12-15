function ccnl_view(EXPT, model, contrast)
% Headless replacement for ccnl-fmri's ccnl_view (which opens bspmview).
    modeldir = fullfile(EXPT.modeldir, ['model', num2str(model)]);
    load(fullfile(modeldir, 'contrasts'), 'contrasts');
    ix = find(strcmp(contrasts, contrast));
    if isempty(ix), error('Contrast not found'); end
    spmT = fullfile(modeldir, ['con', num2str(ix)], 'spmT_0001.nii');
    S = load(fullfile(modeldir, ['con', num2str(ix)], 'SPM.mat'));
    name = matlab.lang.makeValidName(sprintf('glm%d_%s', model, contrast));
    repro_render_tmap(spmT, name, S.SPM.nscan - 1);
end
