function repro_render_tmap(tmap_file, name, df)
% REPRO_RENDER_TMAP  Headless replacement for the bspmview GUI screenshots used
% in the paper's brain-map panels. Applies the paper's thresholds (voxel
% p < 0.001, two-sided; cluster-level FWE alpha = 0.05; via ccnl_extract_clusters,
% which reimplements bspmview's correction) and writes, into the output dir:
%   <name>_clusterFWE.nii   thresholded t-map
%   <name>_clusters.csv     cluster table (peak region, extent, t, MNI)
%   <name>_slices.png       axial slice montage over the group mean image
    if nargin < 3 || isempty(df), df = df_from_header(tmap_file); end
    out = repro_out_dir();
    [V, Y, C, ~, region, extent, stat, mni] = ccnl_extract_clusters(tmap_file, [], [], 0.001, '+/-', 0.05, 20, 3, true, [], df);
    T = table(region(:), extent(:), stat(:), mni(:,1), mni(:,2), mni(:,3), ...
        'VariableNames', {'region','extent','peak_t','x','y','z'});
    writetable(T, fullfile(out, [name '_clusters.csv']));
    Ythr = Y; Ythr(C == 0 | isnan(Ythr)) = 0;
    Vout = V; Vout.fname = fullfile(out, [name '_clusterFWE.nii']);
    Vout.dt = [16 0]; Vout.private.dat.dtype = 'FLOAT32-LE'; Vout.private.dat.fname = Vout.fname;
    spm_write_vol(Vout, Ythr);
    render_slices(Vout, Ythr, name, out, df);
end

function df = df_from_header(f)
    V = spm_vol(f);
    tok = regexp(V.descrip, 'T_\[([\d\.]+)\]', 'tokens', 'once');
    if isempty(tok), df = 31; warning('df not in header of %s; assuming 31 (32 subjects)', f);
    else, df = str2double(tok{1}); end
end

function render_slices(Vout, Ythr, name, out, df)
    bg = fullfile(repro_config('expt_dir'), 'glmOutput', 'mean.nii');
    if ~exist(bg, 'file'), bg = fullfile(spm('dir'), 'canonical', 'avg152T1.nii'); end
    S = spm_vol(bg);
    zs = -24:8:56;
    [xx, yy] = meshgrid(-90:1:90, -126:1:90);
    f = figure('visible', 'off', 'position', [0 0 1800 260]);
    tcrit = spm_invTcdf(1 - 0.001, df);
    tmax = max(abs(Ythr(:))); if tmax <= tcrit, tmax = tcrit + 1; end
    for i = 1:numel(zs)
        XYZ = [xx(:) yy(:) zs(i) * ones(numel(xx), 1) ones(numel(xx), 1)]';
        va = S.mat \ XYZ;    a = reshape(spm_sample_vol(S,    va(1,:), va(2,:), va(3,:), 1), size(xx));
        vt = Vout.mat \ XYZ; t = reshape(spm_sample_vol(Vout, vt(1,:), vt(2,:), vt(3,:), 0), size(xx));
        a(isnan(a)) = 0; a = (a - min(a(:))) / max(eps, max(a(:)) - min(a(:)));
        rgb = repmat(a, [1 1 3]);
        hot_ = hot(256); cool_ = winter(256);
        tp = min(1, max(0, (t - tcrit) / (tmax - tcrit))); tn = min(1, max(0, (-t - tcrit) / (tmax - tcrit)));
        for c = 1:3
            ch = rgb(:,:,c);
            hc = hot_(1 + round(tp * 200), c); ch(t > 0) = hc(t > 0);
            cc = cool_(1 + round(tn * 255), c); ch(t < 0) = cc(t < 0);
            rgb(:,:,c) = ch;
        end
        subplot(1, numel(zs), i); image(-90:90, -126:90, rgb); axis xy image off;
        title(sprintf('z = %d', zs(i)));
    end
    sgtitle(strrep(sprintf('%s: p<0.001, cluster FWE alpha=0.05 (hot +, blue -)', name), '_', '\_'));
    print(f, fullfile(out, [name '_slices.png']), '-dpng', '-r150');
    close(f);
end
