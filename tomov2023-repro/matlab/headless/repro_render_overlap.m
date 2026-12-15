function repro_render_overlap(map_file, name)
% REPRO_RENDER_OVERLAP  Headless rendering of an integer-valued overlap/label map
% (e.g. Fig 6A: number of thresholded maps significant at each voxel). No
% further thresholding is applied (the inputs were already cluster-FWE corrected).
% Writes <name>_overlap.csv (connected components of the maximal-overlap voxels:
% extent, centroid MNI, AAL2 region at centroid) and <name>_slices.png.
    out = repro_out_dir();
    V = spm_vol(map_file); Y = spm_read_vols(V); Y(isnan(Y)) = 0;
    k = max(Y(:));
    [L, n] = spm_bwlabel(double(Y == k), 18);
    rows = {};
    for i = 1:n
        [x, y, z] = ind2sub(size(L), find(L == i));
        c = V.mat * [mean(x); mean(y); mean(z); 1];
        rows(end+1, :) = {i, numel(x), round(c(1)), round(c(2)), round(c(3))}; %#ok<AGROW>
    end
    T = cell2table(rows, 'VariableNames', {'component', 'extent', 'x', 'y', 'z'});
    if ~isempty(T), T = sortrows(T, 'extent', 'descend'); end
    writetable(T, fullfile(out, [name '_overlap.csv']));
    fprintf('%s: max overlap = %d maps; %d components of maximal overlap\n', name, k, n);

    bg = fullfile(repro_config('expt_dir'), 'glmOutput', 'mean.nii');
    if ~exist(bg, 'file'), bg = fullfile(spm('dir'), 'canonical', 'avg152T1.nii'); end
    S = spm_vol(bg);
    zs = -24:8:56; [xx, yy] = meshgrid(-90:1:90, -126:1:90);
    cols = [0 0 0; 1 0.6 0; 1 0 0; 1 1 0; 0 1 1];
    f = figure('visible', 'off', 'position', [0 0 1800 260]);
    for i = 1:numel(zs)
        XYZ = [xx(:) yy(:) zs(i) * ones(numel(xx), 1) ones(numel(xx), 1)]';
        va = S.mat \ XYZ; a = reshape(spm_sample_vol(S, va(1,:), va(2,:), va(3,:), 1), size(xx));
        vt = V.mat \ XYZ; t = round(reshape(spm_sample_vol(V, vt(1,:), vt(2,:), vt(3,:), 0), size(xx)));
        a(isnan(a)) = 0; a = (a - min(a(:))) / max(eps, max(a(:)) - min(a(:)));
        rgb = repmat(a, [1 1 3]);
        for c = 1:3
            ch = rgb(:,:,c);
            for v = 1:min(k, size(cols, 1) - 1), ch(t == v) = cols(v + 1, c); end
            rgb(:,:,c) = ch;
        end
        subplot(1, numel(zs), i); image(-90:90, -126:90, rgb); axis xy image off; title(sprintf('z = %d', zs(i)));
    end
    sgtitle(strrep(sprintf('%s: overlap count (orange = 1 map, red = 2 maps)', name), '_', '\_'));
    print(f, fullfile(out, [name '_slices.png']), '-dpng', '-r150'); close(f);
end
