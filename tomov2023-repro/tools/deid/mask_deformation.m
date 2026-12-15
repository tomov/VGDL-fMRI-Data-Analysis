function info = mask_deformation(in, out, brain_mask, margin_mm)
% De-identify an SPM forward deformation field (y_*.nii) before sharing.
%
% A deformation field from a non-defaced T1 has no image intensities, but it covers the whole head box, so it
% carries a smooth outline of the head and face. This keeps the field exactly inside the brain mask dilated by
% margin_mm, and outside replaces it by the single affine that best fits the field inside, which holds only
% overall head position/size (also in the shipped coregistration headers).
%
% With SPM12 defaults (8 mm FWHM smoothing, kernel truncated at ~20 mm; 2 mm output voxels) a margin of 25 mm
% leaves every smoothed voxel inside the brain mask computed from the unchanged field.
%
% Used to make derivatives/tomov2023repro/tier2_model_outputs/preproc_params/sub-NN/y_struct.nii (margin 25 mm,
% brain_mask = that subject's wBrain.nii). See code/repro/REPRODUCIBILITY.md for the validation.
%
%   info = mask_deformation('y_struct_orig.nii', 'y_struct.nii', 'wBrain.nii', 25)
    if nargin < 4, margin_mm = 25; end
    N = nifti(in);
    dim = N.dat.dim;                                     % [nx ny nz 1 3]
    Y = reshape(double(N.dat(:,:,:,:,:)), [], 3);
    [i, j, k] = ndgrid(1:dim(1), 1:dim(2), 1:dim(3));
    xyz = N.mat * [i(:)'; j(:)'; k(:)'; ones(1, numel(i))];   % mm (template space) of each field voxel
    xyz = xyz(1:3, :);

    % brain mask sampled on the field grid
    Vb = spm_vol(brain_mask);
    v = Vb.mat \ [xyz; ones(1, size(xyz, 2))];
    b = reshape(spm_sample_vol(Vb, v(1,:), v(2,:), v(3,:), 0) > 0, dim(1:3));

    % dilate by margin_mm (sphere; FFT convolution, no toolbox needed)
    vx = sqrt(sum(N.mat(1:3, 1:3).^2));
    r = ceil(margin_mm ./ vx);
    [a1, a2, a3] = ndgrid(-r(1):r(1), -r(2):r(2), -r(3):r(3));
    K = double((a1 * vx(1)).^2 + (a2 * vx(2)).^2 + (a3 * vx(3)).^2 <= margin_mm^2);
    sz = dim(1:3) + size(K) - 1;
    C = real(ifftn(fftn(double(b), sz) .* fftn(K, sz)));
    C = C(r(1) + (1:dim(1)), r(2) + (1:dim(2)), r(3) + (1:dim(3)));
    keep = C(:) > 0.5;

    % affine fit inside, applied outside
    X = [xyz' ones(size(xyz, 2), 1)];
    A = X(keep, :) \ Y(keep, :);
    Yn = Y;
    Yn(~keep, :) = X(~keep, :) * A;

    No = nifti;
    No.dat = file_array(out, dim, 'FLOAT32-LE', 0, 1, 0);
    No.mat = N.mat; No.mat0 = N.mat0; No.mat_intent = N.mat_intent; No.mat0_intent = N.mat0_intent;
    No.intent = N.intent;
    No.descrip = sprintf('Deformation (deidentified: affine >%gmm from brain)', margin_mm);
    create(No);
    No.dat(:,:,:,:,:) = reshape(single(Yn), dim);

    face = xyz(2,:)' > 50 & xyz(3,:)' < -35 & abs(xyz(1,:))' < 40;   % nose/eyes/mouth box (MNI mm)
    d = sqrt(sum((Y - Yn).^2, 2));
    info = struct('kept_frac', mean(keep), 'face_box_kept_frac', mean(keep(face)), ...
                  'max_change_mm', max(d), 'median_change_outside_mm', median(d(~keep)));
    fprintf('%s: kept %.1f%% of voxels (face box %.1f%%); outside: median change %.2f mm, max %.2f mm\n', ...
            out, 100 * info.kept_frac, 100 * info.face_box_kept_frac, info.median_change_outside_mm, info.max_change_mm);
end
