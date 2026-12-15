function dir = get_mat_dir(location)
% GET_MAT_DIR  Directory holding cached intermediate .mat files.
%
% Release version. The original code chose among several cluster/laptop
% locations based on the hostname and on `location` (0/false = lab storage,
% 1/true = NCF mount, 2 = scratch). In the reproduction package all cached
% files live in a single directory, set by TOMOV2023_MAT_DIR (see
% repro_config.m). `location` is accepted for backwards compatibility and
% ignored.
    dir = repro_config('mat_dir');
end
