function out = repro_t2_merge_peths(set, subjects, delete_parts)
% REPRO_T2_MERGE_PETHS  Merge per-subject PETH files from repro_t2_peths(set, s) into the full file.
%
%   repro_t2_merge_peths('GP')               subjects 1:32, keep the per-subject parts
%   repro_t2_merge_peths('GP', 1:32, true)   ... and delete the parts afterwards
%
% Why: the GP PETH sets need each subject's saveYhat=1 GP fit (~8 GB each), so the scalable order
% is, per subject: repro_t2_gp_fit(s, '<preset>_Yhat') -> repro_t2_peths(set, s) -> delete the fit,
% then merge. gen_PETHs fills row s of activations(m).(field) / counts(m).(field) for subject
% subjects(s) independently of every other subject, so the merged arrays equal those of a single
% 32-subject run. All other saved workspace variables are taken from the part of the last subject
% (what a single run leaves in its workspace when it saves).
    if nargin < 2 || isempty(subjects), subjects = 1:32; end
    if nargin < 3, delete_parts = false; end
    repro_t2_env();
    probe = repro_t2_peths_name(set);
    out = fullfile(get_mat_dir(false), probe);
    part = @(s) strrep(out, '.mat', sprintf('_subjects=%d.mat', s));
    missing = subjects(~arrayfun(@(s) exist(part(s), 'file') == 2, subjects));
    assert(isempty(missing), 'missing per-subject PETH parts for subjects %s', mat2str(missing));
    M = load(part(subjects(end)));                 % workspace of the last subject's part
    act = M.activations; cnt = M.counts;
    fields = fieldnames(act);
    for s = 1:numel(subjects)
        P = load(part(subjects(s)), 'activations', 'counts');
        assert(numel(P.activations) == numel(act), 'subject %d: ROI count differs', subjects(s));
        for m = 1:numel(act)
            for i = 1:numel(fields)
                act(m).(fields{i})(s, :) = P.activations(m).(fields{i})(1, :);
                cnt(m).(fields{i})(s, :) = P.counts(m).(fields{i})(1, :);
            end
        end
    end
    M.activations = act; M.counts = cnt;
    M.subj_ids = subjects; M.subjects = [];       % as saved by a full run (subjects argument empty)
    save(out, '-struct', 'M');
    fprintf('merged %d per-subject PETH parts -> %s\n', numel(subjects), out);
    if delete_parts
        for s = subjects, delete(part(s)); end
    end
end

function name = repro_t2_peths_name(set)
% file name repro_t2_peths gives the full (all-subject) output of a set
    switch set
        case 'BOLD',             name = 'PETHs_atlas=AAL2_GLM_102_BOLD.mat';
        case 'GP',               name = 'PETHs_atlas=AAL2_GP_EMPA_GLM_102_GP.mat';
        case {'GP_sprite', 'GP_interaction', 'GP_termination'}
                                 name = ['PETHs_atlas=AAL2_GP_EMPA_GLM_102_' set '.mat'];
        case 'GP_Brodmann',      name = 'PETHs_atlas=Brodmann_what=GP__.mat';
        case 'GP_AAL3v1_neuron', name = 'PETHs_atlas=AAL3v1_neuron_what=GP__.mat';
        otherwise, error('unknown PETH set %s', set);
    end
end
