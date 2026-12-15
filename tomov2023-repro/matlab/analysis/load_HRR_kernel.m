% load HRR kernel
%
function [ker, features] = load_HRR_kernel(subj_id, which_run_ids, what, normalize, concat, novelty)
    % REPRO: kernel generation switch. The headline EMPA encoding fits (Oct/Nov 2021: Fig 3B/C, S3, S4A-C,
    % 6A-C, S8E/F) were made before commit 4438bab (2022-02-06) and loaded the Aug-2021 NCF kernels
    % HRR_subject_kernel_subj=N_..._norm=1.mat (load_HRR_kernel @657298c/14fa24b). Later fits (Sept 2022:
    % S8C/D, S4D-G by-game) load the cannon-repro kernels below. Select with TOMOV2023_HRR_KERNEL=ncf2021.
    if strcmpi(getenv('TOMOV2023_HRR_KERNEL'), 'ncf2021')
        assert(concat == 0 && novelty == 1, 'ncf2021 kernels exist only for concat=0, novelty=1');
        filename = fullfile(get_mat_dir(true), sprintf('HRR_subject_kernel_subj=%d_K=10_N=10_E=0.050_nsamples=100_sigma_w=1.000_norm=%d.mat', subj_id, normalize));
        load(filename, 'theory_kernel', 'sprite_kernel', 'interaction_kernel', 'termination_kernel', 'r_id', 'theory_Xx', 'sprite_Xx', 'interaction_Xx', 'termination_Xx');
    elseif concat == 0 && novelty == 1
        % load from the ncf Mount
        %filename = sprintf('HRR_subject_kernel_subj=%d_K=10_N=10_E=0.050_nsamples=100_sigma_w=1.000_norm=%d.mat', subj_id, normalize);
        %filename = fullfile(get_mat_dir(true), filename);
        % load from cannon repro
        filename = sprintf('HRR_cannon_repro_subject_kernel_subj=%d_K=10_N=10_E=0.050_nsamples=100_sigma_w=1.000_norm=%d_concat=0_novelty=1.mat',  subj_id, normalize);
        filename = fullfile(get_mat_dir(0), filename); 
        load(filename, 'theory_kernel', 'sprite_kernel', 'interaction_kernel', 'termination_kernel', 'r_id', 'theory_Xx', 'sprite_Xx', 'interaction_Xx', 'termination_Xx');
    else
        % new stuff
        filename = sprintf('HRR_subject_kernel_subj=%d_K=10_N=10_E=0.050_nsamples=100_sigma_w=1.000_norm=%d_concat=%d_novelty=%d.mat', subj_id, normalize, concat, novelty)
        filename = fullfile(get_mat_dir(false), filename);
        load(filename, 'theory_kernel', 'sprite_kernel', 'interaction_kernel', 'termination_kernel', 'novelty_kernel', 'r_id', 'theory_Xx', 'sprite_Xx', 'interaction_Xx', 'termination_Xx', 'novelty_Xx');
    end

    fprintf('loading %s_kernel from %s\n', what, filename);

    ker = eval([what, '_kernel']);
    features = eval([what, '_Xx']);
    assert(length(r_id) == size(ker, 1));
    assert(length(r_id) == size(features, 1));

    % subset kernel based on good runs only
    which_TRs = ismember(r_id, which_run_ids);
    ker = ker(which_TRs, which_TRs);
    features = features(which_TRs, :);
end


