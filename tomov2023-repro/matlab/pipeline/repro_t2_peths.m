function out = repro_t2_peths(set, subjects)
% REPRO_T2_PETHS  Tier 2, stage 7: peri-event time histograms (gen_PETHs) for BOLD and GP predictivity.
%
%   repro_t2_peths('BOLD')            PETHs_atlas=AAL2_GLM_102_BOLD.mat             (4C/D, S7E/F)
%   repro_t2_peths('GP')              PETHs_atlas=AAL2_GP_EMPA_GLM_102_GP.mat        (6B/C)
%   repro_t2_peths('GP_sprite')       ..._GP_sprite.mat; also GP_interaction, GP_termination (S8E/F)
%   repro_t2_peths('GP_Brodmann')     PETHs_atlas=Brodmann_what=GP__.mat            (S8C/D)
%   repro_t2_peths('GP_AAL3v1_neuron') PETHs_atlas=AAL3v1_neuron_what=GP__.mat      (S8C/D)
%   repro_t2_peths(set, subjects)     subset of subjects (row s = subjects(s); for validation)
%
% Inputs: GLM 9 SPM.mat + preprocessed BOLD (load_BOLD), event caches (glm_inputs/events), and for GP
% sets the saveYhat=1 fits of repro_t2_gp_fit: '<comp>_Yhat' presets (Nov-2021 generation, gp_fits='2021')
% for GP/GP_<comp>, 'EMPA_theory_Yhat_2022' for the Brodmann / AAL3v1_neuron sets.
% The output is renamed to the file name the figure code loads (the original runs were renamed by hand).
% Cost: BOLD 1.5 h for 32 subjects; GP ~2-4 min per subject (loading the 5 GB fit dominates).
    if nargin < 2, subjects = []; end
    repro_t2_env({'events'});
    switch set
        case 'BOLD',             atlas = 'AAL2_GLM_102';         what = 'BOLD'; gen = '';     name = 'PETHs_atlas=AAL2_GLM_102_BOLD.mat';
        case 'GP',               atlas = 'AAL2_GP_EMPA_GLM_102'; what = 'GP';   gen = '2021'; name = 'PETHs_atlas=AAL2_GP_EMPA_GLM_102_GP.mat';
        case {'GP_sprite', 'GP_interaction', 'GP_termination'}
                                 atlas = 'AAL2_GP_EMPA_GLM_102'; what = set;    gen = '2021'; name = ['PETHs_atlas=AAL2_GP_EMPA_GLM_102_' set '.mat'];
        case 'GP_Brodmann',      atlas = 'Brodmann';             what = 'GP';   gen = '2022'; name = 'PETHs_atlas=Brodmann_what=GP__.mat';
        case 'GP_AAL3v1_neuron', atlas = 'AAL3v1_neuron';        what = 'GP';   gen = '2022'; name = 'PETHs_atlas=AAL3v1_neuron_what=GP__.mat';
        otherwise, error('unknown PETH set %s', set);
    end
    t0 = tic;
    gen_PETHs(atlas, '', 0, 0, what, false, false, subjects, gen);
    src = fullfile(get_mat_dir(false), sprintf('PETHs_atlas=%s_what=%s_%s%s_.mat', atlas, what, '', ''));
    out = fullfile(get_mat_dir(false), name);
    if ~isempty(subjects)
        out = strrep(out, '.mat', sprintf('_subjects=%s.mat', strjoin(arrayfun(@num2str, subjects, 'UniformOutput', false), '-')));
    end
    if ~strcmp(src, out), movefile(src, out); end
    fprintf('gen_PETHs %s: %.1f min -> %s\n', set, toc(t0) / 60, out);
end
