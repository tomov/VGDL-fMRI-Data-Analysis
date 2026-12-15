function repro_t2_confirmatory_betas(subjects)
% REPRO_T2_CONFIRMATORY_BETAS  Tier 2: Fig S6 -- mean GLM-102 betas of 21 regressors in the 16
% AAL2_GLM_102 ROIs (confirmatory_betas_for_masks('AAL2_GLM_102','',0,0) with the regressor list the
% paper used, which was never committed active; passed via the REPRO override arguments).
% Output: confirmatory_betas_for_masks_atlas=AAL2_GLM_102_cglm=102-102-...-102-.mat (betas{roi}(subj,reg)).
% Note: ccnl_get_beta_series matches names by substring ('up' also matches 'sprite_groups', 'sprites'
% matches 'new_sprites'/'killed_sprites', 'moved' matches 'avatar_moved', 'effects' matches
% 'effectsByCol'); kept as in the paper.
% Cost: ~2-4 h, 10 GB for 32 subjects (I/O bound).
    if nargin < 1, subjects = []; end
    repro_t2_env();
    regs = {'theory_change_flag', 'up', 'down', 'left', 'right', 'spacebar', 'new_sprites', 'killed_sprites', 'sprites', ...
            'non_walls', 'avatar_moved', 'moved', 'movable', 'collisions', 'effects', 'sprite_groups', 'changed', ...
            'avatar_collision_flag', 'effectsByCol', 'play_start', 'play_end'};
    confirmatory_betas_for_masks('AAL2_GLM_102', '', 0, 0, regs, repmat(102, [1 length(regs)]), subjects);
end
