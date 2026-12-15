# Reproducibility report

What has been verified, how, and what is known to differ. Status as of 2026-12-14.

## Tier 1 (figure-source data → figures)

**Test:** `make_figures()` on all 41 data panels listed in `figures/manifest.tsv`, run against the staged
`derivatives/tomov2023repro/tier1_figure_source/` (3.2 GB), with only `TOMOV2023_DATASET` and an output
directory set. It was run three ways:

| runtime | result |
|---|---|
| MATLAB R2021a + SPM12 r6906 (plain source) | 41/41 ok |
| compiled app on MATLAB Runtime R2021a (outside a container) | 41/41 ok |
| Docker/Podman image (MATLAB Runtime R2021a) | see `docker/README.md` |

**Compiled vs plain MATLAB.** Every panel's console log (all statistics the figure scripts print: t, p,
BIC, PXP, ANOVA, sign-rank, correlations, cluster tables) was compared after removing paths and timings.
The logs are identical except for warning formatting and the ANOVA tables. The compiled app prints those
tables as text because MATLAB Compiler cannot package the table window.

**Data provenance.** The tier-1 file set was determined automatically, not by hand. Every panel was run
under `strace` and every file it opened was recorded (`tools_dev/parse_strace.py`). The shipped files are
those files, unmodified: 42 files traced, plus `VGDL_fMRI/rsaOutput/SPM.mat` and the Fig. 7 Tetrad inputs.
All `.mat` files are copied unchanged from the lab's archived `mat_from_lab` (2023); `SHA256SUMS` lists their checksums.

### Comparison with the published figures

| panel | check | result |
|---|---|---|
| 4B (+ Table S3) | cluster table vs Table S3 | **identical**: same 16 clusters, peaks, extents, t-values |
| 4C/4D (+ S7E/F) | PETHs regenerated from the preprocessed BOLD + GLM 102 with `gen_PETHs` (tier-2 step, all 32 subjects, 1.5 h) vs the archived `PETHs_atlas=AAL2_GLM_102_BOLD.mat` | **bit-identical** (`activations`, `counts`, BOLD matrix `Y`, filters `K`,`W`; only stored paths differ) |
| 2C, 3C, 4C/D, 5B, 6B/C, S1A, S1C, S2A–C, S4, S5, S6, S8A–F | regenerated SVG vs the original SVG saved by the same script in 2022 (`~/mat_vgdl/svg`, 31 files) | visually identical (only font rendering differs); spot-checked side by side: 2C, 3C, 5B, S2C, S1C, S8A |
| 7A, 7B | headless Tetrad 6.9.0 IMaGES vs graphs stored in the original GUI session | **identical** (nodes, edges, orientations; 30 and 26 edges) |
| 3B, 6A, S3A/B, S7B–D | thresholded maps and cluster tables (p<0.001, cluster-FWE 0.05) | regenerated; rendering differs (see below) |

### Known differences (cosmetic)

- **Brain maps.** The paper's brain-map panels are bspmview GUI screenshots. Here they are rendered as
  axial slice montages, plus a thresholded NIfTI and a cluster table. Thresholds and cluster correction
  use the same code (`ccnl_extract_clusters`, a reimplementation of bspmview's correction). For the
  GP encoding maps, smoothness comes from the same group `SPM.mat` the original analysis used
  (`rsaOutput/SPM.mat` = `glmOutput/model3/con1_all/SPM.mat`).
- **S1C**: the example HRR vectors are random draws, so the HRR heat map can differ in detail. The
  correlation matrix and kernel shown are the same.
- Fonts and line widths differ slightly between MATLAB versions and renderers.

### Issues found and fixed while building the release (for transparency)

- `masks/*.nii` were git-ignored in the original repository; the 123 mask files are now included.
- Workspace `.mat` files saved by `agg_gp_CV` contain an old `EXPT` struct with cluster paths. Map saving no
  longer depends on it.
- **Compiled builds only.** SPM bundles FieldTrip, whose `external/stats` folder contains replacements for
  Statistics Toolbox functions. In a compiled app these shadowed the real ones: FieldTrip's `tcdf`
  underflowed to p = 0 where MATLAB gives 3e-17, which crashed S6. The build now excludes those folders,
  and a check (`docker/build_compiled.m` comments) lists the remaining name collisions, all harmless.

## Tier 2 (BIDS BOLD + shipped model outputs → figure-source files → figures)

### Preprocessing from the OpenNeuro BIDS data (`matlab/pipeline/repro_t2_preproc.m`)

Tested end to end (download BIDS runs from OpenNeuro, preprocess with the shipped per-subject parameters,
compare every volume with the original `swurunNNN.nii`):

| subject | runs | motion params vs original | voxelwise max abs diff (values ~18,000, int16) | min corr over volumes | time |
|---|---|---|---|---|---|
| sub-01 | 6 | ≤ 4e-7 | 1 (volumes 1, 142, 283 checked) | 1.00000000 | 87 min |
| sub-09 (no run 6) | 5 | ≤ 2e-7 | 1–8 (all 1415 volumes) | 1.00000000 | 66 min |

### Stages 2+ (preprocessed BOLD + shipped model outputs -> figure-source files)

Drivers: `matlab/pipeline/repro_t2_*.m`. Every stage runs with `TOMOV2023_MONGO=off`, writes only
under `TOMOV2023_WORK_DIR` / `TOMOV2023_MAT_DIR`, and links read-only inputs from
`derivatives/tomov2023repro/tier2_model_outputs/` (`repro_t2_link_inputs`). Validation (2026-12-14/15)
used the original preprocessed BOLD (symlinked) as input and compared against the original, read-only
outputs (`glmOutput/`, `mat_from_lab/`). Logs: `repro_release_work/t2_work/logs/`.

| stage (driver) | test | result |
|---|---|---|
| multis (cache) | all 12 GLMs x 183 runs: shipped `vgdl_create_multi_glm*` vs the `multiN.mat` SPM actually used | 2196/2196 identical |
| first-level GLMs (`repro_t2_glm`) 1, 9, 102-106, 109, 120-122, 196 | subjects 1 and 2 | design matrix, regressor names, df, SPM mask identical; X differs <= 6e-13; every beta/ResMS/RPV within float32 rounding (max diff / image max <= 9e-8; a few images bit-identical) |
| group contrasts (`repro_t2_con`) 102 (20 con.), 196 (5 con., subject 15 excluded) | on the original subject GLMs | subject con images bit-identical; group spmT/beta bit-identical with the original (shuffled) subject order, now the default (any other order: <= 1e-6) |
| GP fits (`repro_t2_gp_fit`) | subject 1: EMPA sprite, EMPA theory not projected, game, PCA (vs archived fits), VAE e1k, by-game EMPA (vs archived aggregate / by-game ROI file) | r_CV max diff 1e-13 to 4e-9; logmarglik rel. diff <= 1e-12; deterministic (fast=1: no hyperparameter search, no random numbers) |
| GP fits with saved predictions (`repro_t2_gp_fit` `EMPA_theory_Yhat`, `EMPA_theory_Yhat_2022`) | subjects 1, 2 (2021 kernels); subject 1 (2022 kernels) | r_CV within 1e-12 of the archived fits / aggregate row; ~33 min, ~12 GB RAM, 8.2 GB output file each |
| aggregation (`repro_t2_agg_gp`) | EMPA theory (3B/6A), EMPA no-project (S3B), game (S3A), PCA, from the 32 archived fits | bit-identical (PCA: 4e-12) |
| ROI fractions (`repro_t2_gp_rois`) | `_neuron` (21 ROIs, grouped), `_approachavoid`, `s4c` (`_grouped_25M_e1k`), from the archived fits | all 4 files bit-identical (`repro_t2_compare_tier1`). DDQN columns are copied from the tier-1 ROI files until tier-3 DDQN-PCA fits exist (rebuilding them from the shipped DDQN-PCA aggregates reproduces 4 of 6 columns; `all` and `linear1` differ) |
| PETHs (`repro_t2_peths`) | BOLD, subject 1, on regenerated GLM 9; GP (subjects 1, 2), GP_Brodmann and GP_AAL3v1_neuron (subject 1) on regenerated saveYhat fits | counts identical; BOLD within 3e-14, GP variants within 4e-13 |
| GLM BIC/BMS (`repro_t2_glm_bic_bms`) | 32 subjects | BICs bit-identical; PXPs within 2e-4 (Monte-Carlo in `bms`, unseeded) |
| S6 betas (`repro_t2_confirmatory_betas`) | subjects 1, 2 | 14/16 ROIs bit-identical, others within 1e-16 |
| Fig 7 tables (`repro_t2_tetrad_betas`) | subjects 1, 2, GLMs 109/120/121/122 | Tetrad TSVs byte-identical |
| S8A/B (`repro_t2_corr_hrr`) | 32 subjects | explained variance within 1e-13; correlations of plotted PCs 1-30 within 2e-14; PCs 94-100 differ (rank ~110 matrix, ill-conditioned eigenvectors) |
| S5 (`repro_t2_learning`) | 32 subjects, no MongoDB | 108/108 arrays bit-identical |
| 2C, S1A (`repro_t2_behavior`) | `show_figure/plot_behavior_{1-11,12-32}_dqn1200.mat`, `plot_learning_subj12_ablations2.mat` from the shipped score caches + DDQN eval_1200 CSVs, no MongoDB | every saved variable bit-identical (except figure-handle numbers `h`, `hh`; Mongo/graphics objects `conn`, `ans`, `ax` not saved). S1A matches with the default `s1a_snapshot=true`, which drops 19 eps-greedy Zelda level-9 episodes missing from the hand-saved file; with them, only steps after 9687 of that game differ (the plotted range ends at 1703). `make_figures({'2C','S1A'})` renders both panels. Logs: `repro_release_work/t2_behavior_test/logs/` |

### Pipeline additions (2026-12-15)

- `tools/tier2/run_stage.sh` (one stage, MATLAB / Apptainer / Docker backends) and
  `tools/tier2/submit_slurm.sh` (whole pipeline as a Slurm dependency graph; `--dry-run` checked).
- GP PETHs per subject: `repro_t2_peths(set, s)` then `repro_t2_merge_peths(set)`, so each 8 GB
  saveYhat fit can be deleted right after use. Merge of subjects 1 and 2 vs the paper's file: activations
  within 3.4e-13, counts identical.
- S4C loads the initial-submission ROI file (`..._grouped_25M_e1k.mat`): `repro_t2_gp_rois('s4c', ...)`
  rebuilds it (bit-identical on the archived fits); its 6 raw-DDQN columns (not plotted in S4C) are
  copied from tier 1.
- S4D-G by game: the DDQN column needs tier-3 DDQN kernels; without them it is copied from the tier-1
  file (the EMPA, PCA and VAE columns are recomputed).
- `repro_t2_link_tier1` (before `make_figures`) links the tier-1 files that tier 2 does not recompute and
  lists them in `tier1_fallbacks.txt`; `repro_t2_compare_tier1` compares every recomputed file with tier 1.

### End-to-end test from the OpenNeuro BOLD (subjects 1 and 9, 2026-12-15)

Fresh work directory, only the BIDS BOLD of sub-01/sub-09 plus the shipped `tier2_model_outputs`, all
stages run through `tools/tier2/run_stage.sh` (MATLAB backend) as Slurm arrays. Every stage exited 0.
Cost per subject: preproc 1.1-1.5 h, 12 GLMs 0.6-0.9 h, 8 GP fits 2.3-3.2 h, by-game GP fits ~1.1 h,
saveYhat fits + PETHs 2.0-2.6 h (1 core; peak RAM < 32 GB). Compared with the paper's outputs:

| stage | result |
|---|---|
| preprocessing (`swurun*.nii`, every 35th volume) | max diff 1 int16 unit (sub-09 run 4: 5), r = 1.00000000 |
| 12 GLMs | identical design matrices (max diff 2e-7) and masks (0 voxels differ); betas within 1% relative |
| EMPA / game GP fits (r_CV) | median diff 1e-5, corr ≥ 0.99999, max diff ≤ 0.04 |
| PCA GP fit (r_CV) | median diff 1e-5, corr 0.9995; a few voxel-folds differ by up to 0.32 (sensitive to hyperparameter optimisation) |
| VAE GP fit vs the published aggregate row | max diff 9e-4 |
| per-subject GP PETHs (6 sets) vs the paper's rows | max diff ≤ 2e-3, trial counts identical |
| by-game ROI summaries (theory, PCA, VAE) | max diff ≤ 4e-4 |

The residual differences come from the preprocessing (SPM12 r6906 rebuilt today vs the 2021 lab
install; ≤ a few int16 units), and propagate as expected. Test script: `tests/t2_e2e_check.m`
(development repository).

Container backend: the same GLM (GLM 1, subject 1) run through `run_stage.sh` with `TOMOV2023_BACKEND=apptainer`
(image 0.5 converted to `.sif`, compiled MATLAB Runtime, no licence) took 4 min and matches the MATLAB-backend run
within 3e-5 (63 images; float rounding of the compiled runtime).

## Tier 3 and known limitations

See `skills/tomov2023-tier2-from-model-outputs` and `skills/tomov2023-tier3-from-scratch`, and the
"Validation" sections of `python/README.md` and `python/theories/README.md`. Known limitations:

- **HRR kernels** use unseeded random draws, so regenerated kernels (and the GP encoding results computed
  from them) match the published ones statistically, not bit for bit.
- **The headline EMPA encoding fits** (Fig. 3, S3, S4) used HRR kernels made in August 2021 by an older
  `HRR.py` (`python/hrr/legacy_94e980ab/`) from the `regressors` collection.
- **The saved GP predictions** (`saveYhat=1` fits) behind 6B/C and S8C–F were not archived. Tier 1 ships the
  PETHs computed from them; tier 2 recomputes them.
- **DDQN**: the evaluation used `reward_histories_25M_eval_1200` (timeout 1200).

## De-identification of shipped files (2026-12-15)

No raw imaging beyond what ds004323 already contains is shipped. The only files derived from the original
(non-defaced) T1 are, per subject, `preproc_params/sub-NN/wBrain.nii` (skull-stripped brain mask in MNI space;
~2% nonzero voxels in a nose/eyes/mouth box) and `y_struct.nii` (SPM forward deformation field, no intensities).
The deformation fields were de-identified with `tools/deid/mask_deformation.m`: unchanged within 25 mm of the
brain mask (the reach of the 8 mm smoothing kernel), replaced by a single affine fit elsewhere (68-75% of voxels
kept). Even in the originals, the face region departed from an affine map by only 2-6 mm, almost uniformly
(5 subjects measured), i.e. the fields carry no facial detail; masking removes this residue from 33-66% of the
face box and the whole lower head.

Validation (subject 1, preprocessing + GLM 1 with the masked vs original field): smoothed BOLD identical inside
the GLM mask (max diff 0); GLM mask 266,679 vs 266,675 voxels; betas differ by at most 1.1e-4 of the image
maximum (through SPM's whole-image global scaling). This is far below the preprocessing differences reported above.
