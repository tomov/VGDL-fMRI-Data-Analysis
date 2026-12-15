---
name: tomov2023-tier2-from-model-outputs
description: Recompute the fMRI figure-source files of Tomov et al. (2023, Neuron) from the raw BOLD runs in OpenNeuro ds004323 plus the shipped model outputs (tier 2), i.e. preprocessing, first-level GLMs, group contrasts, GP encoding models, ROI analyses, PETHs, GLM comparison and Fig. 7 tables, then re-plot the figures. Use when asked to rerun or verify the paper's fMRI analyses (not just re-plot them). Needs a Slurm cluster or a lot of patience (~450 core-hours, ~1 TB scratch for all 32 subjects).
---

# Recompute the fMRI analyses of Tomov et al. 2023 (tier 2)

Tier 2 starts from the BIDS BOLD runs (`sub-*/func/*_bold.nii.gz`) and the shipped, precomputed
model outputs in `derivatives/tomov2023repro/tier2_model_outputs/` (GLM regressors, event tables,
EMPA theory HRR kernels, PCA/VAE feature kernels, preprocessing parameters). It recomputes every
fMRI-derived figure-source file and then plots the figures. Model simulations themselves (EMPA, DDQN,
VAE training; theory HRR kernels from theory strings) are tier 3 (`tomov2023-tier3-from-scratch`).
To only re-plot, use `tomov2023-tier1-figures`.

Everything here was validated against the original outputs (`REPRODUCIBILITY.md`, "Tier 2"):
preprocessed images within int16 rounding (r = 1.00000000), GLMs within float32 rounding, group maps,
aggregates, ROI fractions, S5, S6 and Fig 7 tables bit-identical, PETHs within 4e-13. The known,
expected differences: Monte-Carlo BMS exceedance probabilities (Fig 5B/Table 1 PXPs, ~1e-4) and
the ill-conditioned PCs 94-100 in S8A/B (not plotted).

## 0. Ground rules

- Run on compute nodes, never on a login node. Start with ONE subject (step 3) before submitting all.
- Inputs are read-only. Everything tier 2 writes goes under `TOMOV2023_WORK_DIR` (required); the
  drivers assert they never write into the dataset.
- No MongoDB is needed (`TOMOV2023_MONGO=off` is set by the runner; every query uses shipped caches).

## 1. Get the data and code (~150 GB)

```bash
D=ds004323
aws s3 sync --no-sign-request s3://openneuro.org/$D/code/repro $D/code/repro
aws s3 sync --no-sign-request s3://openneuro.org/$D/derivatives/tomov2023repro $D/derivatives/tomov2023repro
aws s3 sync --no-sign-request s3://openneuro.org/$D/ $D/ --exclude "*" --include "sub-*/func/*task-gameplay*_bold.nii.gz" \
    --include "sub-*/anat/*" --include "*.json" --include "*.tsv"
```
For a single-subject test only `sub-01/` is needed. Check: `tier2_model_outputs/` holds
`glm_inputs/`, `hrr_kernels/`, `feature_kernels/`, `preproc_params/` (32 subjects), `gp_fits/`
(fallback aggregates) and `theory_strings/`; `tier1_figure_source/` is used for the figures that
tier 2 does not recompute and for comparison.

## 2. Choose a backend

`code/repro/tools/tier2/run_stage.sh "<matlab statement>"` runs any stage with the right environment:

| `TOMOV2023_BACKEND` | needs |
|---|---|
| `matlab` (default) | MATLAB (R2021a validated; Statistics and Machine Learning Toolbox) + SPM12: run `tools/get_spm12.sh` once |
| `apptainer` | `TOMOV2023_IMAGE=/path/tomov2023-repro.sif` (`apptainer build tomov2023-repro.sif docker-archive://tomov2023-repro_<ver>.docker.tar`) |
| `docker` / `podman` | the loaded image (`TOMOV2023_IMAGE`, default `tomov2023-repro:latest`) |

```bash
export TOMOV2023_DATASET=/abs/path/ds004323 TOMOV2023_WORK_DIR=/abs/scratch/tomov2023_t2
```
Other variables (`TOMOV2023_MAT_DIR`, `_EXPT_DIR`, `_OUT_DIR`, `_MODEL_DIR`) default to
`<work>/mat`, `<work>/VGDL_fMRI`, `<work>/figures` and the shipped tier-2 dir.

## 3. Smoke test on one subject (do this first; ~10 h of one core, ~30 GB)

```bash
cd $TOMOV2023_DATASET/code/repro
R=tools/tier2/run_stage.sh
$R "repro_t2_preproc(1)"                    # ~1.5 h, 12 GB RAM -> <work>/VGDL_fMRI/subjects/<dir>/preproc/swurun*.nii
$R "repro_t2_glm([1 9 102], 1)"             # ~1 h
$R "repro_t2_gp_fit(1, 'EMPA_theory')"      # ~0.5 h, 20 GB RAM
$R "repro_t2_peths('BOLD', 1)"              # ~5 min -> <work>/mat/PETHs_atlas=AAL2_GLM_102_BOLD_subjects=1.mat
```
Per-subject outputs can be compared to the paper's numbers directly: e.g. in MATLAB,
`A = load('<work>/mat/PETHs_atlas=AAL2_GLM_102_BOLD_subjects=1.mat'); B = load('<tier1>/PETHs_atlas=AAL2_GLM_102_BOLD.mat');`
and compare `A.activations(m).theory_change_flag(1,:)` with `B.activations(m).theory_change_flag(1,:)`
(expect <= 1e-13). The GP fit's `r_CV` agrees with row 1 of `rs` in
`tier1_figure_source/agg_gp_CV_us=1_glm=1_model=EMPA_theory_nsamples=100_project=1_fast=1.mat`
(mean over partitions, <= 1e-9). Inside Slurm, wrap each line in `sbatch -c 1 --mem 24G -t 4:00:00 --wrap "..."`.

## 4. Full run on Slurm

```bash
tools/tier2/submit_slurm.sh -p <partition> --dry-run        # inspect jobs, resources, dependencies
tools/tier2/submit_slurm.sh -p <partition> -m 10            # <= 10 concurrent tasks per stage
```
Stages and dependencies (each array task is one subject; `aftercorr` = task-by-task):

```
preproc[1-32] -> glm[1-32] -+-> gpfit[1-32] ----> agg ---------------------+
                            +-> gpbygame[1-32] -> rois (also needs gpfit) --+
                            +-> yhat[1-32] -----> peths (BOLD + merge GP) --+-> figures
                            +-> con (GLM 102, 196) -------------------------+
                            +-> group (BIC/BMS, S6, Fig 7 tables, S8A/B, S5)+
```
Costs (one core each): preproc 1.5 h/12 GB, glm 3-5 h/8 GB, gpfit ~4 h/24 GB, gpbygame ~2 h/24 GB,
yhat ~4 h/32 GB, group stages 1-5 h/16 GB. Total ~450 core-hours. Scratch: ~25 GB per subject
(preprocessed BOLD + GLMs) plus one 8 GB GP prediction file per running `yhat` task (each is
deleted after its PETHs are computed).

Rerunning: stages are idempotent per file. Resubmit a subset with `--stages "gpfit agg"` and
`-s 5,17` style subject lists (only the stages you list are chained).

## 5. Figures and checks

The `figures` stage runs `repro_t2_link_tier1(); make_figures()`:
- `repro_t2_link_tier1` symlinks every tier-1 figure-source file tier 2 did not recompute and writes
  the list to `<work>/mat/tier1_fallbacks.txt`. Expected entries: behaviour and model-only panels
  (Fig 2, S1, S2), DDQN learning curves, the DDQN-PCA GP aggregates/columns (they need tier-3 DDQN
  kernels) and the Tetrad tables of the unpublished `*_PreCG` variants. Anything fMRI-derived
  appearing in this list means a stage did not finish.
- Figures go to `<work>/figures/<panel>/`, with `make_figures_summary.csv`.
- `run_stage.sh "repro_t2_compare_tier1()"` compares every recomputed file with tier 1 and writes
  `<work>/mat/compare_tier1.csv`; expected differences are listed at the top of this file.
- Fig. 7: the recomputed Tetrad input tables are in `<work>/mat/tetrad/GLM_{109,120,121,122}/`.
  Run `fig7_tetrad/run_fig7.sh <work>/mat/tetrad <work>/figures/fig7 --compare` (Java 8+, Graphviz),
  or in the container: `apptainer exec -B <work> tomov2023-repro.sif /opt/tomov2023/entrypoint.sh fig7 <work>/mat/tetrad <work>/figures/fig7 --compare`.
  Expected: `IDENTICAL` for 7A and 7B. See `fig7_tetrad/README.md`.

## Pitfalls
- Fig S1A: the paper snapshot of `plot_learning` predates 19 zelda level-9 epsilon-greedy ablation episodes that are in the shipped `sim_results`. `repro_t2_behavior(panels, s1a_snapshot)` with `s1a_snapshot=true` (the default) sets `TOMOV2023_PLOT_LEARNING_SNAPSHOT=ablations2` to drop them, which reproduces the shipped `.mat` bit for bit; pass `s1a_snapshot=false` to include them (plotted range is identical either way).
- `TOMOV2023_WORK_DIR` must not be inside the dataset (the drivers refuse).
- Concurrent jobs need separate `TOMOV2023_RUN_DIR`s (the runner sets one per job/task); the analysis
  code rewrites `masks/` relative to the current directory.
- sub-09 has no run 6; it is excluded by design (as in the paper). Subject 15 is excluded only from
  GLM 196 (Fig S7B-D), also as in the paper.
- The original GP fits for the EMPA presets used the 2021 HRR kernels
  (`hrr_kernels/ncf2021`); the Sept-2022 fits (S4D-G, S8C/D) used `hrr_kernels/cannon_repro`. The
  presets in `repro_t2_gp_fit('list')` select the right ones; do not mix them.
- `bms` (GLM comparison) is unseeded Monte Carlo, so PXPs differ in the 4th decimal between runs.
- Plain-MATLAB runs on other versions/OSes may differ at the float-rounding level; the container is
  the reference.
