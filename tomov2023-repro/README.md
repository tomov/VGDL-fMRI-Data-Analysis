# Reproducing Tomov et al. (2023), *Neuron* — "The neural architecture of theory-based reinforcement learning"

This directory contains the code needed to regenerate every data-based figure panel of
Tomov, Tsividis, Pouncy, Tenenbaum & Gershman (2023) from OpenNeuro dataset **ds004323**.
The pipeline is organized into three tiers, ordered from cheapest to most expensive:

| tier | starts from | produces | cost |
|---|---|---|---|
| **1** | `derivatives/tomov2023repro/tier1_figure_source/` (plot-ready .mat/.nii/.tsv) | all figure panels | minutes, laptop |
| **2** | raw BIDS + `derivatives/tomov2023repro/tier2_model_outputs/` (model outputs: theory strings, HRR/feature kernels, regressors, preprocessing parameters, ...) | tier-1 figure source → figures | days on a cluster |
| **3** | raw BIDS + behavioral database only | model outputs (EMPA inference/simulation, DDQN training/replay, PCA/VAE, HRR) → tier 2 → tier 1 | weeks on a cluster (GPU for DDQN) |

## Quick start (tier 1)

Two ways to run the same MATLAB code:

**A. Container (no MATLAB license needed; uses the free MATLAB Runtime R2021a).**
```bash
# load the image shipped with the dataset (9.4 GB; Apptainer/Singularity: see docker/README.md)
docker load -i /path/to/ds004323/derivatives/tomov2023repro/containers/tomov2023-repro_0.5.docker.tar
docker tag localhost/tomov2023-repro:0.5 tomov2023-repro
# alternative: docker pull tomovm/tomov2023-repro:0.5 && docker tag tomovm/tomov2023-repro:0.5 tomov2023-repro
docker run --rm -v /path/to/ds004323:/data:ro -v $PWD/out:/out tomov2023-repro "make_figures()"
docker run --rm -v /path/to/ds004323:/data:ro -v $PWD/out:/out tomov2023-repro fig7 /data/derivatives/tomov2023repro/tier1_figure_source/tetrad /out/fig7
```

**B. Your own MATLAB (R2021a used for the paper's reproduction; newer releases should work but are untested).**
```bash
tools/get_spm12.sh                         # SPM12 r6906 + one r6913 file, exactly as used in the paper
export TOMOV2023_DATASET=/path/to/ds004323
export TOMOV2023_OUT_DIR=$PWD/out
matlab -batch "addpath('matlab'); tomov2023('make_figures({''4B'',''4C''})')"
```
Required MATLAB toolboxes: Statistics and Machine Learning. All other dependencies
(ccnl-fmri, gpml 4.2, mfit, ktaub, helpers) are bundled in `matlab/toolboxes/`.

Outputs go to `$TOMOV2023_OUT_DIR/<panel>/` (PNG + SVG for each figure, console log,
and for brain maps the thresholded NIfTI + cluster table), plus a `make_figures_summary.csv`.

## Where things are

| what | canonical copy | also at |
|---|---|---|
| code (this folder) | OpenNeuro ds004323 `code/repro/` | GitHub, branch `tomov2023-repro` of [tomov/VGDL-fMRI-Data-Analysis](https://github.com/tomov/VGDL-fMRI-Data-Analysis/tree/tomov2023-repro) (folder `tomov2023-repro/`; without the compiled binary). The edits to the model code are also on branch `tomov2023-repro` of [tomov/RC_RL](https://github.com/tomov/RC_RL/tree/tomov2023-repro) (DDQN) and [tsividis/vgdl](https://github.com/tsividis/vgdl/tree/tomov2023-repro) (EMPA/HRR) |
| data | OpenNeuro ds004323 `derivatives/tomov2023repro/` (checksums in `SHA256SUMS`) | — |
| container images | OpenNeuro ds004323 `derivatives/tomov2023repro/containers/` | Docker Hub `tomovm/tomov2023-repro:0.5`, `tomovm/tomov2023-repro-python:0.5` (same images; digests in `docker/README.md`) |

## Layout

```
matlab/analysis/     analysis code from the paper's repository (paths and database credentials made configurable)
matlab/headless/     non-GUI replacements for the interactive viewers (bspmview/ccnl_view)
matlab/pipeline/     tier-2/3 drivers (preprocessing, GLMs, GP encoding fits, PETHs, ...)
matlab/toolboxes/    bundled third-party MATLAB toolboxes
matlab/spm_patch/    the single SPM12 file that differs from r6906
figures/             manifest.tsv (panel -> script) and make_figures.m
fig7_tetrad/         headless Tetrad 6.9.0 IMaGES for Fig. 7 (+ GUI reference graphs)
python/              EMPA, HRR kernels, DDQN, PCA/VAE features, theory-string converter
docker/              Dockerfile (MATLAB Runtime + compiled app), Dockerfile.python, build_compiled.m
skills/              agent skills: step-by-step instructions for reproducing each tier
tools/               helper scripts
```

## Configuration

All paths are set by environment variables (see `matlab/analysis/repro_config.m`):

| variable | default | meaning |
|---|---|---|
| `TOMOV2023_DATASET` | — | root of the ds004323 download |
| `TOMOV2023_MAT_DIR` | `$DATASET/derivatives/tomov2023repro/tier1_figure_source` | figure-source / intermediate .mat files |
| `TOMOV2023_MODEL_DIR` | `$DATASET/derivatives/tomov2023repro/tier2_model_outputs` | model outputs |
| `TOMOV2023_WORK_DIR` | `$PWD/tomov2023_work` | scratch for tier-2/3 outputs |
| `TOMOV2023_EXPT_DIR` | `$WORK_DIR/VGDL_fMRI` | experiment tree (subjects/, glmOutput/) as expected by ccnl-fmri |
| `TOMOV2023_OUT_DIR` | `$WORK_DIR/figures` | figure outputs |
| `TOMOV2023_SPM_DIR` | `matlab/toolboxes/spm12` | SPM12 location (plain-MATLAB route) |
| `TOMOV2023_MONGO_*` | localhost, no auth | MongoDB restored from `behavior/` (tiers 2–3 only) |

## Status and known deviations

See `REPRODUCIBILITY.md` for per-panel validation against the published figures and
the list of known deviations (e.g. panels whose upstream intermediates were lost and are
regenerated at tier 2, and stochastic steps that reproduce only statistically).
