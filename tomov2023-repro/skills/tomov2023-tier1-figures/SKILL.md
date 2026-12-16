---
name: tomov2023-tier1-figures
description: Regenerate every data-based figure panel of Tomov et al. (2023, Neuron) from the plot-ready figure-source files shipped in OpenNeuro ds004323 (tier 1). Use when asked to reproduce, re-plot or check any figure/panel of this paper from the released derivatives. Takes minutes; no cluster needed.
---

# Reproduce the figures of Tomov et al. 2023 from tier-1 figure-source data

Tier 1 = re-plot every data panel from `derivatives/tomov2023repro/tier1_figure_source/`
(~3 GB of plot-ready .mat/.nii/.tsv files, exactly the files the original figure code read).
No fMRI model fitting happens here. For recomputing those files see the
`tomov2023-tier2-from-model-outputs` and `tomov2023-tier3-from-scratch` skills.

## 1. Get the data and code

Only these parts of ds004323 are needed (no raw BIDS images):
```bash
# with the OpenNeuro CLI, DataLad, or aws s3 (anonymous):
aws s3 sync --no-sign-request s3://openneuro.org/ds004323/code/repro            ds004323/code/repro
aws s3 sync --no-sign-request s3://openneuro.org/ds004323/derivatives/tomov2023repro/tier1_figure_source \
                                  ds004323/derivatives/tomov2023repro/tier1_figure_source
cd ds004323/code/repro
```
Check: `tier1_figure_source/` should contain ~50 `.mat` files, `VGDL_fMRI/` (a few GLM
group maps) and `tetrad/` (Fig. 7 inputs). The repository layout is described in `README.md`.

## 2. Choose a runtime

**Option A: container (recommended; no MATLAB license).** Load or build the image:
```bash
docker load -i $DS/derivatives/tomov2023repro/containers/tomov2023-repro_0.5.docker.tar   # shipped with ds004323
docker tag localhost/tomov2023-repro:0.5 tomov2023-repro                                   # podman-saved name
# alternative (same image, from Docker Hub):
#   docker pull tomovm/tomov2023-repro@sha256:6a886048226d117702bdfa95d1d98cf7ee974647018905c0671f574bab2fe948 && docker tag tomovm/tomov2023-repro@sha256:6a886048226d117702bdfa95d1d98cf7ee974647018905c0671f574bab2fe948 tomov2023-repro
# or build it:
docker build -f docker/Dockerfile -t tomov2023-repro .   # needs docker/app/tomov2023 (compiled; see docker/README.md)
```
Apptainer/Singularity users (HPC; no root needed): `apptainer build tomov2023.sif docker-archive://$DS/derivatives/tomov2023repro/containers/tomov2023-repro_0.5.docker.tar`
(~20 min, 4.3 GB .sif), then `apptainer run -B $DS:/data:ro -B $PWD/out:/out tomov2023.sif "make_figures()"`.

**Option B: your own MATLAB** (R2021a validated; Statistics and Machine Learning Toolbox required):
```bash
tools/get_spm12.sh            # installs SPM12 r6906 + the one r6913 file into matlab/toolboxes/spm12
```

## 3. Run

Container:
```bash
DS=/abs/path/to/ds004323
mkdir -p out
docker run --rm -v $DS:/data:ro -v $PWD/out:/out tomov2023-repro "make_figures()"
docker run --rm -v $DS:/data:ro -v $PWD/out:/out tomov2023-repro \
    fig7 /data/derivatives/tomov2023repro/tier1_figure_source/tetrad /out/fig7 --compare
```
Own MATLAB (from `code/repro`):
```bash
export TOMOV2023_DATASET=/abs/path/to/ds004323 TOMOV2023_OUT_DIR=$PWD/out
matlab -batch "addpath('matlab'); tomov2023('make_figures()')"
fig7_tetrad/run_fig7.sh $TOMOV2023_DATASET/derivatives/tomov2023repro/tier1_figure_source/tetrad out/fig7 --compare
```
A subset: `make_figures({'4B','4C','S6'})`. Panel ids and the script/case producing each are in
`figures/manifest.tsv`. Expect ~5 min for all panels.

## 4. Check the results

- `out/make_figures_summary.csv`: one row per panel; every `status` must be `ok`.
- `out/<panel>/`: `*.png`/`*.svg` for plotted panels; for brain maps `<panel>_clusters.csv`
  (cluster table: region, extent, peak t, MNI), `<panel>_clusterFWE.nii`, `<panel>_slices.png`;
  `console.log` with every statistic the original script printed.
- Fig. 7: `run_fig7.sh --compare` prints `IDENTICAL` for 7A and 7B when the headless IMaGES graph equals
  the graph stored in the original Tetrad session.
- Compare against the paper with `REPRODUCIBILITY.md`, which lists, per panel, the expected key
  numbers (e.g. cluster peaks of Table S3 for 4B) and known cosmetic differences.

## Notes and pitfalls

- Brain-map panels are rendered headlessly as axial slice montages. The paper used the bspmview
  GUI (surface/slice screenshots), so layout and colormap differ; thresholds (voxel p<0.001,
  cluster-FWE alpha 0.05, df=31) and cluster tables are identical.
- Figures 1, 2A/B, 3A, 4A, 5A and S1B are diagrams (not data) and are not regenerated.
- All file paths are set with `TOMOV2023_*` environment variables (see `README.md`). If you see
  "file not found", check `TOMOV2023_DATASET` points at the dataset root (the directory containing
  `derivatives/`).
- The code never writes into the dataset; outputs go to `TOMOV2023_OUT_DIR` only.
