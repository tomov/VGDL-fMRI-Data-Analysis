# Containers

## `tomov2023-repro` (MATLAB Runtime + compiled analysis code + Tetrad) — tiers 1–2

The image contains the MATLAB Runtime R2021a (free; no license needed), the analysis code compiled with
MATLAB Compiler R2021a (`build_compiled.m`), SPM12 r6906 (+ one r6913 file), the bundled toolboxes, Java 11 and
Tetrad 6.9.0 (Fig. 7), and Graphviz. Size: ~9.4 GB (the Runtime itself is ~8 GB).

### Get the image
- Load the saved image shipped with the dataset:
  `docker load -i <ds004323>/derivatives/tomov2023repro/containers/tomov2023-repro_0.5.docker.tar`
  (it loads as `localhost/tomov2023-repro:0.5`; `docker tag localhost/tomov2023-repro:0.5 tomov2023-repro` to use the commands below as written)
- Alternative: pull the same image from Docker Hub (pin the digest for exact reproducibility):
  `docker pull tomovm/tomov2023-repro@sha256:6a886048226d117702bdfa95d1d98cf7ee974647018905c0671f574bab2fe948` (tag `tomovm/tomov2023-repro:0.5`);
  Apptainer: `apptainer pull tomov2023.sif docker://tomovm/tomov2023-repro@sha256:6a886048226d117702bdfa95d1d98cf7ee974647018905c0671f574bab2fe948`
- Or build it (needs the compiled app in `docker/app/tomov2023`, which requires MATLAB + MATLAB Compiler R2021a):
  ```bash
  matlab -batch "addpath('docker'); build_compiled(pwd, '/path/to/private/spm12_copy', 'docker/app')"
  docker build -f docker/Dockerfile -t tomov2023-repro .
  ```
  `build_compiled` modifies the SPM folder it is given (as SPM's own `spm_make_standalone` does), so pass a
  private copy made with `tools/get_spm12.sh /path/to/private/spm12_copy`.
- Apptainer/Singularity: `apptainer build tomov2023.sif docker-archive://tomov2023-repro_<ver>.docker.tar`,
  then replace `docker run --rm -v A:B` by `apptainer run -B A:B tomov2023.sif`.

### Run
```bash
docker run --rm -v /path/to/ds004323:/data:ro -v $PWD/out:/out tomov2023-repro "make_figures()"
docker run --rm -v /path/to/ds004323:/data:ro -v $PWD/out:/out tomov2023-repro \
       fig7 /data/derivatives/tomov2023repro/tier1_figure_source/tetrad /out/fig7 --compare
docker run --rm tomov2023-repro                      # usage
```
Any MATLAB statement can be passed (several are run in order), e.g. tier-2 steps:
`"ccnl_fmri_glm(vgdl_expt(), 102, 1)"`. Environment variables (`-e TOMOV2023_...=...`) configure paths;
see `../README.md`.

### Tested
Image 0.5 (2026-12-15), rootless Podman 4.9 on Linux: all 42 tier-1 panels ok, Fig. 7A/7B identical to the
original Tetrad session. Apptainer (`.sif` built from the saved tar, run as an ordinary user): a tier-2 GLM via
`tools/tier2/run_stage.sh` matches the plain-MATLAB run within 3e-5. See `../REPRODUCIBILITY.md`.

## `tomov2023-repro-python` (`Dockerfile.python`) — EMPA, HRR, DDQN, PCA/VAE (tiers 2–3)

See `../python/README.md`. Saved image: `derivatives/tomov2023repro/containers/tomov2023-repro-python_0.5.docker.tar`
(`docker load -i ...`, loads as `localhost/tomov2023-repro-python:0.5`), or
`docker pull tomovm/tomov2023-repro-python@sha256:ab1d3bc7a43c4a3155111e411915055bccaf9a36fa8b73b1f6e87d58b1bcfcb4` (tag `:0.5`). Or build with
`docker build -f docker/Dockerfile.python --ignorefile docker/Dockerfile.python.dockerignore -t tomov2023-repro-python .`
(Podman; with Docker BuildKit, the file `docker/Dockerfile.python.dockerignore` is picked up automatically).
