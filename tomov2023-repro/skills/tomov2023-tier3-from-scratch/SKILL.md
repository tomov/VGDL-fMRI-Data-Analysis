---
name: tomov2023-tier3-from-scratch
description: Regenerate the model-derived inputs of Tomov et al. (2023, Neuron) from the behavioral data in OpenNeuro ds004323 (tier 3) - EMPA theory inference and simulated play, theory HRR kernels, DDQN training/evaluation and layer kernels, pixel-PCA and VAE kernels - and feed them into the tier-2 pipeline. Use when asked to rerun the computational models themselves rather than the fMRI analyses. Cluster-days to weeks; most steps need the MongoDB behavioral dump.
---

# Rerun the models of Tomov et al. 2023 (tier 3)

Tier 3 recreates what tier 2 takes as given (`derivatives/tomov2023repro/tier2_model_outputs/`).
Read `python/README.md` first: it is the reference for every entry point, its inputs, outputs,
resources and the paper figure it feeds, and lists the known gaps. This skill is the order of
operations and the checks. Expectations up front:

- **Exact (bit-level) reproduction is not possible for most of tier 3.** HRR token vectors, EMPA
  planning, DDQN training and VAE training are stochastic and were unseeded. Compare regenerated
  kernels/fits/figures with the shipped ones at the level of the paper's statistics (same maps,
  ROI rankings, model comparisons), not numerically.
- Theory **strings** are exact: `theory_strings/` reproduces every frame's theory (validated
  frame-by-frame against the database; `python/theories/README.md`).

## 0. Setup

```bash
cd ds004323/code/repro/python
# container (recommended): docker build -f docker/Dockerfile.python -t tomov2023-repro-python ..
# or the two conda envs (py2.7 for almost everything, py3.6 for pixel PCA / VAE): see README.md "Setup"
export TOMOV2023_WORK_DIR=/abs/scratch/tomov2023_t3
source repro_env.sh
smoke/run_smoke.sh            # 8 checks, ~10 min, no MongoDB; must all PASS before anything else
```
MongoDB (3.x or newer) with the behavioral dump, needed by everything except the theory-string HRR path:
```bash
mongod --dbpath $TOMOV2023_WORK_DIR/db --port 27017 --bind_ip 127.0.0.1 &      # compute node, not a login node
mongorestore --port 27017 ds004323/behavior/        # restores database heroku_7lzprs54
export TOMOV2023_MONGO_HOST=<that node> TOMOV2023_MONGO_PORT=27017
```
Shipped tier-3 inputs (`derivatives/tomov2023repro/tier3_model_inputs/`), restore/unpack only what a target needs:
```bash
T3=ds004323/derivatives/tomov2023repro/tier3_model_inputs
# EMPA simulated-play results + approach/avoid ratings (sim_results, approach_avoid; 14 MB) into the same DB
mongorestore --port 27017 --gzip --db heroku_7lzprs54 $T3/mongo_extra/heroku_7lzprs54/
# DDQN 25M weights (210 files, 0.6 GB): point runDDQN_eval.sh / fmri_agentReplay.py --agent-name=DQN at them
ls $T3/ddqn/model_weights_25M
# DDQN layer activations of the human replays (33,225 pickles, 11 GB gz, 71 GB unpacked) - lets DQN_layers_PCA.py
# skip the DQN replay step; filenames match the *_filename fields of Mongo dqn_regressors_25M
mkdir -p $TOMOV2023_WORK_DIR/layers && tar -xzf $T3/ddqn/layers_25M.tar.gz -C $TOMOV2023_WORK_DIR/layers
export TOMOV2023_LAYERS_DIR=$TOMOV2023_WORK_DIR/layers     # DQN_layers*.py fall back to it for missing absolute paths
```
The behaviour inputs (EMPA/DDQN score caches and the 25M eval reward histories) are already in tier 2
(`tier2_model_outputs/behavior/`); tier 3 only matters if you want to regenerate them.
Verify any shipped file against `derivatives/tomov2023repro/SHA256SUMS` (`sha256sum -c`).

## 1. Choose what to regenerate (cheapest first)

| target | entry point (python/README.md) | cost | replaces in tier 2 | feeds |
|---|---|---|---|---|
| theory HRR kernels from shipped theory strings (no Mongo) | `hrr/hrr_kernel_from_theory_strings.py` | not yet measured for a full subject (run 1 with 2 samples: 80 s) | `hrr_kernels/cannon_repro` | S2A/B, S4D-H, S8A/B |
| DDQN layer-PCA kernels | `empa/fmri_agentReplay.py --agent-name=DQN` then `ddqn/DQN_layers_PCA.py` | ~1 day/subject | adds `dqn_layers/` (the DDQN GP fits tier 2 cannot run) | 3B/C, S4A/B, S4D-G DDQN columns |
| pixel PCA / VAE kernels | `features/images_pca.py`, `PCA_projections.py`; `images_vae*.py`, `VAE_embeddings.py` | 1.5 days (PCA), GPU-days (VAE) | `feature_kernels/` | 3B/C, S4 |
| DDQN evaluation (behaviour) | `ddqn/rc_rl/runDDQN_eval.sh` (needs the 25M weights) | GPU-hours per game | DDQN reward histories | 2C, S1A |
| EMPA theory inference on human play | `empa/fmri_agentReplay.py --agent-name=EMPA` | days/subject, 60-140 GB | theory strings, GLM regressors (see gap 2 in README) | everything EMPA |
| EMPA simulated play | `empa/fmri_agentPlay.py` | up to 5 days x 6 games x 32 subjects, 140 GB | behaviour caches | 2C, S1A |
| DDQN training | `ddqn/rc_rl/runDDQN_training.sh` | GPU-weeks | 25M weights | all DDQN results |

Always run one subject (and for games, one game) first and check it before submitting arrays.
On shared clusters keep arrays throttled (`--array=1-32%5`) and poll the scheduler sparingly.

## 2. Plug results into tier 2

Tier-2 drivers read inputs through `TOMOV2023_MODEL_DIR`. Make a copy-on-write overlay instead of
editing the shipped tree:
```bash
M=$TOMOV2023_WORK_DIR/model_outputs
cp -rs $DS/derivatives/tomov2023repro/tier2_model_outputs/. $M/      # symlink farm
# replace links by regenerated files, e.g. HRR kernels:
ln -sf $TOMOV2023_WORK_DIR/VGDL/mat/HRR_cannon_repro_subject_kernel_subj=*_concat=0_novelty=1.mat $M/hrr_kernels/cannon_repro/
export TOMOV2023_MODEL_DIR=$M
```
Then run the tier-2 stages that consume them (`tomov2023-tier2-from-model-outputs`), e.g.
`repro_t2_gp_fit(s, 'EMPA_theory_bygame', game)` for new cannon_repro kernels, or the
`DQN25M_PCA_*` presets (`repro_t2_gp_fit(s, 'list')`) for new DDQN layer kernels, followed by
`repro_t2_agg_gp` / `repro_t2_gp_rois` and `make_figures`. With DDQN kernels present, the ROI
drivers use the per-subject DDQN fits instead of the shipped aggregate/column fallbacks.

## 3. Checks

- HRR kernels: 283x283-ish symmetric PSD per run block; correlation with the shipped kernel of the
  same subject (expected high but < 1: unseeded token vectors).
- GP fits: whole-brain mean r_CV and the group t-map peaks (3B) vs `tier1_figure_source` aggregates.
- Behaviour: per-game level scores vs the shipped `plot_behavior_*.mat`.
- Record every deviation; do not "fix" figure code to match.

## Pitfalls

- RC_RL needs `PYTHONPATH=python/ddqn/rc_rl` **only** (its `vgdl`/`utils` clash with `empa/`).
- `fmri_agentReplay.py` writes `empa_regressors`, but `HRR.py` reads `cannon_repro_regressors`;
  rename the collection after a fresh replay (README gap 3).
- The paper's main EMPA GP fits used the Aug-2021 kernels (`hrr_kernels/ncf2021`), made by
  `hrr/legacy_94e980ab/HRR.py` from theory pickles that no longer exist; regenerate from theory
  strings and compare, but expect distribution-level agreement only.
- The 2021 GLM regressors came from an older EMPA version (README gap 2); re-running EMPA changes
  them. Tier 2's shipped regressors are the paper's.
- Python 2.7 is end-of-life: prefer the container image and keep it (`docker save`).
