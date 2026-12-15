# Python code: model-derived inputs for Tomov et al. 2023 (Neuron)

This directory holds the Python code that produced the paper's model-derived inputs. These are the EMPA
theory-learning regressors, simulated play, the HRR kernels, the DDQN weights and layer kernels, and the
pixel-PCA and VAE kernels. The MATLAB side (`../matlab`) reads these inputs as GLM regressors and GP-encoding
kernels.

Most users do not need this code. Tier-1 and tier-2 reproduction use the shipped model outputs in
`derivatives/tomov2023repro/`. This code is for tier 3, which regenerates those outputs from the behavioral
data. Tier-3 runs take cluster-days to weeks.

The code is copied from the lab repositories at the commits listed below. It was pruned to what the fMRI
pipeline imports. The only other changes are configuration edits, marked `# REPRO:` in the source:

* MongoDB access goes through environment variables. All hardcoded hosts and credentials were removed.
* Hardcoded lab paths were replaced by environment variables.
* `HRR.py` gained an `--approach-avoid` switch.

The release is rebuilt by `scripts/python_release/assemble.sh` (exports, file lists) together with
`scrub.py` (edits plus a verification scan).

## Layout and provenance

| dir | source | what |
|---|---|---|
| `empa/` | py_vgdl ([tsividis/vgdl](https://github.com/tsividis/vgdl)) branch `refactor_fMRI_cannon` @ **a3a28a5b** (2023-01-02). This is the last paper-era commit, identical to the archived `py_vgdl.tar.gz` tip. OpenNeuro `code/EMPA.tar.gz` is @466f81c4 (2022-10-30); a3a28a5b adds the approach/avoid HRR and the ablation flags. | `vgdl/` (EMPA agent, VGDL engine, DQNAgent wrapper; 30 of 46 modules, the static import closure of the entry points), `fmri_agentReplay.py`, `fmri_agentPlay.py`, `fmri_playsPostproc.py`, `fmri_makeMovie.py`, `utils.py` (Mongo config), `LICENSE.txt` (BSD, PyVGDL) |
| `hrr/` | py_vgdl @a3a28a5b. `legacy_94e980ab/HRR.py` is the same file @94e980ab (2021-07-30). | `HRR.py` (theory → HRR → GP kernel), `sprite_valence.py` (approach/avoid labels per game and colour; tracked in git since d4920f03, the file name is singular), `fmri_approachAvoid.py`, `SPM73_basis.mat` (only `SPM.nscan` and `SPM.xBF`, extracted from GLM 1 subject 1 `SPM.mat`; this is all `convolve_HRRs` reads), **new** `hrr_kernel_from_theory_strings.py` |
| `ddqn/` | py_vgdl @a3a28a5b (`DQN_layers*.py`). `rc_rl/` is RC_RL ([ACampero/RC_RL](https://github.com/ACampero/RC_RL) fork, branch `fmri`) @ **3388f9c** (2022-05-09), equal to OpenNeuro `code/DDQN.tar.gz`. | `rc_rl/runDDQN.py`, `player.py`, `VGDLEnv.py`, `rl_models.py`, `vgdl/` (15 of 77 modules), `fmri_all_games/` (the fMRI games and levels); `DQN_layers.py`, `DQN_layers_PCA.py` |
| `features/` | py_vgdl @a3a28a5b | `images_pca.py`, `PCA_projections.py`, `images_vae.py`, `images_vae_inference.py`, `VAE_embeddings.py` |
| `theories/` | `repro_release/scripts/theories` (2026-12-14). See `theories/README.md`. | `theory_from_string.py` (theory string → VGDL → HRR gameDesc), `export_theory_strings.py` (Mongo → `theory_strings_*.jsonl.gz`), `validate_theory_str.py`, survey helpers, `repro_mongo.py` |
| `env/` | lab conda envs `pedro` (py2.7) and `pedro3` (py3.6) | conda ymls, pinned requirements, full freezes as pip constraints |
| `smoke/` | new | smoke test (no MongoDB needed) |
| `*/orig_launchers/` | py_vgdl @a3a28a5b. `fmri_makeMovie_R2.sh` comes from the working copy (it was never committed). | The original Slurm launchers, kept as a record of the parameters and resources used. Mongo hosts are masked. They still use the lab's `source activate pedro` and `$MY_*` paths. |

The lab code was deliberately left as it was. It still contains Python 2 idioms, `IPython.embed()` debug
hooks and hostname checks. Those hostname checks now only pick between lab-machine conveniences.

## Setup

```bash
# conda (conda-forge only)
mamba env create -p $ENV27 -f env/environment-py27.yml
$ENV27/bin/python -m pip --version || $ENV27/bin/python -m ensurepip   # mamba>=2 does not link noarch pip for py2.7
$ENV27/bin/python -m pip install -U 'pip<21' 'setuptools<45' wheel
$ENV27/bin/python -m pip install -r env/requirements-py27.txt -c env/constraints-py27.txt
mamba env create -p $ENV36 -f env/environment-py36.yml
$ENV36/bin/pip install -r env/requirements-py36.txt -c env/constraints-py36.txt
source repro_env.sh          # PYTHONPATH, output roots under $TOMOV2023_WORK_DIR, Mongo vars, headless SDL
mkdir -p $TOMOV2023_WORK_DIR/theory_files && cd $TOMOV2023_WORK_DIR   # EMPA/HRR write ./theory_files/
# or the container
docker build -f docker/Dockerfile.python -t tomov2023-repro-python .   # podman: add --ignorefile docker/Dockerfile.python.dockerignore
```

The two interpreters reproduce the original setup. Python 2.7 runs everything except `images_pca.py`,
`images_vae.py` and `images_vae_inference.py`, which ran under Python 3.6. The pins are the versions in the
lab environments. There are three deviations:

* torch and torchvision are the CPU builds of the same versions.
* Python comes from conda-forge, which offers 2.7.15 (the lab used 2.7.18 from Anaconda `defaults`).
* `faulthandler` 3.2 (the py2 backport) is gone from PyPI. `fmri_agentPlay.py` now imports it optionally;
  it only prints tracebacks on hard crashes.

All Mongo-dependent scripts need the behavioral database. Restore `behavior/` from ds004323 with
`mongorestore`, then set the connection variables:

| variable | default |
|---|---|
| `TOMOV2023_MONGO_HOST` | `localhost` |
| `TOMOV2023_MONGO_PORT` | `27017` |
| `TOMOV2023_MONGO_DB` | `heroku_7lzprs54` |
| `TOMOV2023_MONGO_USER` | unset (no auth) |
| `TOMOV2023_MONGO_PASSWORD` | unset |
| `TOMOV2023_MONGO_AUTHSOURCE` | `admin` |

These are the same variables as `matlab/analysis/repro_mongo.m`.

Other variables:

* `TOMOV2023_THEORIES_DIR`: EMPA theory pickles, if you have them.
* `TOMOV2023_DDQN_WEIGHTS_DIR`: the 25M-step `.pt` files.
* `TOMOV2023_LAYERS_DIR`: the unpacked DDQN-25M layer pickles (`derivatives/tomov2023repro/tier3_model_inputs/ddqn/layers_25M.tar.gz`); `DQN_layers*.py` resolve the absolute paths stored in `dqn_regressors_25M` there.
* `TOMOV2023_DDQN_REWARD_DIR`: where RC_RL writes its reward-history CSVs.
* `TOMOV2023_VAE_WEIGHTS`: the trained VAE `.pt`.
* `TOMOV2023_IMAGES_PCA_PKL`: the pixel-PCA pickle.
* `TOMOV2023_SPM73_MAT`: overrides `hrr/SPM73_basis.mat`.

Legacy outputs go to `$MY_LAB`, `$MY_SCRATCH` and `$MY_CANNON_SCRATCH`, which `repro_env.sh` points at
`$TOMOV2023_WORK_DIR`. Within it they land in `VGDL/{theories,layers,images,videos,mat}`.

**RC_RL must run with `PYTHONPATH=$TOMOV2023_PY/ddqn/rc_rl` only.** It has its own `vgdl` package and
`utils.py`, which clash with `empa/`. Run it from a work directory that contains `fmri_all_games/` (a
symlink is fine) and the output directories `object_interaction_histories/`, `pickleFiles/`, the weights
directory and the reward directory.

## Entry points → outputs → paper figures

Figure mapping follows `repro_release/audit/figmap_*.md`. Resources are taken from the original launchers.

| step | command (py2.7 unless noted) | inputs | outputs | feeds |
|---|---|---|---|---|
| EMPA replay of human play (theory inference) | `python empa/fmri_agentReplay.py --agent-name=EMPA --subj-id=N [--run-id ..]` (per subject or game; `-p fasse --mem 60-140G`, days) | Mongo `plays`, `subjects` | Mongo `empa_regressors` (per-frame `theory_str`, change flags, ...), plus `VGDL/theories/{theory,newTimeStep,plans}_*.pickle` | Jan-2022 run → `cannon_repro_regressors` → HRR kernels (S2A/B, S4D–H, S8A/B). The **2021 run → `regressors` + `plays_post`** → MATLAB `get_regressors` → GLMs 102–106, 109, 120–122 → **Figs 4, 6, 7, S5–S8** (see gap 2) |
| human-play post-processing | `python empa/fmri_playsPostproc.py ...` | Mongo `plays`, regressors | Mongo `empa_plays_post3` (the paper's GLMs read `plays_post`) | GLM regressors (as above) |
| EMPA generative play | `python empa/fmri_agentPlay.py --agent-name=EMPA --subj-id=N --game-name=G --tag=T --insert=1` (`-p fasse --mem 140G -t 5-0`, per subject × game). Ablations for subject 12: `--metacontroller-index=4` (AGH3, no intrinsic reward), `=5` (IW), `--epsilon-greedy=1` | Mongo `plays`, `subjects`, `games` | Mongo `sim_results` (tags `attempt_1_states` for subjects 1–11, `attempt_3_colors` for 12–32, `ablation_*_attempt_1` for 12) | **Fig 2C, S1A** |
| S1D frames | `python empa/fmri_makeMovie.py --subj-id=1 --run-id=1 --block-id=0 --instance-id=I --play-id=P --use-renders=0` | Mongo + theory pickles | `VGDL/{videos,images}/makeMovie/` | S1D (composition was manual) |
| HRR kernels | `python hrr/HRR.py --subj-id=N --K=10 --N=10 --E=0.05 --nsamples=100 --batch-size=10 --normalize=1 --type=kernel --concat=0 --novelty=1 --approach-avoid={0,1}` (`-p fasse --mem 60G -t 2-06`, per subject) | Mongo `plays`, `subjects`, `cannon_repro_regressors`; theory pickles (`TOMOV2023_THEORIES_DIR`); `SPM73_basis.mat` | `$MY_SCRATCH/VGDL/mat/HRR_cannon_repro_subject_kernel_subj=N_..._concat=0_novelty=1.mat` (approach-avoid=0) or `HRR_approach_avoid_subject_kernel_...` (=1) | cannon_repro: **S2A/B, S8A/B, S4D–G** (by-game EMPA fits). approach/avoid: **S4H** |
| HRR kernels from released theory strings (no Mongo, no pickles) | `python hrr/hrr_kernel_from_theory_strings.py --theory-strings theory_strings_cannon_repro_regressors_subj-NN.jsonl.gz --subj-id=N --approach-avoid=1 [--runs 1,2] [--seed S]`; for `--approach-avoid=0` add `--sprite-params table.json` | `derivatives/.../theory_strings_*.jsonl.gz`, `SPM73_basis.mat` | same file names as `HRR.py` (plus a `_runs=` suffix if `--runs` is given) | same as above |
| legacy HRR kernels (reference only) | `hrr/legacy_94e980ab/HRR.py` | `regressors` collection + 2021 theory pickles (**gone**) | `HRR_subject_kernel_subj=N_K=10_N=10_E=0.050_nsamples=100_sigma_w=1.000_norm=1.mat` (Aug 2021, archived) | headline EMPA GP fits: **Fig 3B/C, S3B/C, S4A–C, 6B/C, S8C–F** |
| approach/avoid timecourses | `python hrr/fmri_approachAvoid.py --subj-id=N` | Mongo `plays` + `sprite_valence.py` | Mongo `approach_avoid` | MATLAB `get_avn.m` (`neuron_R1_learning_avn.m`, R1 analysis) |
| DDQN training | `cd $RUN && PYTHONPATH=$TOMOV2023_PY/ddqn/rc_rl python $TOMOV2023_PY/ddqn/rc_rl/runDDQN.py -game_name=G -level_switch=repnonseq -timeout=250000 -max_level_steps=250000 -max_steps=25000000 -target_update=1000` (GPU; 7-day chunks continued with `-pretrain=1 -model_weight_path=G_trial1_repnonseq.pt`; see `rc_rl/runDDQN_training.sh`) | `fmri_all_games/` | `$TOMOV2023_DDQN_WEIGHTS_DIR/G_trial1_repnonseq.pt` | all DDQN results |
| DDQN evaluation (behaviour) | `runDDQN.py -level_switch=fmri -timeout=1200 -max_level_steps=1200 -max_steps=2000000 -pretrain=1 -model_weight_path=G_trial1_repnonseq.pt -num_trials=K -trial_num=T` (`rc_rl/runDDQN_eval.sh`; the paper used `timeout=1200`, i.e. "dqn1200": set `TOMOV2023_DDQN_REWARD_DIR=.../reward_histories_25M_eval_1200`) | weights | `<G>_reward_history_fmri_trial<T>.csv` | **Fig 2C, S1A** (`get_dqn_level_scores.m`) |
| DDQN layer activations and frames on human play | `python empa/fmri_agentReplay.py --agent-name=DQN --subj-id=N` (`TOMOV2023_DDQN_WEIGHTS_DIR`) | Mongo `plays`, weights | `VGDL/layers/layer_*_output_*.pickle`, Mongo `dqn_regressors_25M`, frames `VGDL/images/DQN/subj_N/<game>/*.png` | DDQN, PCA and VAE kernels |
| DDQN layer-PCA kernels | `python ddqn/DQN_layers_PCA.py --subj-id=N --normalize=1` (`-p fasse --mem 20G -t 0-5:20`) | Mongo `dqn_regressors_25M`, layer pickles | `$MY_SCRATCH/VGDL/mat/dqn_layers/DQN25M_PCA_subject_kernel_subj=N_sigma_w=1.000_norm=1_comp=100.mat` | **Fig 3B/C, S4A/B, S4D–G** (DQN25M_PCA) |
| DDQN raw-layer kernels | `python ddqn/DQN_layers.py --subj-id=N --normalize=1` | same | `DQN25M_subject_kernel_subj=N_sigma_w=1.000_norm=1.mat` | Fig 3B as coded in `figure3.m` (see gap 6) |
| pixel PCA | **py3.6** `python features/images_pca.py` (1 job, `--mem 20G`, about 1.5 days), then py2.7 `python features/PCA_projections.py --subj-id=N --normalize=1` | DQN frames | `images_pca_frame=429999{,_python_2}.pkl`, then `$MY_LAB/VGDL/mat/PCA_subject_kernel_subj=N_sigma_w=1.000_norm=1.mat` | **Fig 3B/C, S4** |
| VAE | **py3.6** `python features/images_vae.py` (training; the paper's model is `second_1000/images_vae_epoch=999_final.pt`), then **py3.6** `TOMOV2023_VAE_WEIGHTS=... python features/images_vae_inference.py`, then py2.7 `python features/VAE_embeddings.py --subj-id=N --normalize=1` | DQN frames | `VGDL/images/VAE/.../*.pkl`, then `$MY_LAB/VGDL/mat/VAE_e1k_subject_kernel_subj=N_sigma_w=1.000_norm=1.mat` | **Fig 3B/C, S4** |
| theory strings | `python theories/export_theory_strings.py` (`COLL=cannon_repro_regressors` or `regressors`) and `theories/theory_from_string.py` | Mongo | `theory_strings_<coll>_subj-XX.jsonl.gz` | input of `hrr_kernel_from_theory_strings.py` |

## Smoke test

`smoke/run_smoke.sh` runs the following without MongoDB:

* imports every entry-point module and byte-compiles every file under both interpreters;
* builds the theory-string → approach/avoid HRR kernel for subject 1, run 1 (2 samples), and checks it is a
  283×283 symmetric PSD kernel;
* plays EMPA on `vgfmri3_chase` with a 20-step budget;
* loads the 25M DDQN weights into py_vgdl's `DQNAgent`;
* trains RC_RL DDQN for 200 CPU steps in a scratch directory;
* runs a VAE encode/decode and the pixel-PCA preprocessing (py3.6).

Usage is in the script header. Results from 2026-12-14 are below.

Two Slurm jobs ran on `fasse` (4 cores, 16 GB):

* job 9139630: native conda envs built from `env/`;
* job 9139631: the `docker/Dockerfile.python` image (3.2 GB), built with rootless podman 4.9.4 using
  `--ignorefile docker/Dockerfile.python.dockerignore`.

Both jobs passed all 8 checks:

| check | native | container |
|---|---|---|
| imports_py27 (25 modules, 80 files compiled) | PASS | PASS |
| imports_py36 (4 modules, 5 files) | PASS | PASS |
| hrr_kernel_subj1_run1 (52 plays, 7653 frames → 283×283 kernel, Xx 283×348) | PASS (80 s) | PASS (76 s) |
| hrr_kernel_check (symmetric, PSD) | PASS | PASS |
| empa_20_steps | PASS | PASS |
| dqn_agent_load_weights (vgfmri3_chase 25M, 604,134 params) | PASS | PASS |
| ddqn_train_200_steps (CPU, about 0.04 s per step) | PASS | PASS |
| vae_pca_py36 | PASS | PASS |

Job scripts are in `repro_release/scripts/python_release/jobs/`.

## Known gaps

1. **Exact kernels are not reproducible.**
   * HRR token vectors are unseeded `np.random` draws averaged over 100 samples, so regenerated kernels
     match the archived ones only in distribution.
   * The headline EMPA GP fits (Fig 3, S3, S4A–C, 6B/C, S8C–F) used the **Aug-2021** kernels. Those came
     from `legacy_94e980ab/HRR.py` on the 2021 `regressors` collection, whose theory pickles are gone.
   * Only the theory strings survive (`theory_strings_regressors_*`). `hrr_kernel_from_theory_strings.py`
     uses the current gameDesc/embedGame code, and its equivalence with the 2021 code has not been
     verified.
2. **GLM regressors come from an older EMPA run.** The `regressors`/`plays_post` collections (Jan–Jul 2021)
   were written by `fmri_empaReplay.py`, the predecessor of `fmri_agentReplay.py`, at about py_vgdl
   94e980ab. The EMPA core has changed since (`git diff --shortstat 94e980ab a3a28a5b -- vgdl/`: 12 files,
   +1040/−117 lines). Re-running `fmri_agentReplay.py` from this release writes `empa_regressors`, which will differ.
   The shipped Mongo dump already contains `regressors` and `plays_post`.
3. **Collection names are hardcoded.**
   * `fmri_agentReplay.py` writes `empa_regressors`, but `HRR.py` reads `cannon_repro_regressors`. Rename
     the collection, or edit `HRR.py`, after a fresh replay.
   * `fmri_playsPostproc.py` writes `empa_plays_post3`.
4. **Full-mode (main-paper) HRR from theory strings needs a sprite-parameter table.** The induced speed,
   cooldown and similar parameters are not in `theory_str`. The table is being learned by the theories
   validation jobs. Approach/avoid mode is exact without it. The theory pickles (about 200 GB) are not part
   of the release.
5. **Missing EMPA simulations.** EMPA simulations for subjects 14–32 (`attempt_3_colors`) and the
   `cannon_repro_regressors` collection are not in the OpenNeuro Mongo dump. Regenerating the simulations
   costs 32 subjects × 6 games × up to 5 days at 140 GB.
6. **DDQN.**
   * The 25M weights are not on OpenNeuro. Ship them, or retrain (GPU, weeks).
   * `figure3.m` loads the raw-layer `DQN25M` map, while the Methods describe `DQN25M_PCA`.
   * `DQN_layers_PCA.py` writes one PCA pickle per subject and overwrites it.
   * The evaluation reward directory name encodes the timeout (`_eval_1200` for the paper).
   * RC_RL has no LICENSE file; check with the authors before redistributing it.
7. **Missing files and licenses.**
   * `seguisym.ttf` (Segoe UI Symbol, a Microsoft font, not redistributable) is not shipped. It is only
     needed when drawing sprite symbols (`fmri_makeMovie.py` overlays). Supply any symbol font under that
     name in the working directory.
   * `external_libs/images2gif.py` is BSD-licensed. The `youtube_upload.py` helper was dropped.
8. **Python 2.7 is end-of-life.** The environment depends on archived wheels from PyPI, conda-forge and
   `download.pytorch.org/whl/torch_stable.html`. Keep the built image (`docker save`) as the long-term
   artifact.
9. **Not smoke-tested end to end:**
   * the VAE `.cuda()` call is now conditional (`images_vae.py`) and `images_vae_inference.py` loads with
     `map_location`, so CPU-only runs work; the paper's VAE ran on a GPU;
   * Mongo-backed runs (`fmri_agentReplay.py`, `fmri_agentPlay.py`, `HRR.py --type=kernel`,
     `DQN_layers_PCA.py`, `PCA_projections.py`, `VAE_embeddings.py`);
   * GPU training;
   * `images_vae.py` training;
   * the legacy HRR script.

   Their imports and argument parsing are tested. Run them only after restoring the Mongo dump, on one
   subject first.
