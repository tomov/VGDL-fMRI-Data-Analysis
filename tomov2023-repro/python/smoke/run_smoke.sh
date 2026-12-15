#!/bin/bash
# Smoke test of the tomov2023 Python release. No MongoDB needed. Run on a compute node (or in the container).
#   PY27=/path/to/py27/bin/python PY36=/path/to/py36/bin/python \
#   THEORY_STRINGS=/path/to/theory_strings_cannon_repro_regressors_subj-01.jsonl.gz \
#   TOMOV2023_DDQN_WEIGHTS_DIR=/path/to/model_weights_25M   (optional: DQNAgent weight-loading test) \
#   TOMOV2023_WORK_DIR=/scratch/dir  bash python/smoke/run_smoke.sh
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
source "$HERE/../repro_env.sh"
PY27=${PY27:-python2}
PY36=${PY36:-python3}
W=$TOMOV2023_WORK_DIR
mkdir -p "$W/theory_files"
cd "$W"
declare -a RES

run() {  # name timeout_s cmd...
  local name=$1 t=$2; shift 2
  echo "=================== $name: $*"
  local t0=$SECONDS
  timeout "$t" "$@"
  local rc=$?
  RES+=("$(printf '%-28s %s  (%ds)' "$name" "$([ $rc -eq 0 ] && echo PASS || echo "FAIL rc=$rc")" $((SECONDS - t0)))")
}

# 1. imports + byte-compile
run imports_py27 900 "$PY27" "$HERE/smoke_imports.py"
run imports_py36 600 "$PY36" "$HERE/smoke_imports.py"

# 2. theory strings -> HRR kernel (approach/avoid mode), subject 1, run 1, 2 samples
if [ -n "${THEORY_STRINGS:-}" ]; then
  run hrr_kernel_subj1_run1 1800 "$PY27" "$TOMOV2023_PY/hrr/hrr_kernel_from_theory_strings.py" \
      --theory-strings "$THEORY_STRINGS" --subj-id 1 --runs 1 --nsamples 2 --batch-size 2 --seed 1 \
      --approach-avoid 1 --out-dir "$W/hrr_out"
  run hrr_kernel_check 300 "$PY27" "$HERE/smoke_check_kernel.py" \
      "$W/hrr_out/HRR_approach_avoid_subject_kernel_subj=1_K=10_N=10_E=0.050_nsamples=2_sigma_w=1.000_norm=1_concat=0_novelty=1_runs=1.mat"
fi

# 3. EMPA generative play, a few steps
run empa_20_steps 1800 "$PY27" "$HERE/smoke_empa_steps.py" 20

# 4. DDQN: py_vgdl DQNAgent + 25M weights (layer extraction path)
if [ -n "${TOMOV2023_DDQN_WEIGHTS_DIR:-}" ]; then
  run dqn_agent_load_weights 600 "$PY27" "$HERE/smoke_dqn_agent.py"
fi

# 5. DDQN training (RC_RL runDDQN.py), 200 steps on CPU, in a scratch dir (RC_RL writes relative to cwd)
R=$W/rc_rl_run
mkdir -p "$R"/{model_weights_25M,reward_histories_smoke,object_interaction_histories,pickleFiles}
ln -sfn "$TOMOV2023_PY/ddqn/rc_rl/fmri_all_games" "$R/fmri_all_games"
( cd "$R" || exit 1
  # RC_RL has its own vgdl/ and utils.py: keep py_vgdl (empa/) off the path; never write into real weight dirs
  export PYTHONPATH="$TOMOV2023_PY/ddqn/rc_rl" TOMOV2023_DDQN_WEIGHTS_DIR="$R/model_weights_25M" \
         TOMOV2023_DDQN_REWARD_DIR="$R/reward_histories_smoke"
  run ddqn_train_200_steps 1200 "$PY27" -W ignore::UserWarning "$TOMOV2023_PY/ddqn/rc_rl/runDDQN.py" \
      -game_name=vgfmri3_chase -level_switch=repnonseq -max_steps=200 -max_level_steps=200 -timeout=100 \
      -cuda=0 -num_trials=1 -trial_num=1 -target_update=100
  printf '%s\n' "${RES[@]}" > "$R/.res" )
mapfile -t RES < "$R/.res"
ls -la "$R/model_weights_25M" "$R/reward_histories_smoke"

# 6. VAE / pixel PCA (py3.6)
run vae_pca_py36 600 "$PY36" "$HERE/smoke_vae.py"

echo; echo "=================== SUMMARY"
printf '%s\n' "${RES[@]}"
printf '%s\n' "${RES[@]}" | grep -q FAIL && exit 1 || exit 0
