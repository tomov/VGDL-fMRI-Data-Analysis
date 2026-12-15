#!/bin/bash
# Run one tier-2 MATLAB statement (a matlab/pipeline/repro_t2_* driver) with the tier-2 environment.
#
#   tools/tier2/run_stage.sh "repro_t2_glm(102, 1)"
#   TOMOV2023_SUBJECT=3 tools/tier2/run_stage.sh "repro_t2_preproc(S)"   (S = subject; set from
#                                                    SLURM_ARRAY_TASK_ID inside array jobs)
#
# Required:  TOMOV2023_DATASET   OpenNeuro ds004323 root (sub-*/, derivatives/tomov2023repro/...)
#            TOMOV2023_WORK_DIR  writable scratch root; everything tier 2 writes goes here
# Backend (TOMOV2023_BACKEND):
#   matlab     (default) your own MATLAB (R2021a used for the paper; needs Statistics toolbox) and SPM12
#              r6906 + r6913 spm_est_non_sphericity.m (tools/get_spm12.sh -> matlab/toolboxes/spm12,
#              or TOMOV2023_SPM_DIR)
#   apptainer  the container image TOMOV2023_IMAGE (.sif, or docker-archive:...tar), no MATLAB needed
#   docker     the container image TOMOV2023_IMAGE (default tomov2023-repro:latest)
# Optional:  TOMOV2023_RUN_DIR (default <work>/runs/<SLURM_JOB_ID or PID>_<task>); one per concurrent job.
set -euo pipefail
CMD="$1"
# array jobs: the MATLAB variable S holds the subject id (SLURM_ARRAY_TASK_ID, or TOMOV2023_SUBJECT)
SUBJ_ID=${TOMOV2023_SUBJECT:-${SLURM_ARRAY_TASK_ID:-}}
[ -n "$SUBJ_ID" ] && CMD="S=$SUBJ_ID; $CMD"
: "${TOMOV2023_DATASET:?set TOMOV2023_DATASET to the ds004323 root}"
: "${TOMOV2023_WORK_DIR:?set TOMOV2023_WORK_DIR to a writable scratch directory}"
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
BACKEND=${TOMOV2023_BACKEND:-matlab}
export TOMOV2023_MODEL_DIR=${TOMOV2023_MODEL_DIR:-$TOMOV2023_DATASET/derivatives/tomov2023repro/tier2_model_outputs}
export TOMOV2023_MAT_DIR=${TOMOV2023_MAT_DIR:-$TOMOV2023_WORK_DIR/mat}
export TOMOV2023_EXPT_DIR=${TOMOV2023_EXPT_DIR:-$TOMOV2023_WORK_DIR/VGDL_fMRI}
export TOMOV2023_OUT_DIR=${TOMOV2023_OUT_DIR:-$TOMOV2023_WORK_DIR/figures}
export TOMOV2023_MONGO=off TOMOV2023_HRR_KERNEL=${TOMOV2023_HRR_KERNEL:-ncf2021}
export TOMOV2023_RUN_DIR=${TOMOV2023_RUN_DIR:-$TOMOV2023_WORK_DIR/runs/${SLURM_JOB_ID:-$$}_${SLURM_ARRAY_TASK_ID:-0}}
mkdir -p "$TOMOV2023_MAT_DIR" "$TOMOV2023_EXPT_DIR" "$TOMOV2023_OUT_DIR" "$TOMOV2023_RUN_DIR"
echo "[run_stage] $(hostname) $(date) backend=$BACKEND: $CMD"
t0=$(date +%s); rc=0
case $BACKEND in
  matlab)
    if [ -z "${TOMOV2023_SPM_DIR:-}" ] && [ ! -f "$HERE/matlab/toolboxes/spm12/spm.m" ]; then
      echo "no SPM12: run tools/get_spm12.sh (installs matlab/toolboxes/spm12) or set TOMOV2023_SPM_DIR" >&2; exit 2; fi
    matlab -nodisplay -nosplash -batch "addpath('$HERE/matlab'); repro_setup(); $CMD" || rc=$? ;;
  apptainer|singularity)
    : "${TOMOV2023_IMAGE:?set TOMOV2023_IMAGE to the .sif / image}"
    B="$TOMOV2023_DATASET,$TOMOV2023_WORK_DIR"
    for d in TOMOV2023_MODEL_DIR TOMOV2023_MAT_DIR TOMOV2023_EXPT_DIR TOMOV2023_OUT_DIR; do B="$B,${!d}"; done
    export MCR_CACHE_ROOT=${MCR_CACHE_ROOT:-/tmp/mcr_cache_${USER}_$$}
    apptainer exec --cleanenv --env "TOMOV2023_DATASET=$TOMOV2023_DATASET,TOMOV2023_WORK_DIR=$TOMOV2023_WORK_DIR,TOMOV2023_MODEL_DIR=$TOMOV2023_MODEL_DIR,TOMOV2023_MAT_DIR=$TOMOV2023_MAT_DIR,TOMOV2023_EXPT_DIR=$TOMOV2023_EXPT_DIR,TOMOV2023_OUT_DIR=$TOMOV2023_OUT_DIR,TOMOV2023_MONGO=off,TOMOV2023_HRR_KERNEL=$TOMOV2023_HRR_KERNEL,TOMOV2023_RUN_DIR=$TOMOV2023_RUN_DIR,MCR_CACHE_ROOT=$MCR_CACHE_ROOT" \
        -B "$B" "$TOMOV2023_IMAGE" /opt/tomov2023/entrypoint.sh "$CMD" || rc=$? ;;
  docker|podman)
    IMG=${TOMOV2023_IMAGE:-tomov2023-repro:latest}; V=()
    for d in TOMOV2023_DATASET TOMOV2023_WORK_DIR TOMOV2023_MODEL_DIR TOMOV2023_MAT_DIR TOMOV2023_EXPT_DIR TOMOV2023_OUT_DIR; do V+=(-v "${!d}:${!d}"); done
    $BACKEND run --rm "${V[@]}" -e TOMOV2023_DATASET -e TOMOV2023_WORK_DIR -e TOMOV2023_MODEL_DIR -e TOMOV2023_MAT_DIR \
        -e TOMOV2023_EXPT_DIR -e TOMOV2023_OUT_DIR -e TOMOV2023_MONGO -e TOMOV2023_HRR_KERNEL -e TOMOV2023_RUN_DIR \
        "$IMG" "$CMD" || rc=$? ;;
  *) echo "unknown TOMOV2023_BACKEND=$BACKEND" >&2; exit 2 ;;
esac
rm -rf "$TOMOV2023_RUN_DIR"
echo "[run_stage] exit $rc after $(( $(date +%s) - t0 )) s: $CMD"
exit $rc
