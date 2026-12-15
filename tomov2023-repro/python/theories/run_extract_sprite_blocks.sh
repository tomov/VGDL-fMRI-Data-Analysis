#!/bin/bash
# Slurm wrapper for extract_sprite_blocks.py (one subject per task; own cwd per task).
# usage:  sbatch -p fasse -c 1 --mem 28000 -t 0-04:00 --array=<list>%10 run_extract_sprite_blocks.sh
#    or:  sbatch ... run_extract_sprite_blocks.sh <subj_id>
# env:    TOMOV2023_MONGO_HOST (node running mongod), W (work dir; reads $W/release, writes $W/release_v2),
#         TOMOV2023_THEORIES_DIR (the pickled theories_cannon_repro_regressors/), PY27 (python 2.7 of the py27 env),
#         optional PYVGDL
set -euo pipefail
SUBJ=${1:-${SLURM_ARRAY_TASK_ID}}
W=${W:?set W to a work dir}
PYVGDL=${PYVGDL:-$W/py_vgdl_cannon}   # git archive of py_vgdl branch refactor_fMRI_cannon
export TOMOV2023_THEORIES_DIR=${TOMOV2023_THEORIES_DIR:?set TOMOV2023_THEORIES_DIR to the theory pickles dir}
export SDL_VIDEODRIVER=dummy
HERE=${TOMOV2023_PY:+$TOMOV2023_PY/theories}; HERE=${HERE:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}   # set TOMOV2023_PY under sbatch (spooled copy)
S2=$(printf %02d "$SUBJ")
mkdir -p "$W/run_v2/s$S2" "$W/release_v2"
cd "$W/run_v2/s$S2"
exec "${PY27:?set PY27 to the py27 python}" -u "$HERE/extract_sprite_blocks.py" "$PYVGDL" \
    "$W/release/theory_strings_cannon_repro_regressors_subj-$S2.jsonl.gz" \
    "$W/release_v2/theory_strings_cannon_repro_regressors_subj-$S2.jsonl.gz" "$SUBJ"
