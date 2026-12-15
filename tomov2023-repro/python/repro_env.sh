# source python/repro_env.sh
# Sets the module search path and the environment variables the (2021-2022) lab code reads.
# All outputs of the legacy scripts go under $TOMOV2023_WORK_DIR (default: ./work).
_tomov2023_py=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
export TOMOV2023_PY=$_tomov2023_py
export TOMOV2023_WORK_DIR=${TOMOV2023_WORK_DIR:-$PWD/work}
mkdir -p "$TOMOV2023_WORK_DIR"

# Legacy output roots used by py_vgdl scripts ($MY_LAB/VGDL/{theories,layers,images,videos,mat},
# $MY_SCRATCH/VGDL/{mat,savedCurricula}, $MY_CANNON_SCRATCH/VGDL/theories, $MY_HOME/RC_RL/...).
# Forced (not defaulted) so that a cluster login profile cannot redirect outputs into lab storage.
export MY_LAB=$TOMOV2023_WORK_DIR MY_SCRATCH=$TOMOV2023_WORK_DIR MY_CANNON_SCRATCH=$TOMOV2023_WORK_DIR MY_HOME=$TOMOV2023_WORK_DIR

# MongoDB (restore behavior/dump of ds004323 with mongorestore); see empa/utils.py
export TOMOV2023_MONGO_HOST=${TOMOV2023_MONGO_HOST:-localhost}
export TOMOV2023_MONGO_PORT=${TOMOV2023_MONGO_PORT:-27017}
export TOMOV2023_MONGO_DB=${TOMOV2023_MONGO_DB:-heroku_7lzprs54}

# py_vgdl code (empa, hrr, ddqn/DQN_layers*, features, theories). NOT ddqn/rc_rl: RC_RL ships its own
# `vgdl` package and `utils.py`; run it with PYTHONPATH=$TOMOV2023_PY/ddqn/rc_rl only.
export PYTHONPATH=$TOMOV2023_PY/empa:$TOMOV2023_PY/hrr:$TOMOV2023_PY/ddqn:$TOMOV2023_PY/features:$TOMOV2023_PY/theories

# ignore ~/.local site-packages (they can shadow the pinned env)
export PYTHONNOUSERSITE=1

# headless pygame / matplotlib
export SDL_VIDEODRIVER=dummy SDL_AUDIODRIVER=dummy MPLBACKEND=Agg
unset _tomov2023_py
