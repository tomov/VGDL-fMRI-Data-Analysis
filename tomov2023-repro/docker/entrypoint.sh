#!/bin/bash
# Entry point for the tomov2023-repro container.
#   <no args>                      print help
#   fig7 [args]                    run Tetrad IMaGES for Fig 7 (see fig7_tetrad/README.md)
#   "<matlab statement>" ...       run statements in the compiled MATLAB app, e.g. "make_figures({'4B'})"
set -e
MCR_ROOT=${MCR_ROOT:-/opt/mcr/v910}
export LD_LIBRARY_PATH=$MCR_ROOT/runtime/glnxa64:$MCR_ROOT/bin/glnxa64:$MCR_ROOT/sys/os/glnxa64:$MCR_ROOT/sys/opengl/lib/glnxa64${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}
if [ $# -eq 0 ]; then
    sed -n '2,5p' "$0"; exec /opt/tomov2023/tomov2023
fi
if [ "$1" = "fig7" ]; then
    shift; exec /opt/tomov2023/fig7_tetrad/run_fig7.sh "$@"
fi
exec /opt/tomov2023/tomov2023 "$@"
