#!/usr/bin/env bash
# Headless reproduction of Fig. 7 (Tomov et al. 2023, Neuron) with Tetrad 6.9.0 IMaGES (SEM BIC).
#
# Usage: ./run_fig7.sh <tables_root> [out_dir] [--all] [--compare]
#   tables_root : directory containing GLM_109/ and GLM_120/ (and GLM_121/, GLM_122/ for --all),
#                 each with 32 tab-separated per-subject beta-series tables (*.txt, header = ROI names).
#                 e.g. ~/py_vgdl/tetrad
#   out_dir     : output directory (default ./out)
#   --all       : also run the +4 s / +6 s shifts (GLM 121, 122; not in the paper)
#   --compare   : compare each headless graph with the reference graph extracted from the GUI session
#
# Env: TETRAD_JAR (default: ./lib/tetrad-gui-6.9.0-launch.jar, then ~/Downloads/tetrad-gui-6.9.0-launch.jar)
#      JAVA (default: java), JAVAC (default: javac). Requires Java 8+ and Graphviz `dot` for images.
# Runtime: a few seconds per panel, <1 GB RAM (fine on a login node).
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
[ $# -ge 1 ] || { sed -n '2,16p' "$0"; exit 1; }
ROOT="$(cd "$1" && pwd)"; shift
OUT="./out"; ALL=0; CMP=0
for a in "$@"; do case "$a" in --all) ALL=1;; --compare) CMP=1;; *) OUT="$a";; esac; done
mkdir -p "$OUT"; OUT="$(cd "$OUT" && pwd)"

JAVA="${JAVA:-java}"; JAVAC="${JAVAC:-javac}"
JAR="${TETRAD_JAR:-}"
if [ -z "$JAR" ]; then
  for c in "$HERE/lib/tetrad-gui-6.9.0-launch.jar" "$HOME/Downloads/tetrad-gui-6.9.0-launch.jar"; do [ -f "$c" ] && { JAR="$c"; break; }; done
fi
[ -f "${JAR:-}" ] || { echo "Tetrad 6.9.0 jar not found; set TETRAD_JAR" >&2; exit 1; }
EXPECTED_SHA=e6d3538333d858fb6d9d2bab2a55de39f325ae5ec749d34f02f03e71b7ee25d8
if command -v sha256sum >/dev/null; then
  got=$(sha256sum "$JAR" | cut -d' ' -f1)
  [ "$got" = "$EXPECTED_SHA" ] || echo "WARNING: $JAR sha256 $got != expected $EXPECTED_SHA (results may differ)" >&2
fi

BUILD="$OUT/.build"; mkdir -p "$BUILD"
"$JAVAC" -nowarn -cp "$JAR" -d "$BUILD" "$HERE"/src/*.java 2>&1 | grep -v '^Note:' || true
# keep Tetrad's java.util.prefs writes out of ~/.java
JOPTS=(-Djava.awt.headless=true -Djava.util.prefs.userRoot="$BUILD/.prefs" -Xmx2g -cp "$JAR:$BUILD")

PANELS=("fig7A:GLM_109:YESX__from_GLM109" "fig7B:GLM_120:YESX__from_GLM120")
[ $ALL = 1 ] && PANELS+=("glm121_plus4s:GLM_121:YES__from_GLM121" "glm122_plus6s:GLM_122:YESXX__from_GLM122")
REF="$HERE/reference/theory_change_flag_109_122_120_121"
status=0
for p in "${PANELS[@]}"; do
  IFS=: read -r name glm ref <<<"$p"
  echo "== $name  ($glm)"
  "$JAVA" "${JOPTS[@]}" RunImages "$ROOT/$glm" "$OUT/$name" 1.0 > "$OUT/$name.log"
  if command -v dot >/dev/null; then
    dot -Tpng -Gdpi=200 "$OUT/$name.dot" -o "$OUT/$name.png"
    dot -Tsvg "$OUT/$name.dot" -o "$OUT/$name.svg"
  else
    echo "  (graphviz 'dot' not found; skipping image rendering)"
  fi
  if [ $CMP = 1 ]; then
    "$JAVA" "${JOPTS[@]}" CompareGraphs "$REF/$ref.txt" "$OUT/$name.txt" | tee "$OUT/$name.compare.txt" || status=1
  fi
done
echo "Outputs in $OUT"
exit $status
