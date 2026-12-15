#!/usr/bin/env bash
# Re-extract the reference graphs/parameters from the saved Tetrad 6.9.0 GUI sessions (.tet).
# Usage: ./extract_reference.sh <session.tet> [more.tet ...]   -> writes ./reference/<session-name>/
# Read-only on the .tet files. Env: TETRAD_JAR as in run_fig7.sh.
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
JAR="${TETRAD_JAR:-}"
if [ -z "$JAR" ]; then
  for c in "$HERE/lib/tetrad-gui-6.9.0-launch.jar" "$HOME/Downloads/tetrad-gui-6.9.0-launch.jar"; do [ -f "$c" ] && { JAR="$c"; break; }; done
fi
[ -f "${JAR:-}" ] || { echo "Tetrad 6.9.0 jar not found; set TETRAD_JAR" >&2; exit 1; }
BUILD="$(mktemp -d "$HERE/.build.XXXX")"; trap 'rm -rf "$BUILD"' EXIT
javac -nowarn -cp "$JAR" -d "$BUILD" "$HERE"/src/*.java 2>&1 | grep -v '^Note:' || true
for tet in "$@"; do
  name="$(basename "$tet" .tet)"
  java -Djava.awt.headless=true -Djava.util.prefs.userRoot="$BUILD/.prefs" -Xmx4g -cp "$JAR:$BUILD" \
       ExtractSession "$tet" "$HERE/reference/$name"
  if command -v dot >/dev/null; then for f in "$HERE/reference/$name"/*.dot; do dot -Tpng -Gdpi=150 "$f" -o "${f%.dot}.png"; done; fi
  echo "wrote $HERE/reference/$name"
done
