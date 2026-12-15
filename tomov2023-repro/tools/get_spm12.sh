#!/bin/bash
# Fetch the exact SPM12 used in the paper: official r6906 (2016-10-20) plus one
# file from r6913 (spm_est_non_sphericity.m), which is what the lab copy contained.
# Usage: tools/get_spm12.sh [dest]   (default: matlab/toolboxes/spm12)
# Then either leave it there (repro_setup finds it) or export TOMOV2023_SPM_DIR=<dest>.
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
DEST="${1:-$HERE/matlab/toolboxes/spm12}"
[ -e "$DEST" ] && { echo "$DEST already exists" >&2; exit 1; }
TMP="$(mktemp -d)"; trap 'rm -rf "$TMP"' EXIT
curl -fsSL https://github.com/spm/spm12/archive/refs/tags/r6906.tar.gz -o "$TMP/spm12.tar.gz"
tar -xzf "$TMP/spm12.tar.gz" -C "$TMP"
mv "$TMP/spm12-r6906" "$DEST"
cp "$HERE/matlab/spm_patch/spm_est_non_sphericity.m" "$DEST/"
echo "SPM12 r6906 (+ r6913 spm_est_non_sphericity.m) installed in $DEST"
echo "Optional: compile SPM MEX files for your platform if the shipped ones fail (see SPM wiki)."
