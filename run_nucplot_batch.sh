#!/usr/bin/env bash
# =============================================================================
# run_nucplot_batch.sh
# Run the full NUCPLOT pipeline on multiple PDB files
#
# Usage:
#   ./run_nucplot_batch.sh data/8EXA.pdb data/9LIR.pdb data/8IAZ.pdb ...
#   ./run_nucplot_batch.sh data/*.pdb
# =============================================================================

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
RUNNER="$SCRIPT_DIR/run_nucplot.sh"

[[ -x "$RUNNER" ]] || { echo "run_nucplot.sh not found/executable"; exit 1; }
[[ $# -lt 1 ]]     && { echo "Usage: $0 <pdb1> [pdb2 ...]"; exit 1; }

PASS=0; FAIL=0; FAILED_LIST=()

for pdb in "$@"; do
    stem="$(basename "$pdb" .pdb)"
    echo ""
    echo "════════════════════════════════════════"
    echo "  Processing: $stem"
    echo "════════════════════════════════════════"
    if "$RUNNER" "$pdb"; then
        PASS=$((PASS + 1))
    else
        FAIL=$((FAIL + 1))
        FAILED_LIST+=("$stem")
    fi
done

echo ""
echo "════════════════════════════════════════"
echo "  Batch complete: $PASS succeeded, $FAIL failed"
[[ $FAIL -gt 0 ]] && echo "  Failed: ${FAILED_LIST[*]}"
echo "════════════════════════════════════════"
