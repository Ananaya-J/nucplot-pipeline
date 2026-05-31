#!/usr/bin/env bash
# =============================================================================
# run_nucplot.sh
# Full NUCPLOT pipeline: build → run hbplus (x2) → run nucplot → convert to PDF
#
# Usage:
#   ./run_nucplot.sh <input.pdb> [output_dir]
#
# Example:
#   ./run_nucplot.sh data/8EXA.pdb results/8EXA
#   ./run_nucplot.sh data/9LIR.pdb              # output goes to results/<stem>
#
# Requirements:
#   gcc, make, ghostscript (ps2pdf)
#   Sources: src/hbplus/  src/nucplot/
# =============================================================================

set -euo pipefail

# ── colours ──────────────────────────────────────────────────────────────────
RED='\033[0;31m'; GRN='\033[0;32m'; YLW='\033[1;33m'; NC='\033[0m'
info()  { echo -e "${GRN}[INFO]${NC}  $*"; }
warn()  { echo -e "${YLW}[WARN]${NC}  $*"; }
error() { echo -e "${RED}[ERR ]${NC}  $*" >&2; exit 1; }

# ── paths ────────────────────────────────────────────────────────────────────
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SRC_HBPLUS="$SCRIPT_DIR/src/hbplus"
SRC_NUCPLOT="$SCRIPT_DIR/src/nucplot"
BIN_DIR="$SCRIPT_DIR/bin"
HBPLUS="$BIN_DIR/hbplus"
NUCPLOT_BIN="$BIN_DIR/nucplot"

# ── args ─────────────────────────────────────────────────────────────────────
[[ $# -lt 1 ]] && error "Usage: $0 <input.pdb> [output_dir]"

PDB_INPUT="$(realpath "$1")"
[[ -f "$PDB_INPUT" ]] || error "PDB file not found: $PDB_INPUT"

STEM="$(basename "$PDB_INPUT" .pdb)"
OUT_DIR="${2:-$SCRIPT_DIR/results/$STEM}"
mkdir -p "$OUT_DIR" "$BIN_DIR"

# ── 1. BUILD ─────────────────────────────────────────────────────────────────
build_hbplus() {
    if [[ -x "$HBPLUS" ]]; then
        info "hbplus already built — skipping"
        return
    fi
    info "Building hbplus ..."
    (cd "$SRC_HBPLUS" && make -s) || error "hbplus build failed"
    cp "$SRC_HBPLUS/hbplus" "$BIN_DIR/"
    info "hbplus built → $HBPLUS"
}

build_nucplot() {
    if [[ -x "$NUCPLOT_BIN" ]]; then
        info "nucplot already built — skipping"
        return
    fi
    info "Building nucplot + hbadd ..."
    cc -O2 -o "$BIN_DIR/nucplot" "$SRC_NUCPLOT/nucplot.c" -lm \
        || error "nucplot build failed"
    cc -O2 -o "$BIN_DIR/hbadd"   "$SRC_NUCPLOT/hbadd.c"   -lm \
        || error "hbadd build failed"
    info "nucplot built → $NUCPLOT_BIN"
}

build_hbplus
build_nucplot

# ── 2. PREPARE WORKDIR ───────────────────────────────────────────────────────
PDB_WORK="$OUT_DIR/${STEM}.pdb"
cp "$PDB_INPUT" "$PDB_WORK"
cp "$SRC_NUCPLOT/nucplot.par" "$OUT_DIR/"

cd "$OUT_DIR"
info "Working directory: $OUT_DIR"
info "PDB: $PDB_INPUT"

# ── 3. HBPLUS — hydrogen bonds (.hb2) ────────────────────────────────────────
# Strict criteria matching the original nucplot.scr:
#   -h 2.7  max H-A distance (Å)
#   -d 3.35 max D-A distance (Å)
#   -a 0    minimum angle (relaxed — matches original published nucplots)
info "Running hbplus (H-bonds, -h 2.7 -d 3.35 -a 0) ..."
"$HBPLUS" -h 2.7 -d 3.35 -a 0 "${STEM}.pdb" > hb2.log 2>&1 \
    || warn "hbplus (hb2) exited with errors — check hb2.log"

# ── 4. HBPLUS — non-bonded neighbours (.nb2) ─────────────────────────────────
# Loose criteria:
#   -N      write neighbour list → .nb2
#   -h 2.9  max H-A distance (Å)
#   -d 3.9  max D-A distance (Å)
info "Running hbplus (non-bonded, -h 2.9 -d 3.9 -N) ..."
"$HBPLUS" -h 2.9 -d 3.9 -N "${STEM}.pdb" > nb2.log 2>&1 \
    || warn "hbplus (nb2) exited with errors — check nb2.log"

# ── 5. NUCPLOT ───────────────────────────────────────────────────────────────
info "Running nucplot ..."
"$NUCPLOT_BIN" "${STEM}.pdb" > nucplot.log 2>&1 \
    || error "nucplot failed — check nucplot.log"

# Nucplot writes nucplot.ps and <STEM>.bond
[[ -f "nucplot.ps" ]] || error "nucplot did not produce nucplot.ps"
[[ -f "${STEM}.bond" ]] || warn "${STEM}.bond not found — nucplot may have used default bond filename"

# ── 6. CONVERT PS → PDF ──────────────────────────────────────────────────────
if command -v ps2pdf &>/dev/null; then
    info "Converting PostScript → PDF ..."
    ps2pdf nucplot.ps "${STEM}_nucplot.pdf"
    info "PDF: $OUT_DIR/${STEM}_nucplot.pdf"
else
    warn "ps2pdf not found (install ghostscript) — PostScript kept as nucplot.ps"
fi

# ── 7. SUMMARY ───────────────────────────────────────────────────────────────
BOND_FILE="${STEM}.bond"
[[ -f "$BOND_FILE" ]] || BOND_FILE="a001.bond"   # fallback name nucplot sometimes uses

if [[ -f "$BOND_FILE" ]]; then
    N_HB=$(awk '/Hydrogen Bonds/,/Non Bonded/' "$BOND_FILE" \
           | grep -v "^\*\*\*\*\|^$\|Donor\|Acceptor" | wc -l | tr -d ' ')
    N_NB=$(awk '/Non Bonded/,/Covalent/' "$BOND_FILE" \
           | grep -v "^\*\*\*\*\|^$\|protein" | wc -l | tr -d ' ')
    info "─────────────────────────────────────"
    info "Done!  $STEM"
    info "  H-bonds      : $N_HB"
    info "  Non-bonded   : $N_NB"
    info "  Bond file    : $OUT_DIR/$BOND_FILE"
    [[ -f "${STEM}_nucplot.pdf" ]] && info "  PDF          : $OUT_DIR/${STEM}_nucplot.pdf"
    info "─────────────────────────────────────"
else
    info "Done! (bond file not found for summary count)"
fi
