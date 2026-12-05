#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="${UPO_POCKETS_ROOT:-$(dirname "$SCRIPT_DIR")}"
cd "$PROJECT_ROOT"

ROSETTA_BIN="${ROSETTA_RELAX_BIN:-$HOME/rosetta.binary.ubuntu.release-408/main/source/bin/relax.static.linuxgccrelease}"
if [[ ! -x "$ROSETTA_BIN" ]]; then
    echo "Rosetta Relax executable not found or not executable: $ROSETTA_BIN" >&2
    echo "Set ROSETTA_RELAX_BIN to its location." >&2
    exit 1
fi

INPUT_DIR="input_pdbs"
CST_DIR="2_rosetta_relax"
OUT_ROOT="2_rosetta_relax/results"

NSTRUCT=3
CST_WEIGHT=1.0
#THREADS=4

BATCH_LOG="log_2_run_rosetta_relax_batch_3.log"

mkdir -p "$OUT_ROOT"
: > "$BATCH_LOG"

shopt -s nullglob

for pdb in "$INPUT_DIR"/*.pdb; do
    base="$(basename "$pdb" .pdb)"
    cst="$CST_DIR/${base}.cst"
#    base="$(basename "$pdb" .pdb)"
# remove "_trimmed" suffix for constraint lookup
#    cst_base="${base%_trimmed}"
#    cst="$CST_DIR/${cst_base}.cst"
    outdir="$OUT_ROOT/$base"
    logfile="$outdir/${base}.log"

    mkdir -p "$outdir"
    
    if find "$outdir" -maxdepth 1 -type f -name "${base}_*.pdb" | grep -q .; then
        echo "[$base] SKIP: already finished" | tee -a "$BATCH_LOG"
        continue
    fi 

    if [[ ! -f "$cst" ]]; then
        echo "[$base] SKIP: missing constraint file" | tee -a "$BATCH_LOG"
        continue
    fi

    echo "[$base] START $(date)" | tee -a "$BATCH_LOG"

    if "$ROSETTA_BIN" \
        -s "$pdb" \
        -relax:constrain_relax_to_start_coords \
        -constraints:cst_file "$cst" \
        -constraints:cst_weight "$CST_WEIGHT" \
        -nstruct "$NSTRUCT" \
        -out:path:all "$outdir" \
        -out:path:pdb "$outdir" \
        > "$logfile" 2>&1
    then
        echo "[$base] DONE $(date)" | tee -a "$BATCH_LOG"
    else
        echo "[$base] FAILED $(date)" | tee -a "$BATCH_LOG"
    fi

done

echo "All jobs finished $(date)" | tee -a "$BATCH_LOG"
