#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="${UPO_POCKETS_ROOT:-$(dirname "$SCRIPT_DIR")}"
cd "$PROJECT_ROOT"

INPUT_ROOT="2_rosetta_relax/results"
OUTDIR="2_fpocket"
LOGFILE="log_2_fpocket.log"

mkdir -p "$OUTDIR"
: > "$LOGFILE"

echo "Starting fpocket batch processing..." | tee -a "$LOGFILE"

shopt -s nullglob

for dir in "$INPUT_ROOT"/*/; do
    [[ -d "$dir" ]] || continue

    folder="$(basename "$dir")"
    found_any=false

    for pdb_file in "$dir"/*_*.pdb; do
        [[ -f "$pdb_file" ]] || continue
        found_any=true

        pdb_name="$(basename "$pdb_file")"
        base="${pdb_name%.pdb}"

        echo "Running fpocket on $folder / $pdb_name" | tee -a "$LOGFILE"

        (
            cd "$dir"
            fpocket -f "$pdb_name"
        ) >> "$PWD/$LOGFILE" 2>&1

        if [[ -d "${dir}${base}_out" ]]; then
            if [[ -e "$OUTDIR/${base}_out" ]]; then
                echo "WARNING: $OUTDIR/${base}_out already exists, skipping move" | tee -a "$LOGFILE"
            else
                mv "${dir}${base}_out" "$OUTDIR/"
                echo "Moved ${base}_out to $OUTDIR/" | tee -a "$LOGFILE"
            fi
        else
            echo "ERROR: No output folder found for $base" | tee -a "$LOGFILE"
        fi
    done

    if [[ "$found_any" == false ]]; then
        echo "Skipping $folder: no PDB files found" | tee -a "$LOGFILE"
    fi
done

echo "fpocket batch finished." | tee -a "$LOGFILE"
