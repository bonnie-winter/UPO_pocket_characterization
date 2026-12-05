#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="${UPO_POCKETS_ROOT:-$(dirname "$SCRIPT_DIR")}"
cd "$PROJECT_ROOT"

OUTDIR="1_fpocket"
mkdir -p "$OUTDIR"

for pdb in input_pdbs/*.pdb; do
    name="$(basename "$pdb" .pdb)"

    echo "Running fpocket on input: $name"

    # Run inside input_pdbs so output is predictable
    (
        cd input_pdbs
        fpocket -f "${name}.pdb"
    )

    # Move output to central folder
    if [[ -d "input_pdbs/${name}_out" ]]; then
        mv "input_pdbs/${name}_out" "$OUTDIR/${name}_out"
    else
        echo "ERROR: No output folder for $name"
    fi

    trimmed="1_trimmed_pdbs/${name}_trimmed.pdb"

    if [[ -f "$trimmed" ]]; then
        echo "Running fpocket on trimmed: ${name}_trimmed"

        (
            cd 1_trimmed_pdbs
            fpocket -f "${name}_trimmed.pdb"
        )

        if [[ -d "1_trimmed_pdbs/${name}_trimmed_out" ]]; then
            mv "1_trimmed_pdbs/${name}_trimmed_out" "$OUTDIR/"
        else
            echo "ERROR: No trimmed output for $name"
        fi
    else
        echo "No trimmed file for $name"
    fi
done
