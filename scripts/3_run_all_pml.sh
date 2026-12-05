#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="${UPO_POCKETS_ROOT:-$(dirname "$SCRIPT_DIR")}"
cd "$PROJECT_ROOT"

PML_DIR="$PROJECT_ROOT/3_postprocess_fpocket_local_pockets_pml_linux"
LOG_DIR="$PROJECT_ROOT/3_postprocess_fpocket_local_pockets_logs"

mkdir -p "$LOG_DIR"

shopt -s nullglob

count=0

for pml in "$PML_DIR"/*.pml; do
    base="$(basename "$pml" .pml)"
    log_file="$LOG_DIR/${base}.log"

    echo "Running: $base"
    pymol -cq "$pml" > "$log_file" 2>&1
    count=$((count + 1))
done

echo "Done. Executed $count PML files."
echo "Logs written to: $LOG_DIR"
