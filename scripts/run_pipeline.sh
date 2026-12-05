#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="${UPO_POCKETS_ROOT:-$(dirname "$SCRIPT_DIR")}"
PYTHON="${PYTHON:-python3}"

usage() {
    cat <<'USAGE'
Usage: bash scripts/run_pipeline.sh <stage>

Stages:
  1       Trim input structures, run fpocket, and summarize initial pockets
  2       Create heme constraints, run Rosetta Relax and fpocket
  3       Calculate local volume and surface composition for initial pockets
  render  Render generated Linux PyMOL scenes (optional when running stages manually)
  4       Merge results, select the largest pockets, and create all plots
  all     Run stages 1, 2, 3, render, and 4 in order

You can also run any individual script directly; see README.md for commands.

Environment variables:
  UPO_POCKETS_ROOT  Project directory (defaults to this repository)
  PYTHON            Python executable (defaults to python3)
  ROSETTA_RELAX_BIN Path to Rosetta's relax executable
  UPO_POCKETS_WSL_ROOT  WSL UNC prefix used by the local-pocket scene generator
USAGE
}

fail() {
    printf 'ERROR: %s\n' "$*" >&2
    exit 1
}

require_command() {
    command -v "$1" >/dev/null 2>&1 || fail "Required command not found: $1"
}

require_file() {
    [[ -f "$1" ]] || fail "Required input file not found: $1"
}

require_input_pdbs() {
    compgen -G "$PROJECT_ROOT/input_pdbs/*.pdb" >/dev/null \
        || fail "No input PDB files found in $PROJECT_ROOT/input_pdbs"
}

require_rosetta() {
    local rosetta_bin="${ROSETTA_RELAX_BIN:-$HOME/rosetta.binary.ubuntu.release-408/main/source/bin/relax.static.linuxgccrelease}"
    [[ -x "$rosetta_bin" ]] || fail "Rosetta Relax executable not found or not executable: $rosetta_bin. Set ROSETTA_RELAX_BIN."
}

require_plot_packages() {
    "$PYTHON" -c 'import pandas, plotly, kaleido' >/dev/null 2>&1 \
        || fail "Plot dependencies are missing; install them with: $PYTHON -m pip install -r requirements.txt"
}

run_python() {
    "$PYTHON" "$PROJECT_ROOT/scripts/$1"
}

preflight() {
    local stage="$1"
    require_command "$PYTHON"

    case "$stage" in
        1)
            require_command fpocket
            require_input_pdbs
            ;;
        2)
            require_command fpocket
            require_input_pdbs
            require_file "$PROJECT_ROOT/input_pdbs/MSA_all_UPOs.fa"
            require_rosetta
            ;;
        3)
            require_file "$PROJECT_ROOT/1_extract_closest_heme_pocket_summary.csv"
            require_file "$PROJECT_ROOT/input_pdbs/AboUPO.pdb"
            ;;
        render)
            require_command pymol
            [[ -d "$PROJECT_ROOT/3_postprocess_fpocket_local_pockets_pml_linux" ]] \
                || fail "Run stage 3 first; no Linux PyMOL scenes were found."
            ;;
        4)
            require_plot_packages
            require_file "$PROJECT_ROOT/3_postprocess_fpocket_local_volume_summary.csv"
            require_file "$PROJECT_ROOT/3_local_surface_based_hydrophobicity_summary_surface_unique_noweighting.csv"
            require_file "$PROJECT_ROOT/data/reference/4_UPOs_subclade_clusters.csv"
            ;;
        *)
            fail "Unknown stage: $stage"
            ;;
    esac
}

run_stage() {
    local stage="$1"
    printf '\n===== Running stage %s =====\n' "$stage"
    preflight "$stage"

    case "$stage" in
        1)
            run_python 1_trimm_cterm_heme_all.py
            bash "$PROJECT_ROOT/scripts/1_fpocket.sh"
            run_python 1_extract_closest_heme_pocket.py
            ;;
        2)
            run_python 2_list_MSA_Cys_Glu.py
            run_python 2_create_rosetta_relax_csts.py
            bash "$PROJECT_ROOT/scripts/2_run_rosetta_relax_batch.sh"
            bash "$PROJECT_ROOT/scripts/2_fpocket.sh"
            run_python 2_extract_closest_heme_pocket.py
            ;;
        3)
            run_python 3_postprocess_fpocket_local_volume_sidechains_batch.py
            run_python 3_local_atom_based_hydrophobicity_batch_all_surface_unique_noweighting.py
            ;;
        render)
            bash "$PROJECT_ROOT/scripts/3_run_all_pml.sh"
            ;;
        4)
            run_python 4_merge_csv_files.py
            run_python 4_filter_highest_volume_pocket.py
            run_python 4_graphs_pocket_volume.py
            run_python 4_graphs_pocket_hydrophobicity.py
            run_python 4_graphs_pocket_aromaticity.py
            run_python 4_barchart_hydrophobicity_aromaticity.py
            run_python 4_barchart_Nglycosylation.py
            run_python 4_barchart_pos_neg_charge.py
            run_python 4_radar_plot_pocket.py
            run_python 4_radar_plot_pocket_batch.py
            ;;
    esac
}

if [[ $# -ne 1 ]]; then
    usage >&2
    exit 2
fi

cd "$PROJECT_ROOT"

case "$1" in
    1|2|3|render|4)
        run_stage "$1"
        ;;
    all)
        # Check long-running external requirements before starting any analysis.
        require_input_pdbs
        require_file "$PROJECT_ROOT/input_pdbs/MSA_all_UPOs.fa"
        require_file "$PROJECT_ROOT/input_pdbs/AboUPO.pdb"
        require_command fpocket
        require_command pymol
        require_rosetta
        require_command "$PYTHON"
        require_plot_packages
        run_stage 1
        run_stage 2
        run_stage 3
        run_stage render
        run_stage 4
        ;;
    -h|--help|help)
        usage
        ;;
    *)
        usage >&2
        fail "Unknown stage: $1"
        ;;
esac

printf '\nPipeline stage(s) completed successfully.\n'
