#!/usr/bin/env python3

from pathlib import Path
import os
import csv
from datetime import datetime

# =========================
# SETTINGS
# =========================
PROJECT_ROOT = Path(os.environ.get("UPO_POCKETS_ROOT", Path(__file__).resolve().parents[1]))
INPUT_CSV = PROJECT_ROOT / "2_list_MSA_Cys_Glu.csv"
OUTPUT_DIR = PROJECT_ROOT / "2_rosetta_relax"
LOG_FILE = PROJECT_ROOT / "2_create_rosetta_relax_csts.log"   # saved in main folder

CHAIN_PROTEIN = "A"
HEME_RESNUM = "1"
HEME_CHAIN = "B"

# Rosetta constraint parameters
SG_FE_DIST = "2.3"
SG_FE_SD = "0.1"

N_FE_DIST = "2.00"
N_FE_SD = "0.05"

GLU_FE_LOW = "5.5"
GLU_FE_HIGH = "20.0"
GLU_FE_SD = "0.1"


# =========================
# LOGGING
# =========================
def init_log():
    with open(LOG_FILE, "w") as f:
        f.write("")


def log(msg):
    timestamp = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    line = f"[{timestamp}] {msg}"
    print(line)
    with open(LOG_FILE, "a") as f:
        f.write(line + "\n")


# =========================
# HELPERS
# =========================
def normalize_name(name):
    """Convert FASTA/CSV sequence name to output/PDB-compatible name."""
    return name.replace("-", "_")


def make_constraint_text(cys_resnum, glu_resnum):
    return "\n".join([
        f"AtomPair SG {cys_resnum}{CHAIN_PROTEIN} FE {HEME_RESNUM}{HEME_CHAIN} HARMONIC {SG_FE_DIST} {SG_FE_SD}",
        f"AtomPair NA {HEME_RESNUM}{HEME_CHAIN} FE {HEME_RESNUM}{HEME_CHAIN} HARMONIC {N_FE_DIST} {N_FE_SD}",
        f"AtomPair NB {HEME_RESNUM}{HEME_CHAIN} FE {HEME_RESNUM}{HEME_CHAIN} HARMONIC {N_FE_DIST} {N_FE_SD}",
        f"AtomPair NC {HEME_RESNUM}{HEME_CHAIN} FE {HEME_RESNUM}{HEME_CHAIN} HARMONIC {N_FE_DIST} {N_FE_SD}",
        f"AtomPair ND {HEME_RESNUM}{HEME_CHAIN} FE {HEME_RESNUM}{HEME_CHAIN} HARMONIC {N_FE_DIST} {N_FE_SD}",
        f"AtomPair OE1 {glu_resnum}{CHAIN_PROTEIN} FE {HEME_RESNUM}{HEME_CHAIN} BOUNDED {GLU_FE_LOW} {GLU_FE_HIGH} {GLU_FE_SD} keep_away",
        f"AtomPair OE2 {glu_resnum}{CHAIN_PROTEIN} FE {HEME_RESNUM}{HEME_CHAIN} BOUNDED {GLU_FE_LOW} {GLU_FE_HIGH} {GLU_FE_SD} keep_away",
        ""
    ])


# =========================
# MAIN
# =========================
def main():
    OUTPUT_DIR.mkdir(exist_ok=True)
    init_log()

    log("=== Generate Rosetta constraint files started ===")
    log(f"Input CSV: {INPUT_CSV}")
    log(f"Output dir: {OUTPUT_DIR}")
    log(f"Log file: {LOG_FILE}")
    log(f"Protein chain: {CHAIN_PROTEIN}")
    log(f"Heme: {HEME_RESNUM}{HEME_CHAIN}")

    if not INPUT_CSV.exists():
        log(f"ERROR: input CSV not found: {INPUT_CSV}")
        return

    with open(INPUT_CSV, newline="") as f:
        reader = csv.DictReader(f)
        rows = list(reader)

    if not rows:
        log("ERROR: CSV is empty.")
        return

    written = 0
    skipped = 0
    errors = 0

    for row in rows:
        seq_name = row.get("sequence", "").strip()
        usable = row.get("usable_for_rosetta", "").strip().lower()

        out_name = normalize_name(seq_name)

        cys_resnum = row.get("mapped_18_resnum", "").strip()
        glu_resnum = row.get("mapped_161_resnum", "").strip()

        cys_aa = row.get("mapped_18_aa", "").strip()
        glu_aa = row.get("mapped_161_aa", "").strip()

        if not seq_name:
            log("WARNING: skipped row with empty sequence name.")
            skipped += 1
            continue

        if usable != "yes":
            log(f"{seq_name}: skipped (usable_for_rosetta != yes)")
            skipped += 1
            continue

        if not cys_resnum or not glu_resnum:
            log(f"{seq_name}: ERROR (missing mapped residue number)")
            errors += 1
            continue

        if cys_aa != "C":
            log(f"{seq_name}: ERROR (mapped_18_aa is {cys_aa}, expected C)")
            errors += 1
            continue

        if glu_aa != "E":
            log(f"{seq_name}: ERROR (mapped_161_aa is {glu_aa}, expected E)")
            errors += 1
            continue

        text = make_constraint_text(cys_resnum, glu_resnum)

        out_file = OUTPUT_DIR / f"{out_name}.cst"
        with open(out_file, "w") as f:
            f.write(text)

        log(
            f"{seq_name} -> {out_name}: wrote {out_file} "
            f"(Cys {cys_resnum}{CHAIN_PROTEIN}, Glu {glu_resnum}{CHAIN_PROTEIN})"
        )
        written += 1

    log("=== Summary ===")
    log(f"Total rows: {len(rows)}")
    log(f"Constraint files written: {written}")
    log(f"Rows skipped: {skipped}")
    log(f"Errors: {errors}")
    log("=== Finished ===")


if __name__ == "__main__":
    main()
