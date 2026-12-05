#!/usr/bin/env python3

from pathlib import Path
import os
import csv
import sys
from datetime import datetime

# =========================
# SETTINGS
# =========================
PROJECT_ROOT = Path(os.environ.get("UPO_POCKETS_ROOT", Path(__file__).resolve().parents[1]))
ALIGNMENT_FILE = PROJECT_ROOT / "input_pdbs/MSA_all_UPOs.fa"
REFERENCE_NAME = "AncUPO_I"
REFERENCE_POSITIONS = [18, 161]
OUTPUT_CSV = PROJECT_ROOT / "2_list_MSA_Cys_Glu.csv"
LOG_FILE = PROJECT_ROOT / "log_2_list_MSA_Cys_Glu.log"


# =========================
# LOGGING
# =========================
def log(msg):
    timestamp = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    line = f"[{timestamp}] {msg}"
    print(line)
    with open(LOG_FILE, "a") as f:
        f.write(line + "\n")


# =========================
# FASTA READER
# =========================
def read_fasta(path):
    records = []
    header = None
    seq_lines = []

    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    records.append((header, "".join(seq_lines)))
                header = line[1:].strip()
                seq_lines = []
            else:
                seq_lines.append(line)

        if header is not None:
            records.append((header, "".join(seq_lines)))

    return records


# =========================
# HELPERS
# =========================
def find_reference_record(records, ref_name):
    matches = [(h, s) for h, s in records if ref_name in h]
    if not matches:
        raise ValueError(f"Reference '{ref_name}' not found.")
    if len(matches) > 1:
        log(f"WARNING: multiple matches for reference '{ref_name}', using first.")
    return matches[0]


def ungapped_pos_to_alignment_col(aligned_seq, residue_number):
    count = 0
    for i, aa in enumerate(aligned_seq):
        if aa != "-":
            count += 1
            if count == residue_number:
                return i
    raise ValueError(f"Reference residue {residue_number} not found.")


def alignment_col_to_ungapped_pos(aligned_seq, col):
    if aligned_seq[col] == "-":
        return None

    count = 0
    for i in range(col + 1):
        if aligned_seq[i] != "-":
            count += 1
    return count


def residue_at_ungapped_pos(seq_aligned, residue_number):
    count = 0
    for aa in seq_aligned:
        if aa != "-":
            count += 1
            if count == residue_number:
                return aa
    return None


def short_name(header):
    return header.split()[0]


# =========================
# MAIN
# =========================
def main():
    # reset log file
    open(LOG_FILE, "w").close()

    log("=== UPO residue mapping started ===")
    log(f"Alignment file: {ALIGNMENT_FILE}")
    log(f"Reference: {REFERENCE_NAME}")
    log(f"Reference positions: {REFERENCE_POSITIONS}")

    records = read_fasta(ALIGNMENT_FILE)

    if not records:
        log("ERROR: no sequences found.")
        sys.exit(1)

    lengths = {len(seq) for _, seq in records}
    if len(lengths) != 1:
        log("ERROR: sequences are not aligned (different lengths).")
        sys.exit(1)

    ref_header, ref_seq = find_reference_record(records, REFERENCE_NAME)
    ref_name = short_name(ref_header)

    log(f"Using reference sequence: {ref_name}")

    ref_cols = {}
    ref_identities = {}

    for pos in REFERENCE_POSITIONS:
        ref_cols[pos] = ungapped_pos_to_alignment_col(ref_seq, pos)
        ref_identities[pos] = residue_at_ungapped_pos(ref_seq, pos)

        log(f"Reference residue {pos}: {ref_identities[pos]} at alignment column {ref_cols[pos]+1}")

    # sanity checks
    if ref_identities[18] != "C":
        log(f"WARNING: residue 18 is {ref_identities[18]} (expected C)")
    if ref_identities[161] != "E":
        log(f"WARNING: residue 161 is {ref_identities[161]} (expected E)")

    rows = []
    usable_count = 0

    for header, seq in records:
        name = short_name(header)

        col18 = ref_cols[18]
        col161 = ref_cols[161]

        aa18 = seq[col18]
        aa161 = seq[col161]

        pos18 = alignment_col_to_ungapped_pos(seq, col18)
        pos161 = alignment_col_to_ungapped_pos(seq, col161)

        status18 = "gap" if pos18 is None else "ok"
        status161 = "gap" if pos161 is None else "ok"

        usable = (
            status18 == "ok" and
            status161 == "ok" and
            aa18 == "C" and
            aa161 == "E"
        )

        if usable:
            usable_count += 1

        log(
            f"{name}: "
            f"Cys18→ {pos18} ({aa18}) [{status18}], "
            f"Glu161→ {pos161} ({aa161}) [{status161}] → "
            f"{'OK' if usable else 'REJECT'}"
        )

        row = {
            "sequence": name,
            "header": header,

            "ref_18_aligncol": col18 + 1,
            "mapped_18_resnum": pos18 if pos18 else "",
            "mapped_18_aa": aa18 if aa18 != "-" else "-",
            "mapped_18_status": status18,

            "ref_161_aligncol": col161 + 1,
            "mapped_161_resnum": pos161 if pos161 else "",
            "mapped_161_aa": aa161 if aa161 != "-" else "-",
            "mapped_161_status": status161,

            "usable_for_rosetta": "yes" if usable else "no",
        }

        rows.append(row)

    # write CSV
    fieldnames = list(rows[0].keys())

    with open(OUTPUT_CSV, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)

    log(f"Output written to: {OUTPUT_CSV}")
    log(f"Usable sequences: {usable_count}/{len(rows)}")

    log("=== Finished ===")


if __name__ == "__main__":
    main()
