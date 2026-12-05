#!/usr/bin/env python3

import csv
import os
import re
from pathlib import Path
from collections import Counter

# =========================================================
# SETTINGS
# =========================================================

PROJECT_ROOT = Path(os.environ.get("UPO_POCKETS_ROOT", Path(__file__).resolve().parents[1]))

INPUT_CSV = PROJECT_ROOT / "4_pocket_characteristics_local_volume_all_surface_unique_noweighting.csv"
OUTPUT_CSV = PROJECT_ROOT / "4_pocket_characteristics_local_volume_highest_surface_unique_noweighting.csv"

FILE_COL = "file name"
UPO_NAME_COL = "UPO_name"
VOLUME_COL = "local_volume_A3"
RESIDUES_COL = "residues_within_5A_of_local_pocket"

STANDARD_AMINO_ACIDS = [
    "ALA", "VAL", "ILE", "LEU", "MET",
    "PHE", "TYR", "TRP",
    "GLY", "PRO", "CYS",
    "SER", "THR", "ASN", "GLN",
    "ARG", "HIS", "LYS", "ASP", "GLU"
]

AA3_MIXED = {
    "Ala": "ALA", "Val": "VAL", "Ile": "ILE", "Leu": "LEU", "Met": "MET",
    "Phe": "PHE", "Tyr": "TYR", "Trp": "TRP", "Gly": "GLY", "Pro": "PRO",
    "Cys": "CYS", "Ser": "SER", "Thr": "THR", "Asn": "ASN", "Gln": "GLN",
    "Arg": "ARG", "His": "HIS", "Lys": "LYS", "Asp": "ASP", "Glu": "GLU",
    "ALA": "ALA", "VAL": "VAL", "ILE": "ILE", "LEU": "LEU", "MET": "MET",
    "PHE": "PHE", "TYR": "TYR", "TRP": "TRP", "GLY": "GLY", "PRO": "PRO",
    "CYS": "CYS", "SER": "SER", "THR": "THR", "ASN": "ASN", "GLN": "GLN",
    "ARG": "ARG", "HIS": "HIS", "LYS": "LYS", "ASP": "ASP", "GLU": "GLU",
}

UNPOLAR_AA = {"ALA", "VAL", "ILE", "LEU", "MET", "GLY", "PRO", "CYS"}
POLAR_AA = {"SER", "THR", "ASN", "GLN"}
CHARGED_AA = {"ARG", "LYS", "ASP", "GLU"}
CHARGEDPOS_AA = {"ARG", "LYS"}
CHARGEDNEG_AA = {"ASP", "GLU"}
AROMATIC_AA = {"PHE", "TYR", "TRP", "HIS"}
SMALL_AA = {"GLY", "ALA", "SER", "CYS"}


# =========================================================
# HELPERS
# =========================================================

def read_csv_dicts(path: Path):
    with open(path, newline="", encoding="utf-8-sig") as f:
        reader = csv.DictReader(f)
        rows = []
        for row in reader:
            clean_row = {}
            for key, value in row.items():
                clean_key = key.strip() if isinstance(key, str) else key
                clean_value = value.strip() if isinstance(value, str) else value
                clean_row[clean_key] = clean_value
            rows.append(clean_row)
        fieldnames = [x.strip() if isinstance(x, str) else x for x in reader.fieldnames]
        return fieldnames, rows


def write_csv_dicts(path: Path, rows, fieldnames):
    with open(path, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def extract_upo_name_from_filename(file_name: str) -> str:
    name = Path(file_name).name.strip()

    if name.endswith(".pdb"):
        name = name[:-4]

    if name.endswith("_out"):
        name = name[:-4]

    name = re.sub(r"_trimmed_\d{4}$", "", name)
    name = re.sub(r"_trimmed$", "", name)
    name = re.sub(r"_\d{4}$", "", name)

    return name


def get_upo_name(row: dict) -> str:
    upo_name = row.get(UPO_NAME_COL, "").strip()
    if upo_name:
        return upo_name
    return extract_upo_name_from_filename(row.get(FILE_COL, ""))


def safe_float(value):
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def parse_residue_counts(residue_string: str) -> Counter:
    counts = Counter()

    if not residue_string:
        return counts

    tokens = residue_string.split()
    for i in range(0, len(tokens) - 1, 2):
        resn_raw = tokens[i]
        if resn_raw in AA3_MIXED:
            aa3 = AA3_MIXED[resn_raw]
            counts[aa3] += 1

    return counts


def add_amino_acid_summary(row: dict):
    aa_counts = parse_residue_counts(row.get(RESIDUES_COL, ""))

    total_residues = sum(aa_counts.values())

    row["Total amino acid residues"] = total_residues
    row["Unpolar AA"] = sum(aa_counts.get(aa, 0) for aa in UNPOLAR_AA)
    row["Polar AA"] = sum(aa_counts.get(aa, 0) for aa in POLAR_AA)
    row["Charged AA"] = sum(aa_counts.get(aa, 0) for aa in CHARGED_AA)
    row["Positively charged AA"] = sum(aa_counts.get(aa, 0) for aa in CHARGEDPOS_AA)
    row["Negatively charged AA"] = sum(aa_counts.get(aa, 0) for aa in CHARGEDNEG_AA)
    row["Aromatic AA"] = sum(aa_counts.get(aa, 0) for aa in AROMATIC_AA)
    row["Small AA"] = sum(aa_counts.get(aa, 0) for aa in SMALL_AA)

    if total_residues > 0:
        row["Proportion unpolar AA"] = round(row["Unpolar AA"] / total_residues, 3)
        row["Proportion small AA"] = round(row["Small AA"] / total_residues, 3)
        row["Proportion aromatic AA"] = round(row["Aromatic AA"] / total_residues, 3)
    else:
        row["Proportion unpolar AA"] = 0.0
        row["Proportion small AA"] = 0.0
        row["Proportion aromatic AA"] = 0.0

    for aa in STANDARD_AMINO_ACIDS:
        row[aa] = aa_counts.get(aa, 0)

    return row


# =========================================================
# MAIN
# =========================================================

def main():
    if not INPUT_CSV.is_file():
        raise FileNotFoundError(f"Input CSV not found: {INPUT_CSV}")

    input_fieldnames, rows = read_csv_dicts(INPUT_CSV)

    required_cols = {FILE_COL, VOLUME_COL, RESIDUES_COL}
    missing = [col for col in required_cols if col not in rows[0]] if rows else list(required_cols)
    if missing:
        raise KeyError(f"Missing required columns: {missing}")

    best_by_upo = {}
    skipped_rows = 0

    for row in rows:
        upo_name = get_upo_name(row)
        if not upo_name:
            skipped_rows += 1
            continue

        volume = safe_float(row.get(VOLUME_COL))
        if volume is None:
            skipped_rows += 1
            continue

        row_copy = dict(row)
        row_copy[UPO_NAME_COL] = upo_name

        current_best = best_by_upo.get(upo_name)
        if current_best is None:
            best_by_upo[upo_name] = row_copy
        else:
            current_best_volume = safe_float(current_best.get(VOLUME_COL))
            if current_best_volume is None or volume > current_best_volume:
                best_by_upo[upo_name] = row_copy

    output_rows = []
    for upo_name, row in best_by_upo.items():
        row = add_amino_acid_summary(dict(row))
        output_rows.append(row)

    summary_fields = [
        "Total amino acid residues",
        "Unpolar AA",
        "Polar AA",
        "Charged AA",
        "Positively charged AA",
        "Negatively charged AA",
        "Aromatic AA",
        "Small AA",
        "Proportion unpolar AA",
        "Proportion small AA",
        "Proportion aromatic AA",
    ]

    aa_fields = list(STANDARD_AMINO_ACIDS)

    fieldnames = []
    for col in input_fieldnames:
        if col not in fieldnames:
            fieldnames.append(col)

    if UPO_NAME_COL not in fieldnames:
        fieldnames.append(UPO_NAME_COL)

    for col in summary_fields:
        if col not in fieldnames:
            fieldnames.append(col)

    for col in aa_fields:
        if col not in fieldnames:
            fieldnames.append(col)

    write_csv_dicts(OUTPUT_CSV, output_rows, fieldnames)

    print("Done.")
    print(f"Input CSV: {INPUT_CSV}")
    print(f"Output CSV: {OUTPUT_CSV}")
    print(f"Input rows: {len(rows)}")
    print(f"Selected highest-volume rows: {len(output_rows)}")
    print(f"Skipped rows without usable UPO_name or volume: {skipped_rows}")


if __name__ == "__main__":
    main()
