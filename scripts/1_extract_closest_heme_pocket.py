#!/usr/bin/env python3

import re
import csv
import math
from pathlib import Path
import os
from collections import Counter

# Paths are relative to the repository root, or UPO_POCKETS_ROOT if set.
PROJECT_ROOT = Path(os.environ.get("UPO_POCKETS_ROOT", Path(__file__).resolve().parents[1]))
base_dir = PROJECT_ROOT / "1_fpocket"
output_file = PROJECT_ROOT / "1_extract_closest_heme_pocket_summary.csv"

# Standard amino acids
STANDARD_AMINO_ACIDS = [
    "ALA", "VAL", "ILE", "LEU", "MET",
    "PHE", "TYR", "TRP",
    "GLY", "PRO", "CYS",
    "SER", "THR", "ASN", "GLN",
    "ARG", "HIS", "LYS", "ASP", "GLU"
]

# Amino-acid classes
UNPOLAR_AA = {"ALA", "VAL", "ILE", "LEU", "MET", "GLY", "PRO", "CYS"}
POLAR_AA = {"SER", "THR", "ASN", "GLN"}
CHARGED_AA = {"ARG", "LYS", "ASP", "GLU"}
CHARGEDPOS_AA = {"ARG", "LYS"}
CHARGEDNEG_AA = {"ASP", "GLU"}
AROMATIC_AA = {"PHE", "TYR", "TRP", "HIS"}
SMALL_AA = {"GLY", "ALA", "SER", "CYS"}


def extract_pocket_blocks(text: str):
    pattern = r"(Pocket\s+(\d+)\s*:\s*\n.*?)(?=\nPocket\s+\d+\s*:|\Z)"
    matches = re.findall(pattern, text, re.DOTALL)
    return [(int(pocket_num), block) for block, pocket_num in matches]


def extract_value(block: str, label: str):
    pattern = rf"{re.escape(label)}\s*:\s*([-+]?\d*\.?\d+(?:[eE][-+]?\d+)?)"
    match = re.search(pattern, block, re.IGNORECASE)
    return float(match.group(1)) if match else None


def parse_pdb_atom_line(line: str):
    record = line[0:6].strip()
    atom_name = line[12:16].strip()
    resname = line[17:20].strip().upper()
    chain = line[21].strip()
    resseq = line[22:26].strip()

    try:
        x = float(line[30:38].strip())
        y = float(line[38:46].strip())
        z = float(line[46:54].strip())
    except ValueError:
        return None

    return {
        "record": record,
        "atom_name": atom_name,
        "resname": resname,
        "chain": chain,
        "resseq": resseq,
        "x": x,
        "y": y,
        "z": z,
    }


def distance(coord1, coord2):
    return math.sqrt(
        (coord1[0] - coord2[0]) ** 2 +
        (coord1[1] - coord2[1]) ** 2 +
        (coord1[2] - coord2[2]) ** 2
    )


def get_heme_fe_coord(pdb_file: Path):
    heme_resnames = {"HEM", "HEC", "HEA", "HEO", "HEB", "HEME"}

    if not pdb_file.exists():
        raise FileNotFoundError(f"Structure PDB file not found: {pdb_file}")

    fe_candidates = []

    with pdb_file.open("r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            if not (line.startswith("ATOM") or line.startswith("HETATM")):
                continue

            atom = parse_pdb_atom_line(line)
            if atom is None:
                continue

            if atom["atom_name"].upper() == "FE" and atom["resname"] in heme_resnames:
                fe_candidates.append((atom["x"], atom["y"], atom["z"]))

    if not fe_candidates:
        raise ValueError(f"No heme Fe atom found in {pdb_file}")

    if len(fe_candidates) > 1:
        print(f"Warning: multiple heme Fe atoms found in {pdb_file}; using the first one.")

    return fe_candidates[0]


def pocket_min_distance_to_heme_fe(pocket_pdb_file: Path, fe_coord):
    if not pocket_pdb_file.exists():
        raise FileNotFoundError(f"Pocket PDB file not found: {pocket_pdb_file}")

    min_dist = None

    with pocket_pdb_file.open("r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            if not (line.startswith("ATOM") or line.startswith("HETATM")):
                continue

            atom = parse_pdb_atom_line(line)
            if atom is None:
                continue

            atom_coord = (atom["x"], atom["y"], atom["z"])
            d = distance(atom_coord, fe_coord)

            if min_dist is None or d < min_dist:
                min_dist = d

    if min_dist is None:
        raise ValueError(f"No atoms found in pocket file {pocket_pdb_file}")

    return min_dist


def parse_pocket_residues(pdb_file: Path):
    if not pdb_file.exists():
        raise FileNotFoundError(f"Pocket PDB file not found: {pdb_file}")

    lines = pdb_file.read_text(encoding="utf-8", errors="ignore").splitlines()
    lines = lines[20:]  # skip first 20 lines

    unique_residues = {}

    for line in lines:
        if not line.startswith("ATOM"):
            continue

        resname = line[17:20].strip().upper()
        chain = line[21].strip()
        resseq = line[22:26].strip()

        if resname not in STANDARD_AMINO_ACIDS:
            continue

        key = (chain, resseq)
        if key not in unique_residues:
            unique_residues[key] = resname

    residues_list = []
    for (chain, resseq), resname in unique_residues.items():
        try:
            resnum = int(resseq)
        except ValueError:
            continue
        residues_list.append((resnum, resname, chain))

    residues_list.sort(key=lambda x: (x[0], x[2]))

    formatted_residue_list = " ".join(
        f"{resname.capitalize()} {resnum}" for resnum, resname, chain in residues_list
    )

    aa_counts = Counter(resname for resnum, resname, chain in residues_list)

    return formatted_residue_list, aa_counts


def find_structure_pdb(out_dir: Path, structure_name: str):
    """
    Find the original structure PDB stored inside the *_out directory.
    Tries the expected name first, then falls back to any .pdb file that is
    not a pocket file.
    """
    expected = out_dir / f"{structure_name}.pdb"
    if expected.exists():
        return expected

    candidates = [
        p for p in out_dir.glob("*.pdb")
        if not p.name.startswith("pocket")
    ]

    if len(candidates) == 1:
        return candidates[0]

    if not candidates:
        raise FileNotFoundError(f"No structure PDB found in {out_dir}")

    raise ValueError(
        f"Multiple candidate structure PDB files found in {out_dir}: "
        + ", ".join(p.name for p in candidates)
    )


def process_structure(out_dir: Path):
    if not out_dir.name.endswith("_out"):
        raise ValueError(f"Not an fpocket output folder: {out_dir}")

    structure_name = out_dir.name[:-4]  # remove trailing "_out"

    pdb_file = find_structure_pdb(out_dir, structure_name)
    info_file = out_dir / f"{structure_name}_info.txt"
    pockets_dir = out_dir / "pockets"

    if not info_file.exists():
        raise FileNotFoundError(f"Info file not found: {info_file}")

    if not pockets_dir.exists():
        raise FileNotFoundError(f"Pockets directory not found: {pockets_dir}")

    fe_coord = get_heme_fe_coord(pdb_file)

    text = info_file.read_text(encoding="utf-8", errors="ignore")
    pockets = extract_pocket_blocks(text)

    if not pockets:
        raise ValueError(f"No 'Pocket X :' sections found in {info_file}")

    rows = []
    for pocket_number, block in pockets:
        pocket_pdb = pockets_dir / f"pocket{pocket_number}_atm.pdb"

        if not pocket_pdb.exists():
            print(f"Warning: missing {pocket_pdb}, skipping this pocket.")
            continue

        min_fe_distance = pocket_min_distance_to_heme_fe(pocket_pdb, fe_coord)

        row = {
            "file name": pdb_file.name,
            "structure name": structure_name,
            "Pocket": pocket_number,
            "Min distance to heme Fe": round(min_fe_distance, 3),
            "Score": extract_value(block, "Score"),
            "Druggability Score": extract_value(block, "Druggability Score"),
            "Total SASA": extract_value(block, "Total SASA"),
            "Polar SASA": extract_value(block, "Polar SASA"),
            "Apolar SASA": extract_value(block, "Apolar SASA"),
            "Volume": extract_value(block, "Volume"),
            "Volume score": extract_value(block, "Volume score"),
            "Hydrophobicity score": extract_value(block, "Hydrophobicity score"),
            "Polarity score": extract_value(block, "Polarity score"),
            "Charge Score": extract_value(block, "Charge score"),
            "Proportion of polar atoms": extract_value(block, "Proportion of polar atoms"),
            "Alpha sphere density": extract_value(block, "Alpha sphere density"),
        }
        rows.append(row)

    if not rows:
        raise ValueError(f"No usable pockets found for {structure_name}")

    best_row = min(rows, key=lambda x: x["Min distance to heme Fe"])
    best_pocket_number = best_row["Pocket"]

    pocket_pdb = pockets_dir / f"pocket{best_pocket_number}_atm.pdb"
    formatted_residues, aa_counts = parse_pocket_residues(pocket_pdb)

    best_row["Pocket residues"] = formatted_residues

    total_residues = sum(aa_counts.values())
    best_row["Total amino acid residues"] = total_residues

    for aa in STANDARD_AMINO_ACIDS:
        best_row[aa] = aa_counts.get(aa, 0)

    best_row["Unpolar AA"] = sum(aa_counts.get(aa, 0) for aa in UNPOLAR_AA)
    best_row["Polar AA"] = sum(aa_counts.get(aa, 0) for aa in POLAR_AA)
    best_row["Charged AA"] = sum(aa_counts.get(aa, 0) for aa in CHARGED_AA)
    best_row["Positively charged AA"] = sum(aa_counts.get(aa, 0) for aa in CHARGEDPOS_AA)
    best_row["Negatively charged AA"] = sum(aa_counts.get(aa, 0) for aa in CHARGEDNEG_AA)
    best_row["Aromatic AA"] = sum(aa_counts.get(aa, 0) for aa in AROMATIC_AA)
    best_row["Small AA"] = sum(aa_counts.get(aa, 0) for aa in SMALL_AA)

    if total_residues > 0:
        best_row["Proportion unpolar AA"] = round(best_row["Unpolar AA"] / total_residues, 3)
        best_row["Proportion aromatic AA"] = round(best_row["Aromatic AA"] / total_residues, 3)
        best_row["Proportion small AA"] = round(best_row["Small AA"] / total_residues, 3)
    else:
        best_row["Proportion unpolar AA"] = 0.0
        best_row["Proportion aromatic AA"] = 0.0
        best_row["Proportion small AA"] = 0.0

    return best_row


def main():
    if not base_dir.exists():
        raise FileNotFoundError(f"Directory not found: {base_dir.resolve()}")

    out_dirs = sorted([p for p in base_dir.glob("*_out") if p.is_dir()])

    if not out_dirs:
        raise FileNotFoundError(
            f"No *_out folders found in {base_dir.resolve()}"
        )

    all_rows = []
    failed = []

    for out_dir in out_dirs:
        try:
            row = process_structure(out_dir)
            all_rows.append(row)
            print(
                f"Processed {row['file name']} -> Pocket {row['Pocket']} "
                f"(min Fe distance = {row['Min distance to heme Fe']})"
            )
        except Exception as e:
            failed.append((out_dir.name, str(e)))
            print(f"Skipped {out_dir.name}: {e}")

    print(f"Number of rows: {len(all_rows)}")

    if not all_rows:
        raise ValueError("No structures could be processed successfully.")

    fieldnames = [
        "file name",
        "structure name",
        "Pocket",
        "Min distance to heme Fe",
        "Score",
        "Druggability Score",
        "Total SASA",
        "Polar SASA",
        "Apolar SASA",
        "Volume",
        "Volume score",
        "Hydrophobicity score",
        "Polarity score",
        "Charge Score",
        "Proportion of polar atoms",
        "Alpha sphere density",
        "Pocket residues",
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
    ] + STANDARD_AMINO_ACIDS

    with output_file.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(all_rows)

    print(f"\nOutput written to: {output_file.resolve()}")
    print(f"Successfully processed: {len(all_rows)} file(s)")

    if failed:
        print(f"Failed: {len(failed)} file(s)")
        for fname, err in failed:
            print(f"  {fname}: {err}")


if __name__ == "__main__":
    main()
