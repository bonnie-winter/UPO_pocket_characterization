#!/usr/bin/env python3

import math
import csv
import logging
from pathlib import Path
import os

# =========================
# Settings
# =========================
PROJECT_ROOT = Path(os.environ.get("UPO_POCKETS_ROOT", Path(__file__).resolve().parents[1]))
INPUT_DIR = PROJECT_ROOT / "input_pdbs"
OUTPUT_DIR = PROJECT_ROOT / "1_trimmed_pdbs"
OUTPUT_DIR.mkdir(exist_ok=True)

SUMMARY_FILE = PROJECT_ROOT / "1_trimm_cterm_heme_all_summary.csv"
LOG_FILE = PROJECT_ROOT / "1_trimm_cterm_heme_all.log"

CHAIN = "A"
LOW_CUTOFF = 60.0
STABLE_CUTOFF = 70.0
STABLE_RUN = 5
HEME_DISTANCE = 20.0

HEME_NAMES = {"HEM", "HEC", "HEA", "HEO", "HEB", "HE", "HEME"}

logging.basicConfig(
    filename=LOG_FILE,
    filemode="w",
    level=logging.INFO,
    format="%(asctime)s | %(levelname)s | %(message)s"
)


def parse_atom(line):
    return {
        "record": line[0:6].strip(),
        "atom_name": line[12:16].strip(),
        "resn": line[17:20].strip(),
        "chain": line[21].strip(),
        "resi": line[22:26].strip(),
        "icode": line[26].strip(),
        "x": float(line[30:38]),
        "y": float(line[38:46]),
        "z": float(line[46:54]),
        "b": float(line[60:66]),
        "line": line,
    }


def dist(a, b):
    return math.sqrt(
        (a["x"] - b["x"]) ** 2 +
        (a["y"] - b["y"]) ** 2 +
        (a["z"] - b["z"]) ** 2
    )


def load_structure(pdb_file):
    atoms = []
    residues = []
    residue_map = {}

    with open(pdb_file) as f:
        for line in f:
            if not line.startswith(("ATOM", "HETATM")):
                continue

            atom = parse_atom(line)
            atoms.append(atom)

            if atom["record"] == "ATOM" and atom["chain"] == CHAIN:
                key = (atom["chain"], atom["resi"], atom["icode"], atom["resn"])
                if key not in residue_map:
                    residue_map[key] = {"key": key, "atoms": []}
                    residues.append(residue_map[key])
                residue_map[key]["atoms"].append(atom)

    return atoms, residues


def mean_plddt(residue):
    atoms = residue["atoms"]
    if not atoms:
        return 0.0
    return sum(a["b"] for a in atoms) / len(atoms)


def get_heme_fe_atom(atoms):
    """
    Find the heme iron atom only.
    """
    for a in atoms:
        if (
            a["atom_name"].strip().upper() == "FE"
            and a["resn"].strip().upper() in HEME_NAMES
        ):
            return a, "heme_fe"
    return None, "none"


def min_dist_residue_to_atom(residue, atom):
    dmin = float("inf")
    for a in residue["atoms"]:
        d = dist(a, atom)
        if d < dmin:
            dmin = d
    return dmin


def find_trim_index(residues):
    """
    Trim only a true low-confidence C-terminal tail.
    Only consider trimming if the actual last residue is low-confidence.
    """
    if not residues:
        return None

    plddts = [mean_plddt(r) for r in residues]

    if plddts[-1] >= LOW_CUTOFF:
        return None

    stable_count = 0

    for i in range(len(residues) - 1, -1, -1):
        val = plddts[i]

        if val > STABLE_CUTOFF:
            stable_count += 1
            if stable_count >= STABLE_RUN:
                return i + STABLE_RUN
        else:
            stable_count = 0

    return None


def process_pdb(pdb_file):
    atoms, residues = load_structure(pdb_file)
    heme_fe, heme_mode = get_heme_fe_atom(atoms)

    result = {
        "file": pdb_file.name,
        "trimmed": False,
        "reason": "",
        "heme_detection": heme_mode,
        "n_trimmed": 0,
        "first_trimmed": "",
        "last_trimmed": "",
        "mean_tail_plddt": "",
        "min_tail_heme_distance": "",
    }

    if not residues:
        result["reason"] = "no_residues_in_chain"
        return result

    if heme_fe is None:
        result["reason"] = "no_heme_fe_found"
        return result

    trim_index = find_trim_index(residues)
    cterm_scores = [round(mean_plddt(r), 2) for r in residues[-10:]]
    logging.info(f"{pdb_file.name} | last_10_residue_plddt={cterm_scores} | trim_index={trim_index}")

    if trim_index is None or trim_index >= len(residues):
        result["reason"] = "no_low_conf_cterm_tail"
        return result

    tail = residues[trim_index:]
    if not tail:
        result["reason"] = "empty_tail"
        return result

    min_tail_heme_dist = min(min_dist_residue_to_atom(r, heme_fe) for r in tail)
    result["min_tail_heme_distance"] = round(min_tail_heme_dist, 2)

    if min_tail_heme_dist > HEME_DISTANCE:
        result["reason"] = "tail_not_near_heme_fe"
        return result

    trim_keys = {r["key"] for r in tail}
    out_file = OUTPUT_DIR / f"{pdb_file.stem}_trimmed.pdb"

    with open(out_file, "w") as out:
        for atom in atoms:
            if atom["record"] == "ATOM" and atom["chain"] == CHAIN:
                key = (atom["chain"], atom["resi"], atom["icode"], atom["resn"])
                if key in trim_keys:
                    continue
            out.write(atom["line"])

    result["trimmed"] = True
    result["reason"] = "trimmed"
    result["n_trimmed"] = len(tail)
    result["first_trimmed"] = tail[0]["key"][1]
    result["last_trimmed"] = tail[-1]["key"][1]
    result["mean_tail_plddt"] = round(sum(mean_plddt(r) for r in tail) / len(tail), 2)

    return result


def main():
    if not INPUT_DIR.exists():
        raise SystemExit(f"Input directory not found: {INPUT_DIR}")

    pdb_files = sorted(INPUT_DIR.glob("*.pdb"))

    if not pdb_files:
        print(f"No .pdb files found in {INPUT_DIR}")
        return

    print(f"Processing {len(pdb_files)} PDB files...")
    logging.info(f"Processing {len(pdb_files)} PDB files from {INPUT_DIR}")

    results = []

    for pdb_file in pdb_files:
        print(f"→ {pdb_file.name}")
        logging.info(f"Processing {pdb_file.name}")

        result = process_pdb(pdb_file)
        results.append(result)

        if result["trimmed"]:
            logging.info(
                f"TRIMMED | {pdb_file.name} | "
                f"n={result['n_trimmed']} | "
                f"{result['first_trimmed']}-{result['last_trimmed']} | "
                f"mean_pLDDT={result['mean_tail_plddt']} | "
                f"min_tail_Fe_distance={result['min_tail_heme_distance']}"
            )
        else:
            logging.info(
                f"SKIPPED | {pdb_file.name} | "
                f"reason={result['reason']} | "
                f"heme_detection={result['heme_detection']}"
            )

    fieldnames = [
        "file",
        "trimmed",
        "reason",
        "heme_detection",
        "n_trimmed",
        "first_trimmed",
        "last_trimmed",
        "mean_tail_plddt",
        "min_tail_heme_distance",
    ]

    with open(SUMMARY_FILE, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(results)

    print("\nDone.")
    print(f"Trimmed PDBs written to: {OUTPUT_DIR}")
    print(f"Summary written to: {SUMMARY_FILE}")
    print(f"Log written to: {LOG_FILE}")


if __name__ == "__main__":
    main()
