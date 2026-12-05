#!/usr/bin/env python3

import csv
import os
import re
import math
from pathlib import Path

# =========================================================
# SETTINGS
# =========================================================

PROJECT_ROOT = Path(os.environ.get("UPO_POCKETS_ROOT", Path(__file__).resolve().parents[1]))

SUMMARY_CSV = PROJECT_ROOT / "3_postprocess_fpocket_local_volume_summary.csv"
STRUCTURE_INPUT_DIR = PROJECT_ROOT / "input_pdbs"
STRUCTURE_TRIMMED_DIR = PROJECT_ROOT / "1_trimmed_pdbs"
ROSETTA_RESULTS_DIR = PROJECT_ROOT / "2_rosetta_relax/results"
LOCAL_POCKET_DIR = PROJECT_ROOT / "3_postprocess_fpocket_local_volume"

OUTPUT_CSV = PROJECT_ROOT / "3_local_surface_based_hydrophobicity_summary_surface_unique_noweighting.csv"

PROTEIN_CHAIN = "A"

# Atom is counted as pocket-lining if its minimum distance to the
# surface of any retained local sphere is <= this cutoff
ATOM_SURFACE_CUTOFF = 2.0  # Å

AROMATIC_RESIDUES = {"PHE", "TYR", "TRP", "HIS"}


# =========================================================
# HELPERS
# =========================================================

def dist(a, b):
    return math.sqrt(
        (a[0] - b[0]) ** 2 +
        (a[1] - b[1]) ** 2 +
        (a[2] - b[2]) ** 2
    )


def parse_pdb_atom_line(line: str):
    if not (line.startswith("ATOM") or line.startswith("HETATM")):
        return None

    try:
        return {
            "record": line[:6].strip(),
            "atom_name": line[12:16].strip(),
            "resn": line[17:20].strip(),
            "chain": line[21].strip(),
            "resi": line[22:26].strip(),
            "coord": (
                float(line[30:38].strip()),
                float(line[38:46].strip()),
                float(line[46:54].strip()),
            ),
            "element": line[76:78].strip().upper() if len(line) >= 78 else "",
        }
    except ValueError:
        return None


def parse_vert_pqr_line(line: str):
    if not (line.startswith("ATOM") or line.startswith("HETATM")):
        return None

    parts = line.split()
    if len(parts) < 10:
        return None

    try:
        x = float(parts[5])
        y = float(parts[6])
        z = float(parts[7])
        charge = float(parts[8])
        radius = float(parts[9])
        return {
            "coord": (x, y, z),
            "charge": charge,
            "radius": radius,
        }
    except ValueError:
        return None


def read_structure_atoms(pdb_path: Path, protein_chain="A"):
    atoms = []

    with open(pdb_path, "r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            parsed = parse_pdb_atom_line(line)
            if parsed is None:
                continue

            if parsed["record"] != "ATOM":
                continue

            if protein_chain and parsed["chain"] != protein_chain:
                continue

            if not parsed["element"]:
                atom_name = parsed["atom_name"].strip()
                if atom_name:
                    parsed["element"] = atom_name[0].upper()

            atoms.append(parsed)

    return atoms


def read_local_spheres(local_vert_pqr: Path):
    spheres = []
    with open(local_vert_pqr, "r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            parsed = parse_vert_pqr_line(line)
            if parsed is not None:
                spheres.append(parsed)
    return spheres


def classify_atom_for_local_chemistry(atom):
    """
    Returns one of:
      aromatic_carbon
      aliphatic_carbon
      polar
      None
    """
    element = (atom.get("element") or "").upper()
    resn = (atom.get("resn") or "").upper()

    if element == "C":
        if resn in AROMATIC_RESIDUES:
            return "aromatic_carbon"
        return "aliphatic_carbon"

    if element in {"O", "N", "S"}:
        return "polar"

    return None


def atom_to_sphere_surface_distance(atom_coord, sphere):
    """
    Distance from atom to sphere surface:
      max(0, distance(atom, sphere_center) - sphere_radius)

    If atom lies inside the sphere, distance is 0.
    """
    d_center = dist(atom_coord, sphere["coord"])
    return max(0.0, d_center - sphere["radius"])


def min_atom_to_any_sphere_surface_distance(atom_coord, spheres):
    """
    Minimum distance from one atom to the surface of any local sphere.
    """
    min_d = None
    for sphere in spheres:
        d_surface = atom_to_sphere_surface_distance(atom_coord, sphere)
        if min_d is None or d_surface < min_d:
            min_d = d_surface
    return min_d


def local_pocket_chemistry(
    structure_pdb: Path,
    local_vert_pqr: Path,
    protein_chain="A",
    surface_cutoff=2.0,
):
    structure_atoms = read_structure_atoms(structure_pdb, protein_chain=protein_chain)
    spheres = read_local_spheres(local_vert_pqr)

    if not structure_atoms:
        return {"note": "no structure atoms found"}
    if not spheres:
        return {"note": "no local spheres found"}

    total_atoms_used = 0
    total_aromatic_C = 0
    total_aliphatic_C = 0
    total_O = 0
    total_N = 0
    total_S = 0

    for atom in structure_atoms:
        cls = classify_atom_for_local_chemistry(atom)
        if cls is None:
            continue

        min_surface_d = min_atom_to_any_sphere_surface_distance(atom["coord"], spheres)
        if min_surface_d is None:
            continue

        # Each atom is counted only once, based on its minimum distance
        # to the surface of any local fpocket sphere
        if min_surface_d > surface_cutoff:
            continue

        total_atoms_used += 1
        element = atom["element"].upper()

        if cls == "aromatic_carbon":
            total_aromatic_C += 1
        elif cls == "aliphatic_carbon":
            total_aliphatic_C += 1
        elif cls == "polar":
            if element == "O":
                total_O += 1
            elif element == "N":
                total_N += 1
            elif element == "S":
                total_S += 1

    total_polar = total_O + total_N + total_S
    total_classified = total_aromatic_C + total_aliphatic_C + total_polar

    if total_classified > 0:
        local_hydrophobicity_allC = (total_aromatic_C + total_aliphatic_C) / total_classified
        local_aromatic_carbon_fraction = total_aromatic_C / total_classified
        local_aliphatic_carbon_fraction = total_aliphatic_C / total_classified
        local_polar_fraction = total_polar / total_classified
    else:
        local_hydrophobicity_allC = None
        local_aromatic_carbon_fraction = None
        local_aliphatic_carbon_fraction = None
        local_polar_fraction = None

    return {
        "n_local_spheres": len(spheres),
        "n_unique_neighbor_atoms": total_atoms_used,
        "local_hydrophobicity_allC": local_hydrophobicity_allC,
        "local_aromatic_carbon_fraction": local_aromatic_carbon_fraction,
        "local_aliphatic_carbon_fraction": local_aliphatic_carbon_fraction,
        "local_polar_fraction": local_polar_fraction,
        "total_aromatic_C": total_aromatic_C,
        "total_aliphatic_C": total_aliphatic_C,
        "total_O": total_O,
        "total_N": total_N,
        "total_S": total_S,
        "note": "",
    }


def parse_csv_structure_name(csv_file_name: str):
    """
    Examples:
      AacUPO_out.pdb              -> stem='AacUPO'
      AacUPO_trimmed_out.pdb      -> stem='AacUPO_trimmed'
      AacUPO_0001_out.pdb         -> stem='AacUPO_0001'
      AacUPO_trimmed_0001_out.pdb -> stem='AacUPO_trimmed_0001'
    """
    name = csv_file_name
    if name.endswith(".pdb"):
        name = name[:-4]

    if not name.endswith("_out"):
        raise ValueError(f"Expected file name ending with '_out.pdb': {csv_file_name}")

    stem = name[:-4]
    return stem


def classify_structure_source(path: Path) -> str:
    s = str(path)
    if "/2_rosetta_relax/results/" in s:
        return "rosetta"
    if "/1_trimmed_pdbs/" in s:
        return "trimmed"
    if "/input_pdbs/" in s:
        return "input"
    return "other"


def map_stem_to_structure_file(structure_stem: str) -> Path:
    """
    Exact name-based mapping:

    AacUPO               -> input_pdbs/AacUPO.pdb
    AacUPO_trimmed       -> 1_trimmed_pdbs/AacUPO_trimmed.pdb
    AacUPO_0001          -> 2_rosetta_relax/results/AacUPO/AacUPO_0001.pdb
    AacUPO_trimmed_0001  -> 2_rosetta_relax/results/AacUPO_trimmed/AacUPO_trimmed_0001.pdb
    """
    m = re.match(r"^(.*)_(\d{4})$", structure_stem)
    if m:
        parent_name = m.group(1)
        candidate = ROSETTA_RESULTS_DIR / parent_name / f"{structure_stem}.pdb"
        if candidate.is_file():
            return candidate
        raise FileNotFoundError(f"Rosetta structure not found: {candidate}")

    if structure_stem.endswith("_trimmed"):
        candidate = STRUCTURE_TRIMMED_DIR / f"{structure_stem}.pdb"
        if candidate.is_file():
            return candidate
        raise FileNotFoundError(f"Trimmed structure not found: {candidate}")

    candidate = STRUCTURE_INPUT_DIR / f"{structure_stem}.pdb"
    if candidate.is_file():
        return candidate
    raise FileNotFoundError(f"Input structure not found: {candidate}")


def map_summary_row_to_structure_file(row):
    """
    Returns:
      structure_pdb, local_vert, csv_file_name, pocket_number, structure_stem
    """
    csv_file_name = row["file name"].strip()
    pocket_number = str(row["best_pocket"]).strip()

    structure_stem = parse_csv_structure_name(csv_file_name)
    structure_pdb = map_stem_to_structure_file(structure_stem)

    local_vert = LOCAL_POCKET_DIR / f"{structure_stem}_out_pocket{pocket_number}_local_vert.pqr"

    return structure_pdb, local_vert, csv_file_name, pocket_number, structure_stem


# =========================================================
# MAIN
# =========================================================

def main():
    rows_out = []

    with open(SUMMARY_CSV, newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        rows = list(reader)

    for row in rows:
        csv_file_name = row["file name"].strip()
        pocket_number = str(row["best_pocket"]).strip()

        print(f"\n=== Processing {csv_file_name} | Pocket {pocket_number} ===")

        try:
            structure_pdb, local_vert, csv_file_name, pocket_number, structure_stem = map_summary_row_to_structure_file(row)
        except Exception as e:
            rows_out.append({
                "file name": row.get("file name", "").strip(),
                "best_pocket": str(row.get("best_pocket", row.get("Pocket", ""))).strip(),
                "structure_file": "",
                "structure_source": "",
                "atom_surface_cutoff_A": ATOM_SURFACE_CUTOFF,
                "n_local_spheres": "",
                "n_unique_neighbor_atoms": "",
                "local_hydrophobicity_allC": "",
                "local_aromatic_carbon_fraction": "",
                "local_aliphatic_carbon_fraction": "",
                "local_polar_fraction": "",
                "total_aromatic_C": "",
                "total_aliphatic_C": "",
                "total_O": "",
                "total_N": "",
                "total_S": "",
                "note": str(e),
            })
            continue

        if not local_vert.is_file():
            rows_out.append({
                "file name": csv_file_name,
                "best_pocket": pocket_number,
                "structure_file": str(structure_pdb),
                "structure_source": classify_structure_source(structure_pdb),
                "atom_surface_cutoff_A": ATOM_SURFACE_CUTOFF,
                "n_local_spheres": "",
                "n_unique_neighbor_atoms": "",
                "local_hydrophobicity_allC": "",
                "local_aromatic_carbon_fraction": "",
                "local_aliphatic_carbon_fraction": "",
                "local_polar_fraction": "",
                "total_aromatic_C": "",
                "total_aliphatic_C": "",
                "total_O": "",
                "total_N": "",
                "total_S": "",
                "note": f"local pocket PQR not found: {local_vert}",
            })
            continue

        structure_source = classify_structure_source(structure_pdb)
        print(f"  using structure: {structure_pdb} [{structure_source}]")

        try:
            res = local_pocket_chemistry(
                structure_pdb=structure_pdb,
                local_vert_pqr=local_vert,
                protein_chain=PROTEIN_CHAIN,
                surface_cutoff=ATOM_SURFACE_CUTOFF,
            )

            print(
                f"  hydrophobicity_allC={res['local_hydrophobicity_allC']} | "
                f"aromatic={res['local_aromatic_carbon_fraction']} | "
                f"aliphatic={res['local_aliphatic_carbon_fraction']} | "
                f"polar={res['local_polar_fraction']}"
            )

            rows_out.append({
                "file name": csv_file_name,
                "best_pocket": pocket_number,
                "structure_file": str(structure_pdb),
                "structure_source": structure_source,
                "atom_surface_cutoff_A": ATOM_SURFACE_CUTOFF,
                "n_local_spheres": res["n_local_spheres"],
                "n_unique_neighbor_atoms": res["n_unique_neighbor_atoms"],

                "local_hydrophobicity_allC": round(res["local_hydrophobicity_allC"], 4)
                if res["local_hydrophobicity_allC"] is not None else "",

                "local_aromatic_carbon_fraction": round(res["local_aromatic_carbon_fraction"], 4)
                if res["local_aromatic_carbon_fraction"] is not None else "",

                "local_aliphatic_carbon_fraction": round(res["local_aliphatic_carbon_fraction"], 4)
                if res["local_aliphatic_carbon_fraction"] is not None else "",

                "local_polar_fraction": round(res["local_polar_fraction"], 4)
                if res["local_polar_fraction"] is not None else "",

                "total_aromatic_C": res["total_aromatic_C"],
                "total_aliphatic_C": res["total_aliphatic_C"],
                "total_O": res["total_O"],
                "total_N": res["total_N"],
                "total_S": res["total_S"],
                "note": res["note"],
            })

        except Exception as e:
            rows_out.append({
                "file name": csv_file_name,
                "best_pocket": pocket_number,
                "structure_file": str(structure_pdb),
                "structure_source": structure_source,
                "atom_surface_cutoff_A": ATOM_SURFACE_CUTOFF,
                "n_local_spheres": "",
                "n_unique_neighbor_atoms": "",
                "local_hydrophobicity_allC": "",
                "local_aromatic_carbon_fraction": "",
                "local_aliphatic_carbon_fraction": "",
                "local_polar_fraction": "",
                "total_aromatic_C": "",
                "total_aliphatic_C": "",
                "total_O": "",
                "total_N": "",
                "total_S": "",
                "note": str(e),
            })

    fieldnames = [
        "file name",
        "best_pocket",
        "structure_file",
        "structure_source",
        "atom_surface_cutoff_A",
        "n_local_spheres",
        "n_unique_neighbor_atoms",
        "local_hydrophobicity_allC",
        "local_aromatic_carbon_fraction",
        "local_aliphatic_carbon_fraction",
        "local_polar_fraction",
        "total_aromatic_C",
        "total_aliphatic_C",
        "total_O",
        "total_N",
        "total_S",
        "note",
    ]

    with open(OUTPUT_CSV, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows_out)

    print("\nDone.")
    print(f"Wrote: {OUTPUT_CSV}")


if __name__ == "__main__":
    main()
