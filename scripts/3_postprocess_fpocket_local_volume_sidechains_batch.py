#!/usr/bin/env python3

import csv
import os
import math
from pathlib import Path

# =========================================================
# SETTINGS
# =========================================================

PROJECT_ROOT = Path(os.environ.get("UPO_POCKETS_ROOT", Path(__file__).resolve().parents[1]))

CSV_FILE = PROJECT_ROOT / "1_extract_closest_heme_pocket_summary.csv"
STRUCTURE_DIR = PROJECT_ROOT / "1_trimmed_pdbs"
FPOCKET_DIR = PROJECT_ROOT / "1_fpocket"
REFERENCE_PDB = PROJECT_ROOT / "input_pdbs/AboUPO.pdb"
REFERENCE_POCKET = PROJECT_ROOT / "1_fpocket/AboUPO_out/pockets/pocket1_vert.pqr"

OUTPUT_DIR = PROJECT_ROOT / "3_postprocess_fpocket_local_volume"
PML_LINUX_DIR = PROJECT_ROOT / "3_postprocess_fpocket_local_pockets_pml_linux"
PML_WINDOWS_DIR = PROJECT_ROOT / "3_postprocess_fpocket_local_pockets_pml_windows"
PNG_DIR = PROJECT_ROOT / "3_postprocess_fpocket_local_pocket_png"

OUTPUT_CSV = PROJECT_ROOT / "3_postprocess_fpocket_local_volume_summary.csv"

WINDOWS_WSL_ROOT = os.environ.get("UPO_POCKETS_WSL_ROOT", "//wsl.localhost/Ubuntu")

FE_CENTER_CUTOFF = 13.5
VOXEL_SPACING = 0.5

HEME_RESN_SET = {"HEM", "HEC", "HEME", "HEMO"}
FE_ATOM_NAMES = {"FE"}
BACKBONE_ATOMS = {"N", "CA", "C", "O"}

AA3 = {
    "ALA", "VAL", "ILE", "LEU", "MET", "PHE", "TYR", "TRP", "GLY", "PRO",
    "CYS", "SER", "THR", "ASN", "GLN", "ARG", "HIS", "LYS", "ASP", "GLU"
}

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

# =========================================================
# HELPERS
# =========================================================

def ensure_dir(path: Path):
    path.mkdir(parents=True, exist_ok=True)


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
            "element": line[76:78].strip() if len(line) >= 78 else ""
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
            "line": line.rstrip("\n"),
            "coord": (x, y, z),
            "charge": charge,
            "radius": radius,
        }
    except ValueError:
        return None


def find_heme_fe_in_pdb(pdb_path: Path, preferred_chain="B"):
    atoms = []
    with open(pdb_path, "r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            parsed = parse_pdb_atom_line(line)
            if parsed is not None:
                atoms.append(parsed)

    candidates = [
        a for a in atoms
        if a["chain"] == preferred_chain
        and a["resn"] in HEME_RESN_SET
        and a["atom_name"].upper() in FE_ATOM_NAMES
    ]
    if len(candidates) == 1:
        return candidates[0]

    candidates = [
        a for a in atoms
        if a["resn"] in HEME_RESN_SET
        and a["atom_name"].upper() in FE_ATOM_NAMES
    ]
    if len(candidates) == 1:
        return candidates[0]

    candidates = [
        a for a in atoms
        if a["element"].upper() == "FE" or a["atom_name"].upper() in FE_ATOM_NAMES
    ]
    if len(candidates) == 1:
        return candidates[0]

    return None


def read_vert_pqr(path: Path):
    spheres = []
    with open(path, "r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            parsed = parse_vert_pqr_line(line)
            if parsed is not None:
                spheres.append(parsed)
    return spheres


def trim_spheres_by_fe(spheres, fe_coord, cutoff):
    kept = []
    for s in spheres:
        d = dist(s["coord"], fe_coord)
        if d <= cutoff:
            s2 = dict(s)
            s2["fe_center_dist"] = d
            kept.append(s2)
    return kept


def voxel_union_volume(spheres, spacing=0.5):
    if not spheres:
        return 0.0, 0

    occupied = set()

    for s in spheres:
        cx, cy, cz = s["coord"]
        r = s["radius"]
        r2 = r * r

        ix_min = math.floor((cx - r) / spacing)
        ix_max = math.ceil((cx + r) / spacing)
        iy_min = math.floor((cy - r) / spacing)
        iy_max = math.ceil((cy + r) / spacing)
        iz_min = math.floor((cz - r) / spacing)
        iz_max = math.ceil((cz + r) / spacing)

        for ix in range(ix_min, ix_max + 1):
            x = ix * spacing
            dx2 = (x - cx) ** 2
            if dx2 > r2:
                continue
            for iy in range(iy_min, iy_max + 1):
                y = iy * spacing
                dxy2 = dx2 + (y - cy) ** 2
                if dxy2 > r2:
                    continue
                for iz in range(iz_min, iz_max + 1):
                    z = iz * spacing
                    dxyz2 = dxy2 + (z - cz) ** 2
                    if dxyz2 <= r2:
                        occupied.add((ix, iy, iz))

    volume = len(occupied) * (spacing ** 3)
    return volume, len(occupied)


def write_filtered_vert_pqr(path: Path, spheres):
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        for s in spheres:
            f.write(s["line"] + "\n")


def linux_to_windows_wsl_path(path: Path) -> str:
    project_rel = PROJECT_ROOT.resolve().relative_to(Path("/"))
    rel = path.resolve().relative_to(PROJECT_ROOT.resolve())
    components = [WINDOWS_WSL_ROOT.rstrip("/"), *project_rel.parts, *rel.parts]
    return "/".join(components)


def map_csv_file_to_structure_and_fpocket(csv_file_name: str):
    base = csv_file_name
    if base.endswith(".pdb"):
        base = base[:-4]

    if not base.endswith("_out"):
        raise ValueError(f"Expected file name ending with '_out.pdb': {csv_file_name}")

    structure_stem = base[:-4]
    structure_pdb = STRUCTURE_DIR / f"{structure_stem}.pdb"
    pockets_dir = FPOCKET_DIR / base / "pockets"

    return structure_pdb, pockets_dir, base


def choose_named_pocket(pockets_dir: Path, pocket_number: str):
    pocket_num = str(pocket_number).strip()
    atm = pockets_dir / f"pocket{pocket_num}_atm.pdb"
    vert = pockets_dir / f"pocket{pocket_num}_vert.pqr"
    if atm.is_file() and vert.is_file():
        return atm, vert
    return None, None


def parse_csv_pocket_residues(pocket_residue_string: str):
    """
    Example:
    'Ile 85 Leu 89 Tyr 92'
    -> [('ILE','85'), ('LEU','89'), ('TYR','92')]
    """
    if not pocket_residue_string:
        return []

    tokens = pocket_residue_string.split()
    residues = []

    for i in range(0, len(tokens) - 1, 2):
        resn_raw = tokens[i]
        resi = tokens[i + 1]
        if resn_raw in AA3_MIXED:
            residues.append((AA3_MIXED[resn_raw], str(resi)))
    return residues


def build_csv_residue_selection(csv_residues, protein_chain="A"):
    """
    Build PyMOL selection from CSV residues only.
    """
    terms = []
    for resn, resi in csv_residues:
        if protein_chain:
            terms.append(f"(chain {protein_chain} and resn {resn} and resi {resi})")
        else:
            terms.append(f"(resn {resn} and resi {resi})")

    if not terms:
        return "none"
    return " or ".join(terms)


def write_pml(
    path: Path,
    structure_pdb: Path,
    raw_vert: Path,
    local_vert: Path,
    fe_info,
    png_path: Path,
    csv_residue_selection: str,
    local5_residue_selection: str,
    mode: str = "linux",
):
    if mode == "linux":
        reference_pdb_str = str(REFERENCE_PDB.resolve())
        reference_pocket_str = str(REFERENCE_POCKET.resolve())
        structure_pdb_str = str(structure_pdb.resolve())
        raw_vert_str = str(raw_vert.resolve())
        local_vert_str = str(local_vert.resolve())
        png_path_str = str(png_path.resolve())
    elif mode == "windows":
        reference_pdb_str = linux_to_windows_wsl_path(REFERENCE_PDB)
        reference_pocket_str = linux_to_windows_wsl_path(REFERENCE_POCKET)
        structure_pdb_str = linux_to_windows_wsl_path(structure_pdb)
        raw_vert_str = linux_to_windows_wsl_path(raw_vert)
        local_vert_str = linux_to_windows_wsl_path(local_vert)
        png_path_str = linux_to_windows_wsl_path(png_path)
    else:
        raise ValueError(f"Unknown mode: {mode}")

    with open(path, "w", encoding="utf-8", newline="\n") as f:
        f.write("reinitialize\n")
        
        #performance settings
        f.write("set antialias_shader, 2\n")
        f.write("set line_smooth, on\n")
        f.write("set depth_cue, on\n")
        f.write("set specular, 1.0\n")
        f.write("set surface_quality, 1\n")
        f.write("set cartoon_sampling, 14\n")
        f.write("set ribbon_sampling, 10\n")
        f.write("set transparency_mode, 2\n")

        f.write("set use_shaders, on\n")
        f.write("set cartoon_use_shader, on\n")
        f.write("set cgo_use_shader, on\n")
        f.write("set dash_use_shader, on\n")
        f.write("set dot_use_shader, on\n")
        f.write("set line_use_shader, on\n")
        f.write("set mesh_use_shader, on\n")
        f.write("set nb_spheres_use_shader, 1\n")
        f.write("set nonbonded_use_shader, on\n")
        f.write("set ribbon_use_shader, on\n")
        f.write("set sphere_use_shader, on\n")
        f.write("set stick_use_shader, on\n")
        f.write("set surface_use_shader, on\n")

        f.write("set render_as_cylinders, on\n")
        f.write("set alignment_as_cylinders, on\n")
        f.write("set cartoon_nucleic_acid_as_cylinders, 1\n")
        f.write("set dash_as_cylinders, on\n")
        f.write("set line_as_cylinders, on\n")
        f.write("set mesh_as_cylinders, on\n")
        f.write("set nonbonded_as_cylinders, on\n")
        f.write("set ribbon_as_cylinders, on\n")
        f.write("set stick_as_cylinders, on\n")

        f.write("set dot_as_spheres, on\n")
        f.write("set stick_ball, off\n")
        f.write("set sphere_mode, 9\n")
        f.write("set nb_spheres_quality, 3\n")
        
        #load structures
        f.write(f'load "{reference_pdb_str}", ref\n')
        f.write("select ref_heme, ref and resn HEM+HEC+HEME+HEMO\n")
        f.write("orient ref_heme\n")
        f.write(f'load "{reference_pocket_str}", ref_pocket\n')
        f.write(f'load "{structure_pdb_str}", protein\n')
        f.write(f'load "{local_vert_str}", local_pocket\n')
        f.write(f'load "{raw_vert_str}", raw_pocket\n')
        f.write("super protein and chain A and name CA, ref and chain A and name CA\n")
        f.write("matrix_copy protein, local_pocket\n")
        f.write("matrix_copy protein, raw_pocket\n")

        f.write(f"select csv_pocket_residues, protein and ({csv_residue_selection})\n")
        f.write(f"select local5_residues, protein and ({local5_residue_selection})\n")

        f.write("hide everything\n")
        f.write("bond (chain B and resn HEM and name NA), (chain B and resn HEM and name FE)\n")
        f.write("bond (chain B and resn HEM and name NB), (chain B and resn HEM and name FE)\n")
        f.write("bond (chain B and resn HEM and name NC), (chain B and resn HEM and name FE)\n")
        f.write("bond (chain B and resn HEM and name ND), (chain B and resn HEM and name FE)\n")


        f.write("show cartoon, protein\n")
        f.write("color grey80, protein\n")
        f.write("set cartoon_transparency, 0.35\n")


        f.write("show sticks, protein and resn HEM+HEC+HEME+HEMO\n")
        f.write("color palecyan, protein and resn HEM and elem C\n")
        f.write("color blue, protein and resn HEM and elem N\n")
        f.write("color red, protein and resn HEM and elem O\n")        
        f.write("color yellow, protein and resn HEM and elem S\n")   
        f.write("color tv_orange, protein and resn HEM and elem Fe\n")                

        f.write("show sticks, csv_pocket_residues\n")
        f.write("color grey80, csv_pocket_residues\n")
        f.write("color blue, csv_pocket_residues and elem N\n")
        f.write("color red, csv_pocket_residues and elem O\n")        
        f.write("color yellow, csv_pocket_residues and elem S\n")   
        f.write("set stick_radius, 0.18\n")
        
        # residues within 5 Å of local pocket as sticks
        f.write("show sticks, local5_residues\n")
        f.write("color violetpurple, (local5_residues and elem C)\n")
        f.write("set stick_radius, 0.18\n")
        f.write("color red, (local5_residues and elem O)\n")
        f.write("color blue, (local5_residues and elem N)\n")
        f.write("color yellow, (local5_residues and elem S)\n")

#        f.write("show surface, local_pocket\n")
#        f.write("set transparency, 0.15, local_pocket\n") 
        f.write("show spheres, local_pocket\n")
        f.write("set sphere_transparency, 0.25, local_pocket\n") 
        f.write("show surface, raw_pocket\n")
        f.write("set transparency, 0.40, raw_pocket\n")   

 
#        f.write("show spheres, local_pocket\n")
#        f.write("show spheres, raw_pocket\n")
#        f.write("set sphere_transparency, 0.25, local_pocket\n")
#        f.write("set sphere_transparency, 0.75, raw_pocket\n")
        f.write("color skyblue, local_pocket\n")
        f.write("color grey70, raw_pocket\n")
        f.write("set valence,0\n")

        f.write(
            f'select heme_fe, protein and chain {fe_info["chain"]} and '
            f'resn {fe_info["resn"]} and resi {fe_info["resi"]} and '
            f'name {fe_info["atom_name"]}\n'
        )
        f.write("show spheres, heme_fe\n")
#        f.write("color chocolate, heme_fe\n")
        f.write("set sphere_scale, 0.35, heme_fe\n")

        f.write("bg_color white\n")
        f.write("hide everything,hydro\n")
        f.write("set ray_opaque_background, off\n")
#        f.write("orient local_pocket\n")
        f.write("orient ref_heme\n")
        f.write("zoom ref_heme,5\n")
        f.write("turn x,180\n")
#        f.write("turn z,180\n")
#        f.write("turn z,55\n")
        f.write(f"png {png_path_str}, width=1200, height=1200, dpi=300, ray=1\n")

#        f.write("turn z,180\n")
        f.write("turn x,-90\n")  
#        f.write("turn z,-90\n")    
        f.write("turn x,10\n") 
#        f.write("turn y,-90\n")
        f.write("turn y,15\n")
#        f.write("turn y,-160\n")
        f.write("zoom ref_pocket,3\n")
        

        f.write(f"png {png_path_str}, width=1200, height=1200, dpi=300, ray=1\n")


def parse_structure_residues(pdb_path: Path, protein_chain="A", sidechain_only=False):
    """
    Read protein residues from the structure PDB.
    Returns:
      residues[(chain, resi, resn)] = [atom_dict, ...]
    """
    residues = {}

    with open(pdb_path, "r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            parsed = parse_pdb_atom_line(line)
            if parsed is None:
                continue

            if parsed["resn"] not in AA3:
                continue

            if protein_chain and parsed["chain"] != protein_chain:
                continue

            if sidechain_only:
                atom_name = parsed["atom_name"].upper()
                if atom_name in BACKBONE_ATOMS:
                    continue
                # optional: ignore glycine completely for side-chain analysis
                if parsed["resn"] == "GLY":
                    continue

            key = (parsed["chain"], parsed["resi"], parsed["resn"])
            residues.setdefault(key, []).append(parsed)

    return residues

def count_atoms_within_distance_of_spheres(atom_dicts, spheres, cutoff):
    count = 0
    for atom in atom_dicts:
        atom_coord = atom["coord"]
        for s in spheres:
            d_center = dist(atom_coord, s["coord"])
            d_surface = max(0.0, d_center - s["radius"])
            if d_surface <= cutoff:
                count += 1
                break
    return count


def min_distance_residue_to_spheres(atom_coords, spheres):
    """
    Minimum distance from any residue atom to any local pocket sphere surface.
    Distance is measured to sphere surface:
      max(0, distance(atom, center) - radius)
    """
    min_d = None

    for atom_coord in atom_coords:
        for s in spheres:
            d_center = dist(atom_coord, s["coord"])
            d_surface = max(0.0, d_center - s["radius"])
            if min_d is None or d_surface < min_d:
                min_d = d_surface

    return min_d


def residues_within_distance_of_local_pocket(
    pdb_path: Path,
    local_spheres,
    cutoff=2.0,
    protein_chain="A",
    sidechain_only=True,
    min_contact_atoms=2
):
    residue_atoms = parse_structure_residues(
        pdb_path,
        protein_chain=protein_chain,
        sidechain_only=sidechain_only
    )

    kept = []
    for key, atom_dicts in residue_atoms.items():
        n_contacts = count_atoms_within_distance_of_spheres(atom_dicts, local_spheres, cutoff)
        if n_contacts >= min_contact_atoms:
            kept.append(key)

    kept.sort(key=lambda x: (x[0], int(x[1]) if str(x[1]).isdigit() else x[1], x[2]))
    return kept


def build_residue_selection_from_triplets(residue_triplets):
    """
    residue_triplets: [(chain, resi, resn), ...]
    Returns PyMOL selection string.
    """
    if not residue_triplets:
        return "none"

    terms = []
    for chain, resi, resn in residue_triplets:
        terms.append(f"(chain {chain} and resn {resn} and resi {resi})")
    return " or ".join(terms)


def format_residue_triplets_for_csv(residue_triplets):
    """
    [(A, 85, ILE), (A, 89, LEU)] -> 'Ile 85 Leu 89'
    """
    aa_pretty = {
        "ALA": "Ala", "VAL": "Val", "ILE": "Ile", "LEU": "Leu", "MET": "Met",
        "PHE": "Phe", "TYR": "Tyr", "TRP": "Trp", "GLY": "Gly", "PRO": "Pro",
        "CYS": "Cys", "SER": "Ser", "THR": "Thr", "ASN": "Asn", "GLN": "Gln",
        "ARG": "Arg", "HIS": "His", "LYS": "Lys", "ASP": "Asp", "GLU": "Glu",
    }

    parts = []
    for _chain, resi, resn in residue_triplets:
        parts.append(aa_pretty.get(resn, resn.title()))
        parts.append(str(resi))
    return " ".join(parts)
    
def row_is_incomplete(row):
    return (
        not row.get("n_spheres_total") or
        not row.get("n_spheres_kept") or
        not row.get("local_volume_A3") or
        not row.get("linux_pml") or
        not row.get("windows_pml") or
        not row.get("png_file")
    )

# =========================================================
# MAIN
# =========================================================

def main():
    ensure_dir(OUTPUT_DIR)
    ensure_dir(PML_LINUX_DIR)
    ensure_dir(PML_WINDOWS_DIR)
    ensure_dir(PNG_DIR)

    existing_rows = {}

    # Load existing output CSV so incomplete rows can be filled on rerun
    if OUTPUT_CSV.exists():
        with open(OUTPUT_CSV, newline="", encoding="utf-8") as f:
            reader = csv.DictReader(f)
            for row in reader:
                key = (row["file name"], row["best_pocket"])
                existing_rows[key] = row

    # Read input CSV
    with open(CSV_FILE, newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        rows = list(reader)

    for row in rows:
        csv_file_name = row["file name"].strip()
        pocket_number = row["Pocket"].strip()
        csv_pocket_residue_string = row.get("Pocket residues", "").strip()

        key = (csv_file_name, pocket_number)

        print(f"\n=== Processing {csv_file_name} | Pocket {pocket_number} ===")

        def make_error_row(note):
            return {
                "file name": csv_file_name,
                "best_pocket": pocket_number,
                "n_spheres_total": "",
                "n_spheres_kept": "",
                "fe_center_cutoff_A": FE_CENTER_CUTOFF,
                "voxel_spacing_A": VOXEL_SPACING,
                "local_volume_A3": "",
                "residues_within_5A_of_local_pocket": "",
                "linux_pml": "",
                "windows_pml": "",
                "png_file": "",
                "note": note,
            }

        def store_error_row(note):
            error_row = make_error_row(note)
            if key not in existing_rows:
                existing_rows[key] = error_row
            elif row_is_incomplete(existing_rows[key]):
                existing_rows[key] = error_row

        def store_success_row(new_row):
            if key in existing_rows:
                if row_is_incomplete(existing_rows[key]):
                    existing_rows[key] = new_row
            else:
                existing_rows[key] = new_row

        try:
            structure_pdb, pockets_dir, fpocket_base = map_csv_file_to_structure_and_fpocket(csv_file_name)
        except ValueError as e:
            note = str(e)
            print(f"  ERROR: {note}")
            store_error_row(note)
            continue

        if not structure_pdb.is_file():
            note = f"structure PDB not found: {structure_pdb}"
            print(f"  {note}")
            store_error_row(note)
            continue

        if not pockets_dir.is_dir():
            note = f"fpocket pockets dir not found: {pockets_dir}"
            print(f"  {note}")
            store_error_row(note)
            continue

        atm_path, vert_path = choose_named_pocket(pockets_dir, pocket_number)
        if atm_path is None or vert_path is None:
            note = f"pocket files not found for pocket {pocket_number}"
            print(f"  {note}")
            store_error_row(note)
            continue

        fe_info = find_heme_fe_in_pdb(structure_pdb, preferred_chain="B")
        if fe_info is None:
            note = "heme Fe not found uniquely"
            print(f"  {note}")
            store_error_row(note)
            continue

        all_spheres = read_vert_pqr(vert_path)
        kept_spheres = trim_spheres_by_fe(all_spheres, fe_info["coord"], FE_CENTER_CUTOFF)
        local_volume, _ = voxel_union_volume(kept_spheres, VOXEL_SPACING)

        csv_residues = parse_csv_pocket_residues(csv_pocket_residue_string)
        csv_residue_selection = build_csv_residue_selection(csv_residues, protein_chain="A")

        local5_residues = residues_within_distance_of_local_pocket(
            pdb_path=structure_pdb,
            local_spheres=kept_spheres,
            cutoff=2.0,
            protein_chain="A"
        )
        local5_residue_selection = build_residue_selection_from_triplets(local5_residues)
        local5_residues_csv = format_residue_triplets_for_csv(local5_residues)

        out_vert = OUTPUT_DIR / f"{fpocket_base}_pocket{pocket_number}_local_vert.pqr"
        out_pml_linux = PML_LINUX_DIR / f"{fpocket_base}_pocket{pocket_number}_display_linux.pml"
        out_pml_windows = PML_WINDOWS_DIR / f"{fpocket_base}_pocket{pocket_number}_display_windows.pml"
        out_png = PNG_DIR / f"{fpocket_base}_pocket{pocket_number}.png"

        write_filtered_vert_pqr(out_vert, kept_spheres)

        write_pml(
            path=out_pml_linux,
            structure_pdb=structure_pdb,
            raw_vert=vert_path,
            local_vert=out_vert,
            fe_info=fe_info,
            png_path=out_png,
            csv_residue_selection=csv_residue_selection,
            local5_residue_selection=local5_residue_selection,
            mode="linux",
        )

        write_pml(
            path=out_pml_windows,
            structure_pdb=structure_pdb,
            raw_vert=vert_path,
            local_vert=out_vert,
            fe_info=fe_info,
            png_path=out_png,
            csv_residue_selection=csv_residue_selection,
            local5_residue_selection=local5_residue_selection,
            mode="windows",
        )

        print(
            f"  structure={structure_pdb.name} | pocket={pocket_number} | "
            f"total spheres={len(all_spheres)} | kept={len(kept_spheres)} | "
            f"local volume={local_volume:.3f} A^3"
        )

        success_row = {
            "file name": csv_file_name,
            "best_pocket": pocket_number,
            "n_spheres_total": len(all_spheres),
            "n_spheres_kept": len(kept_spheres),
            "fe_center_cutoff_A": FE_CENTER_CUTOFF,
            "voxel_spacing_A": VOXEL_SPACING,
            "local_volume_A3": round(local_volume, 3),
            "residues_within_5A_of_local_pocket": local5_residues_csv,
            "linux_pml": str(out_pml_linux),
            "windows_pml": str(out_pml_windows),
            "png_file": str(out_png),
            "note": "",
        }

        store_success_row(success_row)

    fieldnames = [
        "file name",
        "best_pocket",
        "n_spheres_total",
        "n_spheres_kept",
        "fe_center_cutoff_A",
        "voxel_spacing_A",
        "local_volume_A3",
        "residues_within_5A_of_local_pocket",
        "linux_pml",
        "windows_pml",
        "png_file",
        "note",
    ]

    with open(OUTPUT_CSV, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(existing_rows.values())

    print("\nDone.")
    print(f"Summary: {OUTPUT_CSV}")
    print(f"Local pocket PQRs: {OUTPUT_DIR}")
    print(f"Linux PMLs: {PML_LINUX_DIR}")
    print(f"Windows PMLs: {PML_WINDOWS_DIR}")
    print(f"PNG targets: {PNG_DIR}")


if __name__ == "__main__":
    main()
