#!/usr/bin/env python3

import csv
import os
import re
from pathlib import Path

# =========================================================
# SETTINGS
# =========================================================

PROJECT_ROOT = Path(os.environ.get("UPO_POCKETS_ROOT", Path(__file__).resolve().parents[1]))

LOCAL_VOLUME_CSV = PROJECT_ROOT / "3_postprocess_fpocket_local_volume_summary.csv"
SUBCLADE_CSV = PROJECT_ROOT / "data" / "reference" / "4_UPOs_subclade_clusters.csv"
HYDROPHOBICITY_CSV = PROJECT_ROOT / "3_local_atom_based_hydrophobicity_summary_surface_unique_noweighting.csv"

OUTPUT_CSV = PROJECT_ROOT / "4_pocket_characteristics_local_volume_all_surface_unique_noweighting.csv"


# =========================================================
# HELPERS
# =========================================================

def detect_delimiter(path: Path):
    with open(path, "r", encoding="utf-8-sig", newline="") as f:
        sample = f.read(4096)
    if "\t" in sample and "," not in sample:
        return "\t"
    return ","


def read_csv_clean(path: Path, delimiter=None):
    if delimiter is None:
        delimiter = detect_delimiter(path)

    with open(path, newline="", encoding="utf-8-sig") as f:
        reader = csv.DictReader(f, delimiter=delimiter)

        if reader.fieldnames is None:
            raise ValueError(f"No header found in {path}")

        clean_fieldnames = [str(x).strip() for x in reader.fieldnames]
        rows = []

        for raw_row in reader:
            clean_row = {}
            for old_key, value in raw_row.items():
                new_key = str(old_key).strip()
                clean_row[new_key] = value.strip() if isinstance(value, str) else value
            rows.append(clean_row)

        return clean_fieldnames, rows


def write_csv(path: Path, rows, fieldnames):
    with open(path, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def extract_upo_name(file_name: str) -> str:
    """
    Examples:
      AacUPO_out.pdb               -> AacUPO
      AacUPO_0001_out.pdb         -> AacUPO
      AacUPO_trimmed_out.pdb      -> AacUPO
      AacUPO_trimmed_0001_out.pdb -> AacUPO
      AacUPO_0001.pdb             -> AacUPO
      AacUPO_trimmed_0001.pdb     -> AacUPO
    """
    name = Path(file_name).name.strip()

    if name.endswith(".pdb"):
        name = name[:-4]

    if name.endswith("_out"):
        name = name[:-4]

    name = re.sub(r"_trimmed_\d{4}$", "", name)
    name = re.sub(r"_trimmed$", "", name)
    name = re.sub(r"_\d{4}$", "", name)

    return name


def normalize_pocket(value):
    return str(value).strip()


# =========================================================
# MAIN
# =========================================================

def main():
    local_fields, local_rows = read_csv_clean(LOCAL_VOLUME_CSV, delimiter=",")
    sub_fields, sub_rows = read_csv_clean(SUBCLADE_CSV, delimiter="\t")
    hydro_fields, hydro_rows = read_csv_clean(HYDROPHOBICITY_CSV, delimiter=",")

    # Preserve the order of UPO_name as it appears in 4_UPOs_subclade_clusters.csv
    subclade_order_map = {}
    for i, row in enumerate(sub_rows):
        upo_name = row.get("UPO_name", "").strip()
        if upo_name and upo_name not in subclade_order_map:
            subclade_order_map[upo_name] = i
            

    print("Detected columns:")
    print(f"  local volume:   {local_fields}")
    print(f"  subclade:       {sub_fields}")
    print(f"  hydrophobicity: {hydro_fields}")

    if "file name" not in local_fields:
        raise KeyError(f"'file name' not found in {LOCAL_VOLUME_CSV}")
    if "best_pocket" not in local_fields:
        raise KeyError(f"'best_pocket' not found in {LOCAL_VOLUME_CSV}")
    if "UPO_name" not in sub_fields:
        raise KeyError(
            f"'UPO_name' not found in {SUBCLADE_CSV}. "
            f"Available columns: {sub_fields}"
        )
    if "file name" not in hydro_fields or "best_pocket" not in hydro_fields:
        raise KeyError(
            f"'file name' and/or 'best_pocket' not found in {HYDROPHICITY_CSV}"
        )

    # -----------------------------------------------------
    # Build subclade map: UPO_name -> full row
    # -----------------------------------------------------
    sub_map = {}
    duplicate_sub = set()

    for row in sub_rows:
        upo_name = row.get("UPO_name", "").strip()
        if not upo_name:
            continue
        if upo_name in sub_map:
            duplicate_sub.add(upo_name)
        sub_map[upo_name] = row

    if duplicate_sub:
        print("WARNING: duplicate UPO_name entries in subclade CSV; last one used:")
        for name in sorted(duplicate_sub):
            print(f"  {name}")

    # -----------------------------------------------------
    # Build hydrophobicity map: (file name, best_pocket) -> full row
    # -----------------------------------------------------
    hydro_map = {}
    duplicate_hydro = set()

    for row in hydro_rows:
        key = (
            row.get("file name", "").strip(),
            normalize_pocket(row.get("best_pocket", "")),
        )
        if not key[0] or not key[1]:
            continue
        if key in hydro_map:
            duplicate_hydro.add(key)
        hydro_map[key] = row

    if duplicate_hydro:
        print("WARNING: duplicate hydrophobicity entries; last one used:")
        for file_name, pocket in sorted(duplicate_hydro):
            print(f"  {file_name} | pocket {pocket}")

    # -----------------------------------------------------
    # Merge
    # -----------------------------------------------------
    output_rows = []
    missing_subclade = set()
    missing_hydro = set()

    for row in local_rows:
        out = dict(row)

        file_name = row["file name"].strip()
        best_pocket = normalize_pocket(row["best_pocket"])
        upo_name = extract_upo_name(file_name)

        out["UPO_name"] = upo_name
        out["_subclade_csv_order"] = subclade_order_map.get(upo_name, 10**9)

        # Merge all subclade columns except UPO_name
        sub_info = sub_map.get(upo_name)
        if sub_info is None:
            missing_subclade.add(upo_name)
            for col in sub_fields:
                if col == "UPO_name":
                    continue
                if col not in out:
                    out[col] = ""
        else:
            for col in sub_fields:
                if col == "UPO_name":
                    continue
                out[col] = sub_info.get(col, "")

        # Merge all hydrophobicity columns except keys
        hydro_info = hydro_map.get((file_name, best_pocket))
        if hydro_info is None:
            missing_hydro.add((file_name, best_pocket))
            for col in hydro_fields:
                if col in {"file name", "best_pocket"}:
                    continue
                if col not in out:
                    out[col] = ""
        else:
            for col in hydro_fields:
                if col in {"file name", "best_pocket"}:
                    continue
                out[col] = hydro_info.get(col, "")

        output_rows.append(out)

    output_rows.sort(
        key=lambda r: (
            r.get("_subclade_csv_order", 10**9),
            r.get("UPO_name", ""),
            r.get("file name", "")
        )
    )
    # -----------------------------------------------------
    # Column order
    # -----------------------------------------------------
    fieldnames = list(local_fields)

    if "UPO_name" not in fieldnames:
        fieldnames.append("UPO_name")

    for col in sub_fields:
        if col == "UPO_name":
            continue
        if col not in fieldnames:
            fieldnames.append(col)

    for col in hydro_fields:
        if col in {"file name", "best_pocket"}:
            continue
        if col not in fieldnames:
            fieldnames.append(col)

    write_csv(OUTPUT_CSV, output_rows, fieldnames)

    # -----------------------------------------------------
    # Warnings
    # -----------------------------------------------------
    if missing_subclade:
        print("\nWARNING: no subclade match for:")
        for name in sorted(missing_subclade):
            print(f"  {name}")

    if missing_hydro:
        print("\nWARNING: no hydrophobicity match for:")
        for file_name, pocket in sorted(missing_hydro):
            print(f"  {file_name} | pocket {pocket}")

    print("\nDone.")
    print(f"Output: {OUTPUT_CSV}")
    print(f"Rows written: {len(output_rows)}")


if __name__ == "__main__":
    main()
