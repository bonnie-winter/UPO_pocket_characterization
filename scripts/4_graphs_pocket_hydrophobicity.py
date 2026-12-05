#!/usr/bin/env python3

import re
from pathlib import Path
import os

import pandas as pd
import plotly.graph_objects as go
import plotly.express as px


# =========================================================
# SETTINGS
# =========================================================

PROJECT_ROOT = Path(os.environ.get("UPO_POCKETS_ROOT", Path(__file__).resolve().parents[1]))

CSV_FILE = PROJECT_ROOT / "4_pocket_characteristics_local_volume_all_surface_unique_noweighting.csv"
OUTPUT_DIR = PROJECT_ROOT / "4_graphs_pocket_volume_surface_unique_noweighting"
OUTPUT_HTML = OUTPUT_DIR / "4_local_pocket_hydrophobicity_plot_surface_unique_noweighting.html"
OUTPUT_PNG = OUTPUT_DIR / "4_local_pocket_hydrophobicity_plot_surface_unique_noweighting.png"
OUTPUT_SVG = OUTPUT_DIR / "4_local_pocket_hydrophobicity_plot_surface_unique_noweighting.svg"

FILE_COL = "file name"
VALUE_COL = "local_hydrophobicity_allC"
UPO_NAME_COL = "UPO_name"
SUBCLADE_NR_COL = "subclade_nr"

MARKER_SIZE = 9
LEGEND_MARKER_SIZE = 9

X_OFFSETS = {
    "input": 0.0,
    "rosetta_0001": -0.05,
    "rosetta_0002": 0.00,
    "rosetta_0003": 0.05,
    "rosetta_0004": 0.08,
    "input_0004": 0.08,
    "trimmed": 0.15,
    "trimmed_rosetta_0001": 0.10,
    "trimmed_rosetta_0002": 0.15,
    "trimmed_rosetta_0003": 0.20,
    "trimmed_rosetta_0004": 0.23,
}


# =========================================================
# HELPERS
# =========================================================

def ensure_dir(path: Path):
    path.mkdir(parents=True, exist_ok=True)


def classify_structure(file_name: str):
    """
    Classify structure file names like:
      AacUPO_out.pdb               -> input
      AacUPO_0001_out.pdb         -> rosetta
      AacUPO_trimmed_out.pdb      -> trimmed
      AacUPO_trimmed_0001_out.pdb -> trimmed_rosetta
    """
    name = Path(file_name).name.strip()

    patterns = [
        (r"^(.+)_trimmed_(\d{4})_out\.pdb$", "trimmed_rosetta"),
        (r"^(.+)_trimmed_(\d{4})\.pdb$", "trimmed_rosetta"),
        (r"^(.+)_trimmed_out\.pdb$", "trimmed"),
        (r"^(.+)_trimmed\.pdb$", "trimmed"),
        (r"^(.+)_(\d{4})_out\.pdb$", "rosetta"),
        (r"^(.+)_(\d{4})\.pdb$", "rosetta"),
        (r"^(.+)_out\.pdb$", "input"),
        (r"^(.+)\.pdb$", "input"),
    ]

    for pattern, category in patterns:
        m = re.match(pattern, name)
        if m:
            if category in {"rosetta", "trimmed_rosetta"}:
                return m.group(1), category, m.group(2)
            return m.group(1), category, None

    return None, None, None


def build_offset_key(category: str, model: str | None):
    if category == "input":
        return "input"
    if category == "trimmed":
        return "trimmed"
    if category == "rosetta":
        return f"rosetta_{model}"
    if category == "trimmed_rosetta":
        return f"trimmed_rosetta_{model}"
    return None


def marker_style(category: str):
    if category == "input":
        return "circle", True
    if category == "rosetta":
        return "circle", False
    if category == "trimmed":
        return "triangle-up", True
    if category == "trimmed_rosetta":
        return "triangle-up", False
    return "circle", True


def category_label(category: str):
    if category == "input":
        return "Input"
    if category == "rosetta":
        return "Rosetta"
    if category == "trimmed":
        return "Trimmed"
    if category == "trimmed_rosetta":
        return "Trimmed Rosetta"
    return category


# =========================================================
# MAIN
# =========================================================

def main():
    ensure_dir(OUTPUT_DIR)

    if not CSV_FILE.is_file():
        raise FileNotFoundError(f"CSV file not found: {CSV_FILE}")

    df = pd.read_csv(CSV_FILE)
    df["csv_order"] = range(len(df))

    required_cols = [FILE_COL, VALUE_COL, UPO_NAME_COL, SUBCLADE_NR_COL]
    for col in required_cols:
        if col not in df.columns:
            raise ValueError(f"Missing required column: {col}")

    df = df[[FILE_COL, VALUE_COL, UPO_NAME_COL, SUBCLADE_NR_COL,"csv_order"]].copy()
    df[VALUE_COL] = pd.to_numeric(df[VALUE_COL], errors="coerce")
    df[SUBCLADE_NR_COL] = pd.to_numeric(df[SUBCLADE_NR_COL], errors="coerce")
    df = df.dropna(subset=[VALUE_COL])

    parsed_rows = []
    for _, row in df.iterrows():
        file_name = str(row[FILE_COL]).strip()
        value = float(row[VALUE_COL])

        upo_name_from_file, category, model = classify_structure(file_name)
        if upo_name_from_file is None:
            print(f"Skipping unrecognized filename pattern: {file_name}")
            continue

        upo_name = str(row[UPO_NAME_COL]).strip() if pd.notna(row[UPO_NAME_COL]) else upo_name_from_file
        subclade_nr = row[SUBCLADE_NR_COL]

        offset_key = build_offset_key(category, model)
        if offset_key not in X_OFFSETS:
            print(f"Skipping unsupported category/model combination: {file_name}")
            continue

        parsed_rows.append({
            "file_name": file_name,
            "upo_name": upo_name,
            "subclade_nr": subclade_nr,
            "csv_order": row["csv_order"],
            "category": category,
            "model": model if model is not None else "",
            "offset_key": offset_key,
            "local_volume_A3": value,
        })

    if not parsed_rows:
        raise ValueError("No usable rows found after parsing.")

    plot_df = pd.DataFrame(parsed_rows)

    # order x-axis by subclade_nr, then original CSV order
    upo_order_df = (
        plot_df.groupby("upo_name", as_index=False)
        .agg({
            "subclade_nr": "min",
            "csv_order": "min"
        })
        .sort_values(["subclade_nr", "csv_order"], ascending=[True, True])
    )
    upo_names = upo_order_df["upo_name"].tolist()
    x_base_map = {name: i for i, name in enumerate(upo_names)}

    plot_df["x_numeric"] = [
        x_base_map[row["upo_name"]] + X_OFFSETS[row["offset_key"]]
        for _, row in plot_df.iterrows()
    ]

    palette = px.colors.qualitative.Vivid
    color_map = {name: palette[i % len(palette)] for i, name in enumerate(upo_names)}

    fig = go.Figure()

    for _, row in plot_df.iterrows():
        symbol, filled = marker_style(row["category"])
        color = color_map[row["upo_name"]]
        legend_label = category_label(row["category"])

        fig.add_trace(go.Scatter(
            x=[row["x_numeric"]],
            y=[row["local_volume_A3"]],
            mode="markers",
            marker=dict(
                symbol=symbol,
                size=MARKER_SIZE,
                color=color if filled else "white",
                line=dict(color=color, width=1.8),
            ),
            name=legend_label,
            legendgroup=row["category"],
            showlegend=False,
            customdata=[[
                row["upo_name"],
                row["subclade_nr"],
                row["file_name"],
                row["category"],
                row["model"],
            ]],
            hovertemplate=(
                "UPO: %{customdata[0]}<br>"
                "Subclade nr: %{customdata[1]}<br>"
                "File: %{customdata[2]}<br>"
                "Category: %{customdata[3]}<br>"
                "Model: %{customdata[4]}<br>"
                "Local volume (Å³): %{y:.3f}<extra></extra>"
            ),
        ))

    # interactive legend entries by structure type
    legend_items = [
        ("input", "Input", "circle", True),
        ("rosetta", "Rosetta", "circle", False),
        ("trimmed", "Trimmed", "triangle-up", True),
        ("trimmed_rosetta", "Trimmed Rosetta", "triangle-up", False),
    ]

    for category, label, symbol, filled in legend_items:
        fig.add_trace(go.Scatter(
            x=[None],
            y=[None],
            mode="markers",
            marker=dict(
                symbol=symbol,
                size=LEGEND_MARKER_SIZE,
                color="black" if filled else "white",
                line=dict(color="black", width=1.8),
            ),
            name=label,
            legendgroup=category,
            showlegend=True,
            hoverinfo="skip",
        ))

    fig.update_layout(
#        title="Local pocket volume by UPO and structure type",
        font=dict(
            family="Arial",
            size=13
        ),
        xaxis=dict(
            title=dict(
                text="UPO",
                font=dict(
                    family="Arial",
                    size=17
                )
            ),            
#            title="UPO",
            tickmode="array",
            tickvals=[x_base_map[name] for name in upo_names],
            ticktext=upo_names,
            range=[-1, len(upo_names) - 1 + 1]
        ),
        yaxis=dict(
#            title="Local volume (Å³)"
            title=dict(
                text="Pooled local hydrophobicity",
                font=dict(
                    family="Arial",
                    size=17
                )
            )        
        ),
        template="simple_white",
        width=1370,
        height=840,
        legend=dict(
            title=dict(
                text="Structure type",
                font=dict(
                    family="Arial",
                    size=17
                )
            ),        
            groupclick="togglegroup",
            font=dict(
                    family="Arial",
                    size=13
            )
        )
    )

    fig.update_xaxes(showline=True, linewidth=1, linecolor="black")
    fig.update_yaxes(showline=True, linewidth=1, linecolor="black", gridcolor="lightgrey")

    fig.write_html(str(OUTPUT_HTML), include_plotlyjs="cdn")
    fig.write_image(str(OUTPUT_PNG), width=1370, height=840, scale=3)
    fig.write_image(str(OUTPUT_SVG))

    print("Done.")
    print(f"Input CSV: {CSV_FILE}")
    print(f"Output directory: {OUTPUT_DIR}")
    print(f"HTML plot: {OUTPUT_HTML}")
    print(f"PNG plot: {OUTPUT_PNG}")
    print(f"SVG plot: {OUTPUT_SVG}")


if __name__ == "__main__":
    main()
