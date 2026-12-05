#!/usr/bin/env python3

from pathlib import Path
import os

import pandas as pd
import plotly.graph_objects as go
import plotly.express as px


# =========================================================
# SETTINGS
# =========================================================

PROJECT_ROOT = Path(os.environ.get("UPO_POCKETS_ROOT", Path(__file__).resolve().parents[1]))

CSV_FILE = PROJECT_ROOT / "4_pocket_characteristics_local_volume_highest_surface_unique_noweighting.csv"
OUTPUT_DIR = PROJECT_ROOT / "4_graphs_pocket_volume_surface_unique_noweighting"
OUTPUT_HTML = OUTPUT_DIR / "4_barchart_hydrophobicity_aromaticity_surface_unique_noweighting.html"
OUTPUT_PNG = OUTPUT_DIR / "4_barchart_hydrophobicity_aromaticity_surface_unique_noweighting.png"
OUTPUT_SVG = OUTPUT_DIR / "4_barchart_hydrophobicity_aromaticity_surface_unique_noweighting.svg"

UPO_NAME_COL = "UPO_name"
SUBCLADE_NR_COL = "subclade_nr"
Y_COL = "local_hydrophobicity_allC"
COLOR_COL = "local_aromatic_carbon_fraction"
FILE_COL = "file name"

BAR_LINE_WIDTH = 0.0


# =========================================================
# HELPERS
# =========================================================

def ensure_dir(path: Path):
    path.mkdir(parents=True, exist_ok=True)


# =========================================================
# MAIN
# =========================================================

def main():
    ensure_dir(OUTPUT_DIR)

    if not CSV_FILE.is_file():
        raise FileNotFoundError(f"CSV file not found: {CSV_FILE}")

    df = pd.read_csv(CSV_FILE)
    df["csv_order"] = range(len(df))

    required_cols = [UPO_NAME_COL, SUBCLADE_NR_COL, Y_COL, COLOR_COL]
    for col in required_cols:
        if col not in df.columns:
            raise ValueError(f"Missing required column: {col}")

    keep_cols = [UPO_NAME_COL, SUBCLADE_NR_COL, Y_COL, COLOR_COL,"csv_order"]
    if FILE_COL in df.columns:
        keep_cols.append(FILE_COL)

    df = df[keep_cols].copy()
    df[Y_COL] = pd.to_numeric(df[Y_COL], errors="coerce")
    df[COLOR_COL] = pd.to_numeric(df[COLOR_COL], errors="coerce")
    df[SUBCLADE_NR_COL] = pd.to_numeric(df[SUBCLADE_NR_COL], errors="coerce")

    df = df.dropna(subset=[UPO_NAME_COL, Y_COL, COLOR_COL])

    if df.empty:
        raise ValueError("No usable rows found after filtering numeric values.")

    # One construct per UPO is expected, but this keeps the first if duplicates occur
    df = (
        df.sort_values([SUBCLADE_NR_COL, "csv_order"], ascending=[True, True])
          .drop_duplicates(subset=[UPO_NAME_COL], keep="first")
          .reset_index(drop=True)
    )

    upo_names = df[UPO_NAME_COL].tolist()

    dense_scale = px.colors.sequential.dense

    hover_cols = [UPO_NAME_COL, SUBCLADE_NR_COL, Y_COL, COLOR_COL]
    if FILE_COL in df.columns:
        hover_cols.append(FILE_COL)

    customdata = df[[c for c in hover_cols if c in df.columns]].values

    hovertemplate = (
        "UPO: %{customdata[0]}<br>"
        "Subclade nr: %{customdata[1]}<br>"
        "Pocket hydrophobicity: %{customdata[2]:.3f}<br>"
        "Pocket aromaticity: %{customdata[3]:.3f}"
    )
    if FILE_COL in df.columns:
        hovertemplate += "<br>File: %{customdata[4]}"
    hovertemplate += "<extra></extra>"

    fig = go.Figure()

    fig.add_trace(go.Bar(
        x=df[UPO_NAME_COL],
        y=df[Y_COL],
        customdata=customdata,
        hovertemplate=hovertemplate,
        marker=dict(
            color=df[COLOR_COL],
            colorscale=dense_scale,
            colorbar=dict(
                x=1.007,
#                title=dict(
#                    text="Pooled local aromatic<br>carbon fraction",
#                    font=dict(
#                        family="Arial",
#                        size=13
#                    )
#                ),
                tickfont=dict(
                    family="Arial",
                    size=13
                ),
                thickness=14
            ),
            line=dict(
#                color="black",
                width=BAR_LINE_WIDTH
            )
        ),
        showlegend=False
    ))

    fig.update_layout(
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
            categoryorder="array",
            categoryarray=upo_names,
            tickmode="array",
            tickvals=upo_names,
            ticktext=upo_names,
            tickangle=90,
            automargin=True,
            range=[-0.5, len(upo_names) - 0.5]
        ),
        yaxis=dict(
            range=[0.5, df[Y_COL].max() * 1.05],
            title=dict(
                text="Pocket hydrophobicity",
                font=dict(
                    family="Arial",
                    size=17
                )
            )
        ),
        template="simple_white",
        width=1370,
        height=700,
        bargap=0.15
    )
    
    fig.add_annotation(
        text="Pocket aromaticity",
        x=1.070,              # adjust horizontal position
        y=0.5,               # center vertically
        xref="paper",
        yref="paper",
        showarrow=False,
        textangle=90,
        font=dict(
            family="Arial",
            size=17
        ),
        align="center"
    )

    fig.update_xaxes(
        showline=True,
        linewidth=1,
        linecolor="black",
        tickfont=dict(
            family="Arial",
            size=13
        )
    )
    fig.update_yaxes(
        showline=True,
        linewidth=1,
        linecolor="black",
        gridcolor="lightgrey",
        tickfont=dict(
            family="Arial",
            size=13
        )
    )

    fig.write_html(str(OUTPUT_HTML), include_plotlyjs="cdn")
    fig.write_image(str(OUTPUT_PNG), width=1370, height=700, scale=3)
    fig.write_image(str(OUTPUT_SVG))

    print("Done.")
    print(f"Input CSV: {CSV_FILE}")
    print(f"Output directory: {OUTPUT_DIR}")
    print(f"HTML plot: {OUTPUT_HTML}")
    print(f"PNG plot: {OUTPUT_PNG}")
    print(f"SVG plot: {OUTPUT_SVG}")


if __name__ == "__main__":
    main()
