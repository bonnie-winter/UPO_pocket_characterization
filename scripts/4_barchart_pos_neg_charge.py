#!/usr/bin/env python3

from pathlib import Path
import os

import pandas as pd
import plotly.graph_objects as go


# =========================================================
# SETTINGS
# =========================================================

PROJECT_ROOT = Path(os.environ.get("UPO_POCKETS_ROOT", Path(__file__).resolve().parents[1]))

CSV_FILE = PROJECT_ROOT / "4_pocket_characteristics_local_volume_highest_surface_unique_noweighting.csv"
OUTPUT_DIR = PROJECT_ROOT / "4_graphs_pocket_volume"
OUTPUT_HTML = OUTPUT_DIR / "4_barchart_charged_residues.html"
OUTPUT_PNG = OUTPUT_DIR / "4_barchart_charged_residues.png"
OUTPUT_SVG = OUTPUT_DIR / "4_barchart_charged_residues.svg"

UPO_NAME_COL = "UPO_name"
SUBCLADE_NR_COL = "subclade_nr"
POS_COL = "Positively charged AA"
NEG_COL = "Negatively charged AA"
FILE_COL = "file name"

POS_COLOR = "#3A30F3"
NEG_COLOR = "#50308C"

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

    required_cols = [UPO_NAME_COL, SUBCLADE_NR_COL, POS_COL, NEG_COL]
    for col in required_cols:
        if col not in df.columns:
            raise ValueError(f"Missing required column: {col}")

    keep_cols = [UPO_NAME_COL, SUBCLADE_NR_COL, POS_COL, NEG_COL, "csv_order"]
    if FILE_COL in df.columns:
        keep_cols.append(FILE_COL)

    df = df[keep_cols].copy()
    df[POS_COL] = pd.to_numeric(df[POS_COL], errors="coerce")
    df[NEG_COL] = pd.to_numeric(df[NEG_COL], errors="coerce")
    df[SUBCLADE_NR_COL] = pd.to_numeric(df[SUBCLADE_NR_COL], errors="coerce")

    df = df.dropna(subset=[UPO_NAME_COL, POS_COL, NEG_COL])

    if df.empty:
        raise ValueError("No usable rows found after filtering numeric values.")

    # One construct per UPO is expected, but this keeps the first if duplicates occur
    df = (
        df.sort_values([SUBCLADE_NR_COL, "csv_order"], ascending=[True, True])
          .drop_duplicates(subset=[UPO_NAME_COL], keep="first")
          .reset_index(drop=True)
    )

    upo_names = df[UPO_NAME_COL].tolist()
    df["total_charged"] = df[POS_COL] + df[NEG_COL]

    hover_cols = [UPO_NAME_COL, SUBCLADE_NR_COL, POS_COL, NEG_COL, "total_charged"]
    if FILE_COL in df.columns:
        hover_cols.append(FILE_COL)

    customdata = df[[c for c in hover_cols if c in df.columns]].values

    pos_hovertemplate = (
        "UPO: %{customdata[0]}<br>"
        "Subclade nr: %{customdata[1]}<br>"
        "Positively charged AA: %{customdata[2]}<br>"
        "Negatively charged AA: %{customdata[3]}<br>"
        "Total charged AA: %{customdata[4]}"
    )
    if FILE_COL in df.columns:
        pos_hovertemplate += "<br>File: %{customdata[5]}"
    pos_hovertemplate += "<extra></extra>"

    neg_hovertemplate = (
        "UPO: %{customdata[0]}<br>"
        "Subclade nr: %{customdata[1]}<br>"
        "Positively charged AA: %{customdata[2]}<br>"
        "Negatively charged AA: %{customdata[3]}<br>"
        "Total charged AA: %{customdata[4]}"
    )
    if FILE_COL in df.columns:
        neg_hovertemplate += "<br>File: %{customdata[5]}"
    neg_hovertemplate += "<extra></extra>"

    fig = go.Figure()

    fig.add_trace(go.Bar(
        x=df[UPO_NAME_COL],
        y=df[POS_COL],
        name="Positively charged AA",
        customdata=customdata,
        hovertemplate=pos_hovertemplate,
        marker=dict(
            color=POS_COLOR,
            line=dict(width=BAR_LINE_WIDTH)
        )
    ))

    fig.add_trace(go.Bar(
        x=df[UPO_NAME_COL],
        y=df[NEG_COL],
        name="Negatively charged AA",
        customdata=customdata,
        hovertemplate=neg_hovertemplate,
        marker=dict(
            color=NEG_COLOR,
            line=dict(width=BAR_LINE_WIDTH)
        )
    ))

    fig.update_layout(
        barmode="stack",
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
            range=[0, df["total_charged"].max() * 1.05],
            title=dict(
                text="Number of charged amino acids",
                font=dict(
                    family="Arial",
                    size=17
                )
            )
        ),
        legend=dict(
            font=dict(
                family="Arial",
                size=13
            )
        ),
        template="simple_white",
        width=1370,
        height=700,
        bargap=0.15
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
