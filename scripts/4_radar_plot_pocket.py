#!/usr/bin/env python3

from pathlib import Path
import os
import math

import pandas as pd
import plotly.graph_objects as go
from plotly.subplots import make_subplots


# =========================================================
# SETTINGS
# =========================================================

PROJECT_ROOT = Path(os.environ.get("UPO_POCKETS_ROOT", Path(__file__).resolve().parents[1]))

CSV_FILE = PROJECT_ROOT / "4_pocket_characteristics_local_volume_highest_surface_unique_noweighting.csv"
OUTPUT_DIR = PROJECT_ROOT / "4_graphs_pocket_volume"

OUTPUT_HTML = OUTPUT_DIR / "4_radarplot_selected_UPOs.html"
OUTPUT_PNG = OUTPUT_DIR / "4_radarplot_selected_UPOs.png"
OUTPUT_SVG = OUTPUT_DIR / "4_radarplot_selected_UPOs.svg"

UPO_NAME_COL = "UPO_name"
SUBCLADE_NR_COL = "subclade_nr"
FILE_COL = "file name"

SELECTED_UPOS = [
    "PinUPO",
    "MspUPO_5C6A",
    "CviUPO",
    "MroUPO",
    "ChiUPO-II",
    "HspUPO",
    "MthUPO",
    "BciUPO",
    "LnuUPO",
    "CgrUPO",
    "AniUPO",
]

FEATURES = [
    "local_volume_A3",
    "pooled_local_hydrophobicity_allC",
    "pooled_local_aromatic_carbon_fraction",
    "Positively charged AA",
    "Negatively charged AA",
]

FEATURE_LABELS = {
    "local_volume_A3": "Volume (A3)",
    "pooled_local_hydrophobicity_allC": "Hydrophobicity",
    "pooled_local_aromatic_carbon_fraction": "Aromaticity",
    "Positively charged AA": "Pos. charged",
    "Negatively charged AA": "Neg. charged",
}

FILL_COLOR = "#9691F9"
LINE_COLOR = "#3A30F3"
MARKER_COLOR = "#50308C"

GRID_COLOR = "lightgrey"
GRID_WIDTH = 1.0
AXIS_LINE_COLOR = "black"
AXIS_LINE_WIDTH = 0.8


# =========================================================
# HELPERS
# =========================================================

def ensure_dir(path: Path):
    path.mkdir(parents=True, exist_ok=True)


def minmax_normalize(series: pd.Series) -> pd.Series:
    smin = series.min()
    smax = series.max()
    if pd.isna(smin) or pd.isna(smax):
        return pd.Series([None] * len(series), index=series.index)
    if smax == smin:
        return pd.Series([1.0] * len(series), index=series.index)
    return (series - smin) / (smax - smin)


def format_value(feature: str, value) -> str:
    if pd.isna(value):
        return "NA"
    if feature == "local_volume_A3":
        return f"{value:.1f}"
    if feature in ["Positively charged AA", "Negatively charged AA"]:
        return f"{int(round(value))}"
    return f"{value:.3f}"


# =========================================================
# MAIN
# =========================================================

def main():
    ensure_dir(OUTPUT_DIR)

    if not CSV_FILE.is_file():
        raise FileNotFoundError(f"CSV file not found: {CSV_FILE}")

    df = pd.read_csv(CSV_FILE)
    df["csv_order"] = range(len(df))

    required_cols = [UPO_NAME_COL, SUBCLADE_NR_COL] + FEATURES
    for col in required_cols:
        if col not in df.columns:
            raise ValueError(f"Missing required column: {col}")

    keep_cols = [UPO_NAME_COL, SUBCLADE_NR_COL, "csv_order"] + FEATURES
    if FILE_COL in df.columns:
        keep_cols.append(FILE_COL)

    df = df[keep_cols].copy()

    for col in FEATURES + [SUBCLADE_NR_COL]:
        df[col] = pd.to_numeric(df[col], errors="coerce")

    df = df.dropna(subset=[UPO_NAME_COL] + FEATURES)

    if df.empty:
        raise ValueError("No usable rows found after filtering numeric values.")

    df = (
        df.sort_values([SUBCLADE_NR_COL, "csv_order"], ascending=[True, True])
          .drop_duplicates(subset=[UPO_NAME_COL], keep="first")
          .reset_index(drop=True)
    )

    df = df[df[UPO_NAME_COL].isin(SELECTED_UPOS)].copy()

    if df.empty:
        raise ValueError("None of the selected UPO names were found in the CSV.")

    df[UPO_NAME_COL] = pd.Categorical(df[UPO_NAME_COL], categories=SELECTED_UPOS, ordered=True)
    df = df.sort_values(UPO_NAME_COL).reset_index(drop=True)

    for feature in FEATURES:
        df[f"{feature}__norm"] = minmax_normalize(df[feature])

    n_upos = len(df)
    ncols = 4
    nrows = math.ceil(n_upos / ncols)

    subplot_titles = df[UPO_NAME_COL].astype(str).tolist()

    specs = [[{"type": "polar"} for _ in range(ncols)] for _ in range(nrows)]
    fig = make_subplots(
        rows=nrows,
        cols=ncols,
        specs=specs,
        subplot_titles=subplot_titles,
        vertical_spacing=0.18
    )

    categories = [FEATURE_LABELS[f] for f in FEATURES]
    categories_closed = categories + [categories[0]]

    categories = [FEATURE_LABELS[f] for f in FEATURES]
    categories_closed = categories + [categories[0]]

    for i, (_, row) in enumerate(df.iterrows(), start=1):
        r_norm = [row[f"{f}__norm"] for f in FEATURES]
        r_norm_closed = r_norm + [r_norm[0]]

        raw_vals = [row[f] for f in FEATURES]
        raw_vals_closed = raw_vals + [raw_vals[0]]

        text_vals = [format_value(f, row[f]) for f in FEATURES]
        text_vals_closed = text_vals + [text_vals[0]]

        customdata = []
        for feat, raw, txt in zip(FEATURES + [FEATURES[0]], raw_vals_closed, text_vals_closed):
            customdata.append([feat, FEATURE_LABELS[feat], raw, txt, str(row[UPO_NAME_COL])])

        r = math.ceil(i / ncols)
        c = ((i - 1) % ncols) + 1

        # -------------------------------------------------
        # background pentagon
        # -------------------------------------------------
        fig.add_trace(
            go.Scatterpolar(
                r=[1.0] * len(categories_closed),
                theta=categories_closed,
                mode="lines",
                fill="toself",
                fillcolor="rgba(80,48,140,0.08)",
                line=dict(color="rgba(120,120,120,0.75)", width=1),
                hoverinfo="skip",
                showlegend=False
            ),
            row=r,
            col=c
        )

        # -------------------------------------------------
        # pentagon helper lines
        # -------------------------------------------------
        for level in [0.2, 0.4, 0.6, 0.8, 1.0]:
            fig.add_trace(
                go.Scatterpolar(
                    r=[level] * len(categories_closed),
                    theta=categories_closed,
                    mode="lines",
                    line=dict(color="rgba(120,120,120,0.75)", width=0.5),
                    hoverinfo="skip",
                    showlegend=False
                ),
                row=r,
                col=c
            )

        # -------------------------------------------------
        # axis spokes
        # -------------------------------------------------
        for cat in categories:
            fig.add_trace(
                go.Scatterpolar(
                    r=[0, 1.0],
                    theta=[cat, cat],
                    mode="lines",
                    line=dict(color="rgba(100,100,100,0.8)", width=1),
                    hoverinfo="skip",
                    showlegend=False
                ),
                row=r,
                col=c
            )

        # -------------------------------------------------
        # actual data trace
        # -------------------------------------------------
        fig.add_trace(
            go.Scatterpolar(
                r=r_norm_closed,
                theta=categories_closed,
                mode="lines+markers",
                fill="toself",
                fillcolor=FILL_COLOR,
                line=dict(color=LINE_COLOR, width=2),
                marker=dict(color=MARKER_COLOR, size=6),
#                text=text_vals_closed,
#                textposition="top center",
#                textfont=dict(family="Arial", size=11),
                customdata=customdata,
                hovertemplate=(
                    "UPO: %{customdata[4]}<br>"
                    "Feature: %{customdata[1]}<br>"
                    "Raw value: %{customdata[3]}<br>"
                    "Normalized value: %{r:.3f}"
                    "<extra></extra>"
                ),
                showlegend=False
            ),
            row=r,
            col=c
        )

    # Move subplot titles upward
    for ann in fig.layout.annotations:
        ann.y = ann.y + 0.04
        ann.font = dict(family="Arial", size=15)

    fig.update_polars(
#        bgcolor="white",
        gridshape="linear",
        radialaxis=dict(
            visible=False,
            range=[0, 1],
            showticklabels=False,
            ticks="",
            showgrid=False,
            showline=False
        ),
        angularaxis=dict(
            type="category",
            showline=False,
            showgrid=False,
            ticks="",
            tickfont=dict(
                family="Arial",
                size=11
            ),
            direction="clockwise"
        )
    )

    fig.write_html(str(OUTPUT_HTML), include_plotlyjs="cdn")
    fig.write_image(str(OUTPUT_PNG), width=1500, height=max(850, 380 * nrows), scale=3)
    fig.write_image(str(OUTPUT_SVG))

    print("Done.")
    print(f"Input CSV: {CSV_FILE}")
    print(f"Output directory: {OUTPUT_DIR}")
    print(f"HTML plot: {OUTPUT_HTML}")
    print(f"PNG plot: {OUTPUT_PNG}")
    print(f"SVG plot: {OUTPUT_SVG}")


if __name__ == "__main__":
    main()
