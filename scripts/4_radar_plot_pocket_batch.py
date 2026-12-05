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
OUTPUT_DIR = PROJECT_ROOT / "4_graphs_pocket_volume_surface_unique_noweighting" / "radarplots_by_subclade"

UPO_NAME_COL = "UPO_name"
SUBCLADE_NR_COL = "subclade_nr"
FILE_COL = "file name"

FEATURES = [
    "local_volume_A3",
    "local_hydrophobicity_allC",
    "local_aromatic_carbon_fraction",
    "Positively charged AA",
    "Negatively charged AA",
]

FEATURE_LABELS = {
    "local_volume_A3": "Volume (A³)",
    "local_hydrophobicity_allC": "Hydrophobicity",
    "local_aromatic_carbon_fraction": "Aromaticity",
    "Positively charged AA": "Pos. charged",
    "Negatively charged AA": "Neg. charged",
}

# Data trace colors
FILL_COLOR = "rgba(58, 48, 243, 0.28)"
LINE_COLOR = "#3A30F3"
MARKER_COLOR = "#50308C"

# Manual grid/background styling
BACKGROUND_FILL_COLOR = "rgba(80,48,140,0.08)"
OUTER_PENTAGON_LINE_COLOR = "rgba(90,90,90,0.9)"
OUTER_PENTAGON_LINE_WIDTH = 0.6

HELPER_LINE_COLOR = "rgba(120,120,120,0.6)"
HELPER_LINE_WIDTH = 0.35

AXIS_LINE_COLOR = "rgba(100,100,100,0.8)"
AXIS_LINE_WIDTH = 0.6

HELPER_LEVELS = [0.2, 0.4, 0.6, 0.8, 1.0]

NCOLS = 4
FIGURE_WIDTH = 1370
ROW_HEIGHT = 200
TOP_MARGIN = 40
BOTTOM_MARGIN = 40
LEFT_MARGIN = 80
RIGHT_MARGIN = 80
HORIZONTAL_SPACING = 0.12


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


def safe_subclade_name(value) -> str:
    if pd.isna(value):
        return "NA"
    try:
        as_float = float(value)
        if as_float.is_integer():
            return str(int(as_float))
        return str(as_float).replace(".", "p")
    except Exception:
        return str(value).replace(" ", "_")


def add_radar_subplot(fig, row_idx, col_idx, row_data, categories, categories_closed):
    r_norm = [row_data[f"{f}__norm"] for f in FEATURES]
    r_norm_closed = r_norm + [r_norm[0]]

    raw_vals = [row_data[f] for f in FEATURES]
    raw_vals_closed = raw_vals + [raw_vals[0]]

    text_vals = [format_value(f, row_data[f]) for f in FEATURES]
    text_vals_closed = text_vals + [text_vals[0]]

    customdata = []
    for feat, raw, txt in zip(FEATURES + [FEATURES[0]], raw_vals_closed, text_vals_closed):
        customdata.append([
            feat,
            FEATURE_LABELS[feat],
            raw,
            txt,
            str(row_data[UPO_NAME_COL]),
            str(row_data[SUBCLADE_NR_COL]),
        ])

    # background pentagon with outer border
    fig.add_trace(
        go.Scatterpolar(
            r=[1.0] * len(categories_closed),
            theta=categories_closed,
            mode="lines",
            fill="toself",
            fillcolor=BACKGROUND_FILL_COLOR,
            line=dict(
                color=OUTER_PENTAGON_LINE_COLOR,
                width=OUTER_PENTAGON_LINE_WIDTH
            ),
            hoverinfo="skip",
            showlegend=False
        ),
        row=row_idx,
        col=col_idx
    )

    # helper pentagon lines
    for level in HELPER_LEVELS[:-1]:
        fig.add_trace(
            go.Scatterpolar(
                r=[level] * len(categories_closed),
                theta=categories_closed,
                mode="lines",
                line=dict(
                    color=HELPER_LINE_COLOR,
                    width=HELPER_LINE_WIDTH
                ),
                hoverinfo="skip",
                showlegend=False
            ),
            row=row_idx,
            col=col_idx
        )

    # axis spokes
    for cat in categories:
        fig.add_trace(
            go.Scatterpolar(
                r=[0, 1.0],
                theta=[cat, cat],
                mode="lines",
                line=dict(
                    color=AXIS_LINE_COLOR,
                    width=AXIS_LINE_WIDTH
                ),
                hoverinfo="skip",
                showlegend=False
            ),
            row=row_idx,
            col=col_idx
        )

    # actual data trace
    fig.add_trace(
        go.Scatterpolar(
            r=r_norm_closed,
            theta=categories_closed,
            mode="lines+markers",
            fill="toself",
            fillcolor=FILL_COLOR,
            line=dict(color=LINE_COLOR, width=2),
            marker=dict(color=MARKER_COLOR, size=6),
            customdata=customdata,
            hovertemplate=(
                "UPO: %{customdata[4]}<br>"
                "Subclade nr: %{customdata[5]}<br>"
                "Feature: %{customdata[1]}<br>"
                "Raw value: %{customdata[3]}<br>"
                "Normalized value: %{r:.3f}"
                "<extra></extra>"
            ),
            showlegend=False
        ),
        row=row_idx,
        col=col_idx
    )


def make_plot_for_subclade(df_sub: pd.DataFrame, subclade_value, output_dir: Path):
    n_upos = len(df_sub)
    ncols = NCOLS
    nrows = math.ceil(n_upos / ncols)

    subplot_titles = df_sub[UPO_NAME_COL].astype(str).tolist()

    # fixed subplot structure: always 4 columns
    specs = [[{"type": "polar"} for _ in range(ncols)] for _ in range(nrows)]

    # spacing tuned for constant subplot size
    if nrows <= 1:
        vertical_spacing = 0.10
    else:
        vertical_spacing = min(0.10, 0.95 / (nrows - 1))

    fig = make_subplots(
        rows=nrows,
        cols=ncols,
        specs=specs,
        subplot_titles=subplot_titles,
        vertical_spacing=vertical_spacing,
        horizontal_spacing=HORIZONTAL_SPACING
    )
    
    shrink_all_polar_domains(fig, shrink_x=0.18, shrink_y=0.22)

    categories = [FEATURE_LABELS[f] for f in FEATURES]
    categories_closed = categories + [categories[0]]

    for i, (_, row_data) in enumerate(df_sub.iterrows(), start=1):
        row_idx = math.ceil(i / ncols)
        col_idx = ((i - 1) % ncols) + 1
        add_radar_subplot(fig, row_idx, col_idx, row_data, categories, categories_closed)

    # fixed pentagon size by fixed row height
    plot_height = TOP_MARGIN + BOTTOM_MARGIN + ROW_HEIGHT * nrows

    fig.update_layout(
        template="simple_white",
        width=FIGURE_WIDTH,
        height=plot_height,
        font=dict(
            family="Arial",
            size=13
        ),
        margin=dict(
            l=LEFT_MARGIN,
            r=RIGHT_MARGIN,
            t=TOP_MARGIN,
            b=BOTTOM_MARGIN
        )
    )

    for ann in fig.layout.annotations:
        ann.y = ann.y + 0.02
        ann.font = dict(family="Arial", size=15)

    # turn off built-in grid because everything is drawn manually
    fig.update_polars(
        bgcolor="white",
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

    subclade_str = safe_subclade_name(subclade_value)

    output_html = output_dir / f"4_radarplot_subclade_{subclade_str}.html"
    output_png = output_dir / f"4_radarplot_subclade_{subclade_str}.png"
    output_svg = output_dir / f"4_radarplot_subclade_{subclade_str}.svg"

    fig.write_html(str(output_html), include_plotlyjs="cdn")
    fig.write_image(str(output_png), width=FIGURE_WIDTH, height=plot_height, scale=3)
    fig.write_image(str(output_svg), width=FIGURE_WIDTH, height=plot_height)

    print(f"Done: subclade {subclade_value}")
    print(f"  Number of UPOs: {n_upos}")
    print(f"  HTML: {output_html}")
    print(f"  PNG:  {output_png}")
    print(f"  SVG:  {output_svg}")

def shrink_all_polar_domains(fig, shrink_x=0.12, shrink_y=0.12):
    """
    Shrink each polar subplot inside its own assigned domain.

    shrink_x, shrink_y are fractions of the subplot domain width/height
    removed in total. Example: shrink_x=0.12 removes 6% from left and 6%
    from right.
    """
    for key in fig.layout:
        if not str(key).startswith("polar"):
            continue

        polar = fig.layout[key]

        if polar.domain.x is None or polar.domain.y is None:
            continue

        x0, x1 = polar.domain.x
        y0, y1 = polar.domain.y

        dx = x1 - x0
        dy = y1 - y0

        new_x0 = x0 + dx * shrink_x / 2
        new_x1 = x1 - dx * shrink_x / 2
        new_y0 = y0 + dy * shrink_y / 2
        new_y1 = y1 - dy * shrink_y / 2

        polar.domain.x = [new_x0, new_x1]
        polar.domain.y = [new_y0, new_y1]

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

    df = df.dropna(subset=[UPO_NAME_COL, SUBCLADE_NR_COL] + FEATURES)

    if df.empty:
        raise ValueError("No usable rows found after filtering numeric values.")

    # keep one row per UPO
    df = (
        df.sort_values([SUBCLADE_NR_COL, "csv_order"], ascending=[True, True])
          .drop_duplicates(subset=[UPO_NAME_COL], keep="first")
          .reset_index(drop=True)
    )

    if df.empty:
        raise ValueError("No UPO entries found after deduplication.")

    # normalize across full dataset so subclades remain comparable
    for feature in FEATURES:
        df[f"{feature}__norm"] = minmax_normalize(df[feature])

    # stable output order
    df = df.sort_values([SUBCLADE_NR_COL, "csv_order"]).reset_index(drop=True)

    unique_subclades = df[SUBCLADE_NR_COL].drop_duplicates().tolist()

    print(f"Found {len(unique_subclades)} subclades.")
    print(f"Output directory: {OUTPUT_DIR}")

    for subclade_value in unique_subclades:
        df_sub = df[df[SUBCLADE_NR_COL] == subclade_value].copy().reset_index(drop=True)
        make_plot_for_subclade(df_sub, subclade_value, OUTPUT_DIR)

    print("All subclade plots finished.")


if __name__ == "__main__":
    main()
