#!/usr/bin/env python3
"""Combined scatter grid: 7 methods x 14 cases on a US-letter portrait page.

Reads raw RMSD data from results/<case>/rmsd_scores.csv, replots from scratch
(does not stitch existing PNGs), and writes:
  results/all_combined/scatter_panels_grid.png
  results/all_combined/scatter_panels_grid.pdf
"""

import os
import yaml
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec


BENCHMARK_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
CONFIGS_DIR = os.path.join(BENCHMARK_ROOT, "configs/per_case")
RESULTS_DIR = os.path.join(BENCHMARK_ROOT, "results")
OUT_DIR = os.path.join(RESULTS_DIR, "all_combined")

METHOD_COLORS = {
    "af_claseq": "#E63946",
    "bioemu": "#457B9D",
    "alphaflow": "#2A9D8F",
    "cfold": "#E9C46A",
    "speach_af": "#F4A261",
    "alphafold3": "#8338EC",
    "af_cluster": "#264653",
    "af_claseq_pure_s1": "#E63946",
    "af_claseq_pure_s2": "#E63946",
}

METHOD_LABELS = {
    "bioemu": "BioEmu",
    "alphaflow": "AlphaFlow",
    "cfold": "Cfold",
    "speach_af": "SPEACH_AF",
    "alphafold3": "AlphaFold3",
    "af_cluster": "AF_Cluster",
    "af_claseq_pure_s1": "AF-ClaSeq\nPure State 1",
    "af_claseq_pure_s2": "AF-ClaSeq\nPure State 2",
}

METHODS = [
    "bioemu", "alphaflow", "cfold",
    "speach_af", "alphafold3", "af_cluster", "af_claseq_pure_s1", "af_claseq_pure_s2",
]

CASES = [
    "KAD_ECOLI", "ABL1", "GLP1R", "KaiB", "GB98", "AtaR",
    "HRAS", "PPAC", "CALM_BOVIN", "RfaH", "XCL1", "T1214", "MurJ", "pfMATE",
]

# Manual x/y axis max overrides (Å). Cases not listed auto-scale to the 99th-percentile RMSD.
AXIS_MAX_OVERRIDE = {
    "T1214": 15.0,
}


def load_state_names(case):
    cfg_path = os.path.join(CONFIGS_DIR, f"{case}.yaml")
    with open(cfg_path) as f:
        cfg = yaml.safe_load(f)
    return cfg["references"]["state1"]["name"], cfg["references"]["state2"]["name"]


def load_rmsd(case):
    csv = os.path.join(RESULTS_DIR, case, "rmsd_scores.csv")
    if not os.path.exists(csv):
        return pd.DataFrame(columns=["method", "pdb", "rmsd_state1", "rmsd_state2"])
    return pd.read_csv(csv)


def truncate(s, n):
    return s if len(s) <= n else s[: n - 1] + "…"


def main():
    os.makedirs(OUT_DIR, exist_ok=True)

    fig = plt.figure(figsize=(8.5, 13))
    n_rows = len(CASES)
    n_cols = len(METHODS)

    # GridSpec leaves margin space for case labels (left), method headers (top),
    # global axis labels (bottom and far left), and the suptitle.
    left, right, top, bottom = 0.19, 0.985, 0.935, 0.045
    gs = GridSpec(
        nrows=n_rows,
        ncols=n_cols,
        figure=fig,
        left=left,
        right=right,
        top=top,
        bottom=bottom,
        wspace=0.10,
        hspace=0.18,
    )

    # Pre-compute per-case data and axis maxima
    per_case = {}
    for case in CASES:
        df = load_rmsd(case).dropna(subset=["rmsd_state1", "rmsd_state2"])
        if df.empty:
            max_val = 20.0
        else:
            q1 = df["rmsd_state1"].quantile(0.99)
            q2 = df["rmsd_state2"].quantile(0.99)
            max_val = max(q1, q2, 5.0)
            if np.isnan(max_val) or np.isinf(max_val):
                max_val = 20.0
        max_val = AXIS_MAX_OVERRIDE.get(case, max_val)
        s1, s2 = load_state_names(case)
        per_case[case] = (df, max_val, s1, s2)

    # Method headers (top), case labels (left)
    row_height = (top - bottom) / n_rows
    col_width = (right - left) / n_cols

    # Method headers across the top
    for c, method in enumerate(METHODS):
        x_center = left + (c + 0.5) * col_width
        fig.text(
            x_center, top + 0.012,
            METHOD_LABELS[method],
            ha="center", va="bottom",
            fontsize=7, fontweight="bold",
            color=METHOD_COLORS[method],
        )

    # Case labels down the left edge
    for r, case in enumerate(CASES):
        y_center = top - (r + 0.5) * row_height
        _, _, s1, s2 = per_case[case]
        fig.text(
            0.045, y_center + 0.008,
            case,
            ha="left", va="center",
            fontsize=9, fontweight="bold",
        )
        sub = f"x (State 1): {truncate(s1, 16)}\ny (State 2): {truncate(s2, 16)}"
        fig.text(
            0.045, y_center - 0.012,
            sub,
            ha="left", va="center",
            fontsize=6, style="italic", color="#444",
        )

    # Plot panels
    for r, case in enumerate(CASES):
        df, max_val, _, _ = per_case[case]
        for c, method in enumerate(METHODS):
            ax = fig.add_subplot(gs[r, c])
            sub = df[df["method"] == method]
            color = METHOD_COLORS.get(method, "gray")

            if not sub.empty:
                if method.startswith("af_claseq_pure_"):
                    ax.scatter(
                        sub["rmsd_state1"], sub["rmsd_state2"],
                        marker="o", s=8, alpha=0.8,
                        color=color, edgecolors="none",
                    )
                else:
                    ax.scatter(
                        sub["rmsd_state1"], sub["rmsd_state2"],
                        s=1.4, alpha=0.5, color=color, edgecolors="none",
                    )

            ax.plot([0, max_val], [0, max_val], "k--", alpha=0.3, linewidth=0.4)
            ax.set_xlim(0, max_val)
            ax.set_ylim(0, max_val)
            ax.set_aspect("equal", adjustable="box")

            # Tick marks: only labeled on bottom row and leftmost column
            if r != n_rows - 1:
                ax.set_xticklabels([])
            if c != 0:
                ax.set_yticklabels([])

            # Use ~3 ticks per axis to keep panels uncluttered
            ax.locator_params(axis="x", nbins=3)
            ax.locator_params(axis="y", nbins=3)
            ax.tick_params(axis="both", labelsize=4.5, length=1.8, width=0.3, pad=1)

            for spine in ax.spines.values():
                spine.set_linewidth(0.4)

    # Global axis labels
    fig.text(
        (left + right) / 2, 0.012,
        "Cα-RMSD → state 1 reference (Å)",
        ha="center", va="bottom", fontsize=10,
    )
    fig.text(
        0.012, (top + bottom) / 2,
        "Cα-RMSD → state 2 reference (Å)",
        ha="left", va="center", fontsize=10, rotation=90,
    )

    fig.suptitle(
        "Conformational landscape: 7 methods × 14 benchmark cases",
        fontsize=11, fontweight="bold", y=0.985,
    )

    png_path = os.path.join(OUT_DIR, "scatter_panels_grid.png")
    pdf_path = os.path.join(OUT_DIR, "scatter_panels_grid.pdf")
    fig.savefig(png_path, dpi=300)
    fig.savefig(pdf_path)
    plt.close(fig)
    print(f"Saved: {png_path}")
    print(f"Saved: {pdf_path}")


if __name__ == "__main__":
    main()
