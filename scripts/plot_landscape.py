#!/usr/bin/env python3
"""
Generate comparison plots from RMSD and Rama-Z CSVs.

Plots:
  1. 2D scatter: RMSD(state1) vs RMSD(state2), colored by method
  2. Violin plots: RMSD distribution per method per state
  3. Rama quality bar chart
  4. Summary table
"""

import os
import sys
import argparse
import yaml
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch


METHOD_COLORS = {
    "af_claseq": "#E63946",
    "af_claseq_pure_s1": "#E63946",
    "af_claseq_pure_s2": "#E63946",
    "bioemu": "#457B9D",
    "alphaflow": "#2A9D8F",
    "cfold": "#E9C46A",
    "speach_af": "#F4A261",
    "alphafold3": "#8338EC",
    "af_cluster": "#264653",
}

METHOD_LABELS = {
    "af_claseq": "AF_ClaSeq (landscape)",
    "af_claseq_pure_s1": "AF_ClaSeq (pure-seq S1)",
    "af_claseq_pure_s2": "AF_ClaSeq (pure-seq S2)",
    "bioemu": "BioEmu",
    "alphaflow": "AlphaFlow",
    "cfold": "Cfold",
    "speach_af": "SPEACH_AF",
    "alphafold3": "AlphaFold3",
    "af_cluster": "AF-Cluster",
}

LANDSCAPE_METHODS = ["af_claseq", "bioemu", "alphaflow", "cfold", "speach_af", "alphafold3", "af_cluster"]
SCATTER_PANEL_METHODS = LANDSCAPE_METHODS + ["af_claseq_pure_s1", "af_claseq_pure_s2"]
RAMA_METHODS = ["af_claseq_pure_s1", "af_claseq_pure_s2", "bioemu", "alphaflow", "cfold", "speach_af", "alphafold3", "af_cluster"]

COL1 = "rmsd_state1"
COL2 = "rmsd_state2"
METRIC_LABEL = "Ca-RMSD"


def plot_landscape_scatter(df, state1_name, state2_name, out_path):
    df = df.dropna(subset=[COL1, COL2])
    methods = [m for m in SCATTER_PANEL_METHODS if m in df["method"].unique()]
    n = len(methods)
    if n == 0:
        return

    fig, axes = plt.subplots(1, n, figsize=(4 * n, 4), sharey=True, sharex=True)
    if n == 1:
        axes = [axes]

    q1 = df[COL1].quantile(0.99) if not df[COL1].empty else 5
    q2 = df[COL2].quantile(0.99) if not df[COL2].empty else 5
    max_val = max(q1, q2, 5)
    if np.isnan(max_val) or np.isinf(max_val):
        max_val = 20

    for ax, method in zip(axes, methods):
        sub = df[df["method"] == method]
        ax.scatter(sub[COL1], sub[COL2], alpha=0.4, s=15,
                   color=METHOD_COLORS.get(method, "gray"), edgecolors="none")
        ax.set_xlabel(f"{METRIC_LABEL} -> {state1_name} (A)", fontsize=10)
        ax.set_title(METHOD_LABELS.get(method, method), fontsize=11)
        ax.set_xlim(0, max_val)
        ax.set_ylim(0, max_val)
        ax.plot([0, max_val], [0, max_val], "k--", alpha=0.3, linewidth=0.5)
        ax.set_aspect("equal")

    axes[0].set_ylabel(f"{METRIC_LABEL} -> {state2_name} (A)", fontsize=10)
    fig.tight_layout()
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {out_path}")


def plot_landscape_overlay(df, state1_name, state2_name, out_path):
    df = df.dropna(subset=[COL1, COL2])
    if df.empty:
        return
    fig, ax = plt.subplots(figsize=(7, 6))

    q1 = df[COL1].quantile(0.99) if not df[COL1].empty else 5
    q2 = df[COL2].quantile(0.99) if not df[COL2].empty else 5
    max_val = max(q1, q2, 5)
    if np.isnan(max_val) or np.isinf(max_val):
        max_val = 20

    for method in LANDSCAPE_METHODS:
        sub = df[df["method"] == method]
        if sub.empty:
            continue
        ax.scatter(sub[COL1], sub[COL2], alpha=0.35, s=20,
                   color=METHOD_COLORS.get(method, "gray"), edgecolors="none",
                   label=METHOD_LABELS.get(method, method))

    for pure_m in ["af_claseq_pure_s1", "af_claseq_pure_s2"]:
        sub = df[df["method"] == pure_m]
        if sub.empty:
            continue
        ax.scatter(sub[COL1], sub[COL2], alpha=0.7, s=40,
                   color=METHOD_COLORS.get(pure_m, "gray"), marker="*",
                   edgecolors="black", linewidths=0.3,
                   label=METHOD_LABELS.get(pure_m, pure_m))

    ax.set_xlabel(f"{METRIC_LABEL} -> {state1_name} (A)", fontsize=12)
    ax.set_ylabel(f"{METRIC_LABEL} -> {state2_name} (A)", fontsize=12)
    ax.set_xlim(0, max_val)
    ax.set_ylim(0, max_val)
    ax.plot([0, max_val], [0, max_val], "k--", alpha=0.3, linewidth=0.5)
    ax.set_aspect("equal")
    ax.legend(fontsize=8, loc="upper left", framealpha=0.9)
    fig.tight_layout()
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {out_path}")


def plot_rmsd_violins(df, state1_name, state2_name, out_path):
    df = df.dropna(subset=[COL1, COL2])
    methods = [m for m in LANDSCAPE_METHODS if m in df["method"].unique()]
    if not methods:
        return

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5))

    for ax, col, sname in [(ax1, COL1, state1_name), (ax2, COL2, state2_name)]:
        data = [df[df["method"] == m][col].dropna().values for m in methods]
        data = [d if len(d) > 0 else np.array([0.0]) for d in data]
        colors = [METHOD_COLORS.get(m, "gray") for m in methods]

        parts = ax.violinplot(data, positions=range(len(methods)),
                              showmeans=True, showmedians=True)
        for i, pc in enumerate(parts["bodies"]):
            pc.set_facecolor(colors[i])
            pc.set_alpha(0.6)

        ax.set_xticks(range(len(methods)))
        ax.set_xticklabels([METHOD_LABELS.get(m, m) for m in methods],
                           rotation=30, ha="right", fontsize=9)
        ax.set_ylabel(f"{METRIC_LABEL} (A)")
        ax.set_title(f"{METRIC_LABEL} -> {sname}")

    fig.tight_layout()
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {out_path}")


def plot_rama_comparison(rama_df, out_path):
    if rama_df.empty:
        return

    rz_col = "rama_z_whole"
    rama_df = rama_df.copy()
    agg_dict = {
        "mean_favored": ("rama_favored", "mean"),
        "mean_outliers": ("rama_outliers", "mean"),
    }
    if rz_col in rama_df.columns:
        rama_df["rama_z_abs"] = rama_df[rz_col].abs()
        agg_dict["mean_abs_rama_z_whole"] = ("rama_z_abs", "mean")
    summary = rama_df.groupby("method").agg(**agg_dict)
    summary = summary.reindex(RAMA_METHODS)
    summary = summary.dropna(how="all")

    if summary.empty:
        return

    labels = [METHOD_LABELS.get(m, m) for m in summary.index]
    colors = [METHOD_COLORS.get(m, "gray") for m in summary.index]
    x = range(len(labels))

    has_rama_z = (
        "mean_abs_rama_z_whole" in summary.columns
        and summary["mean_abs_rama_z_whole"].notna().any()
    )

    fig, axes = plt.subplots(1, 2, figsize=(12, 5))
    ax1, ax2 = axes

    if has_rama_z:
        rama_z_vals = summary["mean_abs_rama_z_whole"]
        valid = rama_z_vals.notna()
        labels_z = [labels[i] for i in range(len(labels)) if valid.iloc[i]]
        colors_z = [colors[i] for i in range(len(colors)) if valid.iloc[i]]
        vals_z = rama_z_vals[valid].values
        x_z = range(len(labels_z))

        bars = ax1.bar(x_z, vals_z, color=colors_z, alpha=0.8)
        for bar, val in zip(bars, vals_z):
            ax1.text(bar.get_x() + bar.get_width() / 2, bar.get_height() + 0.1,
                     f"{val:.2f}", ha="center", va="bottom", fontsize=9, fontweight="bold")
        ax1.set_xticks(x_z)
        ax1.set_xticklabels(labels_z, rotation=30, ha="right", fontsize=9)
        ax1.set_ylabel("Mean |Rama-Z| Score (Whole)")
        ax1.set_title("|Rama-Z| (closer to 0 = better)")
        ax1.axhline(2, color="green", linestyle="--", alpha=0.5, linewidth=1)
        ax1.axhline(3, color="red", linestyle="--", alpha=0.5, linewidth=1)
        ax1.set_ylim(0, max(max(vals_z) * 1.25, 1.0))
    else:
        ax1.text(0.5, 0.5, "Rama-Z not available\n(needs CCTBX)",
                 transform=ax1.transAxes, ha="center", va="center")

    outlier_vals = summary["mean_outliers"]
    bars2 = ax2.bar(x, outlier_vals, color=colors, alpha=0.8)
    for bar, val in zip(bars2, outlier_vals):
        ax2.text(bar.get_x() + bar.get_width() / 2, bar.get_height() + 0.05,
                 f"{val:.1f}%", ha="center", va="bottom", fontsize=9, fontweight="bold")
    ax2.set_xticks(x)
    ax2.set_xticklabels(labels, rotation=30, ha="right", fontsize=9)
    ax2.set_ylabel("Mean Rama Outliers (%)")
    ax2.set_title("Ramachandran Outliers % (lower = better)")
    ax2.axhline(0.5, color="green", linestyle="--", alpha=0.5, linewidth=1)
    ax2.set_ylim(0, max(outlier_vals) * 1.35)

    fig.tight_layout()
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {out_path}")


def write_summary_table(rmsd_df, rama_df, state1_name, state2_name, out_path):
    methods_order = ["af_claseq", "af_claseq_pure_s1", "af_claseq_pure_s2",
                     "cfold", "speach_af", "alphaflow", "bioemu", "alphafold3", "af_cluster"]
    methods_present = [m for m in methods_order if m in rmsd_df["method"].unique()]

    rows = []
    for m in methods_present:
        sub = rmsd_df[rmsd_df["method"] == m]
        row = {
            "Method": METHOD_LABELS.get(m, m),
            "N": len(sub),
            f"Best RMSD->{state1_name}": f"{sub[COL1].min():.3f}" if not sub.empty else "-",
            f"Best RMSD->{state2_name}": f"{sub[COL2].min():.3f}" if not sub.empty else "-",
            f"Mean RMSD->{state1_name}": f"{sub[COL1].mean():.3f}" if not sub.empty else "-",
            f"Mean RMSD->{state2_name}": f"{sub[COL2].mean():.3f}" if not sub.empty else "-",
        }

        if rama_df is not None and not rama_df.empty:
            rsub = rama_df[rama_df["method"] == m]
            if not rsub.empty:
                row["Rama Favored%"] = f"{rsub['rama_favored'].mean():.1f}"
                if "rama_z_whole" in rsub.columns and rsub["rama_z_whole"].notna().any():
                    row["Rama-Z (Whole)"] = f"{rsub['rama_z_whole'].mean():.2f}"
                else:
                    row["Rama-Z (Whole)"] = "N/A"
            else:
                row["Rama Favored%"] = "-"
                row["Rama-Z (Whole)"] = "-"

        rows.append(row)

    table_df = pd.DataFrame(rows)

    with open(out_path, "w") as f:
        f.write("# Benchmark Summary\n\n")
        f.write(table_df.to_markdown(index=False))
        f.write("\n")

    print(f"Saved: {out_path}")


def main():
    parser = argparse.ArgumentParser(description="Generate benchmark comparison plots")
    parser.add_argument("config", help="Path to benchmark config YAML")
    args = parser.parse_args()

    with open(args.config) as f:
        cfg = yaml.safe_load(f)

    state1_name = cfg["references"]["state1"]["name"]
    state2_name = cfg["references"]["state2"]["name"]
    results_dir = cfg["results_dir"]
    plots_dir = os.path.join(results_dir, "plots")
    os.makedirs(plots_dir, exist_ok=True)

    rmsd_csv = os.path.join(results_dir, "rmsd_scores.csv")
    if not os.path.exists(rmsd_csv):
        print(f"ERROR: {rmsd_csv} not found. Run compute_rmsd.py first.")
        sys.exit(1)
    rmsd_df = pd.read_csv(rmsd_csv)

    rama_csv = os.path.join(results_dir, "rama_scores.csv")
    try:
        rama_df = pd.read_csv(rama_csv) if os.path.exists(rama_csv) else pd.DataFrame()
    except pd.errors.EmptyDataError:
        rama_df = pd.DataFrame()

    plot_landscape_scatter(rmsd_df, state1_name, state2_name,
                          os.path.join(plots_dir, "landscape_scatter_panels.png"))
    plot_landscape_overlay(rmsd_df, state1_name, state2_name,
                          os.path.join(plots_dir, "landscape_overlay.png"))
    plot_rmsd_violins(rmsd_df, state1_name, state2_name,
                    os.path.join(plots_dir, "rmsd_violins.png"))

    if not rama_df.empty:
        plot_rama_comparison(rama_df, os.path.join(plots_dir, "rama_comparison.png"))

    write_summary_table(rmsd_df, rama_df, state1_name, state2_name,
                        os.path.join(results_dir, "summary.md"))


if __name__ == "__main__":
    main()
