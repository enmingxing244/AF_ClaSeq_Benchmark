#!/usr/bin/env python3
"""Build the final combined landscape using the predefined GB98 seed subset.

This is a non-destructive, reproducible figure builder.  It reads the current
per-case RMSD tables, keeps the original state-name strings, method order, and
colors, and writes a self-contained figure/data/audit package beside this
script.  GB98 AF-ClaSeq is restricted to seeds 0--7 for both state-targeted
ensembles, with one exact coordinate per model/seed pair (5 x 8 = 40).
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
from pathlib import Path
import re

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from matplotlib.ticker import FixedLocator, FormatStrFormatter, FuncFormatter
import numpy as np
import pandas as pd
import yaml


REPO = Path(__file__).resolve().parents[2]
DEFAULT_OUTPUT = Path(__file__).resolve().parent
RESULTS = REPO / "results"
CONFIGS = REPO / "configs"
GB98_PROVENANCE = (
    REPO
    / "run_records"
    / "organization_2026-07-18"
    / "identifier_migration"
    / "GB98"
    / "rmsd_structure_manifest.csv"
)
GB98_PUBLIC_LEDGER = DEFAULT_OUTPUT / "gb98_seed_0_7_selection_ledger.tsv"

CASES = [
    "KAD_ECOLI",
    "ABL1",
    "GLP1R",
    "KaiB",
    "GB98",
    "AtaR",
    "HRAS",
    "PPAC",
    "CALM_BOVIN",
    "RfaH",
    "XCL1",
    "T1214",
    "MurJ",
    "pfMATE",
]

METHODS = [
    "bioemu",
    "alphaflow",
    "cfold",
    "speach_af",
    "alphafold3",
    "af_cluster",
    "af_claseq_pure_s1",
    "af_claseq_pure_s2",
]

# Exact ordering, labels, and colors used in the originally supplied figure.
METHOD_COLORS = {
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

SELECTED_GB98_SEEDS = tuple(range(8))
TARGET_METHODS = ("af_claseq_pure_s1", "af_claseq_pure_s2")
MODEL_SEED_RE = re.compile(r"_model_(\d+)_seed_(\d+)\.pdb$")
RANK_RE = re.compile(r"_rank_(\d+)_")

# Display-only simplification requested for the final figure.  The configured
# state strings and the Word table remain untouched.
DISPLAY_STATE_LABEL_OVERRIDES = {
    "MurJ": ("Inward-open", "Outward-facing"),
    "pfMATE": ("Inward-facing", "Outward-facing"),
}
DISPLAY_CASE_LABELS = {
    "KAD_ECOLI": "Adenylate kinase",
    "CALM_BOVIN": "Calmodulin",
}


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def parse_model_seed(path: str) -> tuple[int, int]:
    match = MODEL_SEED_RE.search(Path(path).name)
    if match is None:
        raise ValueError(f"Cannot parse model and seed from {path}")
    return int(match.group(1)), int(match.group(2))


def parse_rank(path: str) -> int:
    match = RANK_RE.search(Path(path).name)
    return int(match.group(1)) if match else 10**9


def select_gb98_from_public_ledger(
    frame: pd.DataFrame,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Apply the frozen GB98 selection when private path provenance is absent."""

    if not GB98_PUBLIC_LEDGER.is_file():
        raise FileNotFoundError(
            "GB98 selection requires either the private provenance manifest or "
            f"the public frozen ledger: {GB98_PUBLIC_LEDGER}"
        )
    ledger = pd.read_csv(GB98_PUBLIC_LEDGER, sep="\t")
    required = {
        "case",
        "method",
        "structure_id",
        "model",
        "seed",
        "selected",
        "selection_reason",
        "source_filename",
        "pdb_sha256",
        "rmsd_state1_A",
        "rmsd_state2_A",
    }
    missing = required - set(ledger.columns)
    if missing:
        raise ValueError(f"Public GB98 ledger lacks {sorted(missing)}")
    forbidden = {"source_pdb", "source_mtime_ns"} & set(ledger.columns)
    if forbidden:
        raise ValueError(f"Public GB98 ledger exposes private fields: {sorted(forbidden)}")
    if set(ledger["case"]) != {"GB98"} or len(ledger) != 170:
        raise ValueError("Public GB98 ledger must contain exactly 170 GB98 candidates")
    if ledger[["method", "structure_id"]].duplicated().any():
        raise ValueError("Public GB98 ledger contains duplicate structure identifiers")

    selected_values = ledger["selected"]
    if selected_values.dtype != bool:
        selected_values = selected_values.astype(str).str.lower().map(
            {"true": True, "false": False}
        )
    if selected_values.isna().any():
        raise ValueError("Public GB98 ledger has invalid selected values")
    ledger = ledger.assign(selected=selected_values.astype(bool))

    untouched = frame[~frame["method"].isin(TARGET_METHODS)].copy()
    retained = [untouched]
    expected_pairs = {
        (model, seed)
        for model in range(1, 6)
        for seed in SELECTED_GB98_SEEDS
    }
    for method in TARGET_METHODS:
        method_frame = frame[frame["method"] == method].copy()
        method_ledger = ledger[ledger["method"] == method].copy()
        if len(method_frame) != 85 or len(method_ledger) != 85:
            raise ValueError(f"GB98 {method}: expected 85 candidates")
        if set(method_frame["structure_id"]) != set(method_ledger["structure_id"]):
            raise ValueError(f"GB98 {method}: public ledger keys differ from RMSD table")

        comparison = method_frame.merge(
            method_ledger[
                ["structure_id", "rmsd_state1_A", "rmsd_state2_A"]
            ],
            on="structure_id",
            validate="one_to_one",
        )
        if not np.allclose(
            comparison[["rmsd_state1", "rmsd_state2"]].to_numpy(float),
            comparison[["rmsd_state1_A", "rmsd_state2_A"]].to_numpy(float),
            rtol=0.0,
            atol=1e-12,
        ):
            raise ValueError(f"GB98 {method}: public ledger RMSDs differ from source table")

        chosen_ledger = method_ledger[method_ledger["selected"]]
        chosen_pairs = set(zip(chosen_ledger["model"], chosen_ledger["seed"]))
        if len(chosen_ledger) != 40 or chosen_pairs != expected_pairs:
            raise ValueError(
                f"GB98 {method}: public ledger is not a complete 5 models x seeds 0--7 grid"
            )
        if chosen_ledger["pdb_sha256"].nunique() != 40:
            raise ValueError(f"GB98 {method}: selected coordinate hashes are not unique")
        chosen_ids = set(chosen_ledger["structure_id"])
        retained.append(method_frame[method_frame["structure_id"].isin(chosen_ids)])

    return pd.concat(retained, ignore_index=True), ledger


def state_names(case: str) -> tuple[str, str]:
    """Return the two configured strings verbatim; do not revise their wording."""

    with (CONFIGS / "per_case" / f"{case}.yaml").open() as handle:
        config = yaml.safe_load(handle)
    return (
        str(config["references"]["state1"]["name"]),
        str(config["references"]["state2"]["name"]),
    )


def display_state_names(case: str) -> tuple[str, str]:
    """Return plot labels, omitting PDB codes only where requested."""

    return DISPLAY_STATE_LABEL_OVERRIDES.get(case, state_names(case))


def nice_full_range_limit(maximum: float) -> float:
    """Return a 5-Angstrom ceiling above the complete finite data range."""

    if not math.isfinite(maximum) or maximum < 0:
        raise ValueError(f"Invalid RMSD maximum: {maximum}")
    return max(5.0, math.ceil((maximum * 1.03) / 5.0) * 5.0)


def select_gb98_seed_subset(
    frame: pd.DataFrame,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Select seeds 0--7 identically for both GB98 targeted ensembles.

    Seed 0 has two filenames for each model.  Each pair is an exact coordinate
    duplicate with identical RMSDs, so the earlier source file is retained,
    matching the canonical table-selection rule.  Every input candidate is
    recorded in the returned selection ledger.
    """

    if not GB98_PROVENANCE.is_file():
        return select_gb98_from_public_ledger(frame)

    provenance = pd.read_csv(GB98_PROVENANCE)
    required = {"method", "structure_id", "pdb"}
    if not required.issubset(provenance.columns):
        raise ValueError(
            f"GB98 provenance lacks {sorted(required - set(provenance.columns))}"
        )

    untouched = frame[~frame["method"].isin(TARGET_METHODS)].copy()
    retained = [untouched]
    ledger_rows: list[dict[str, object]] = []
    expected_pairs = {
        (model, seed)
        for model in range(1, 6)
        for seed in SELECTED_GB98_SEEDS
    }

    for method in TARGET_METHODS:
        subset = frame[frame["method"] == method].copy()
        if len(subset) != 85:
            raise ValueError(f"GB98 {method}: expected 85 input rows, got {len(subset)}")
        merged = subset.merge(
            provenance.loc[
                provenance["method"] == method,
                ["method", "structure_id", "pdb"],
            ],
            on=["method", "structure_id"],
            how="left",
            validate="one_to_one",
        )
        if merged["pdb"].isna().any():
            missing = merged.loc[merged["pdb"].isna(), "structure_id"].tolist()
            raise ValueError(f"GB98 {method}: missing provenance for {missing}")

        parsed = merged["pdb"].map(parse_model_seed)
        merged["model"] = parsed.map(lambda pair: pair[0])
        merged["seed"] = parsed.map(lambda pair: pair[1])
        merged["source_rank"] = merged["pdb"].map(parse_rank)
        for path in merged["pdb"]:
            if not Path(path).is_file():
                raise FileNotFoundError(path)
        merged["pdb_sha256"] = merged["pdb"].map(lambda path: sha256_file(Path(path)))
        merged["source_mtime_ns"] = merged["pdb"].map(
            lambda path: Path(path).stat().st_mtime_ns
        )
        merged["selected"] = False
        merged["selection_reason"] = "seed_outside_predefined_0_7"

        eligible = merged[merged["seed"].isin(SELECTED_GB98_SEEDS)].copy()
        for pair, candidates in eligible.groupby(["model", "seed"], sort=True):
            candidates = candidates.sort_values(
                ["source_mtime_ns", "structure_id"], kind="stable"
            )
            if len(candidates) > 1:
                if candidates["pdb_sha256"].nunique() != 1:
                    raise ValueError(
                        f"GB98 {method} model/seed {pair} has non-identical duplicates"
                    )
                values = candidates[["rmsd_state1", "rmsd_state2"]].to_numpy(float)
                if not np.array_equal(values, np.repeat(values[:1], len(values), axis=0)):
                    raise ValueError(
                        f"GB98 {method} model/seed {pair} duplicates have different RMSDs"
                    )
            selected_index = candidates.index[0]
            merged.loc[selected_index, "selected"] = True
            merged.loc[selected_index, "selection_reason"] = (
                "selected_predefined_seed_0_7_earliest_unique_copy"
            )
            for excluded_index in candidates.index[1:]:
                merged.loc[excluded_index, "selection_reason"] = (
                    "excluded_exact_duplicate_of_selected_model_seed"
                )

        chosen = merged[merged["selected"]].copy()
        chosen_pairs = set(zip(chosen["model"], chosen["seed"]))
        if len(chosen) != 40 or chosen_pairs != expected_pairs:
            raise ValueError(
                f"GB98 {method}: selected grid is not complete 5 models x seeds 0--7"
            )
        if chosen["pdb_sha256"].nunique() != 40:
            raise ValueError(f"GB98 {method}: selected coordinates are not all unique")

        retained.append(chosen[frame.columns].copy())
        for _, row in merged.sort_values(
            ["seed", "model", "source_rank", "structure_id"], kind="stable"
        ).iterrows():
            ledger_rows.append(
                {
                    "case": "GB98",
                    "method": method,
                    "structure_id": row["structure_id"],
                    "model": int(row["model"]),
                    "seed": int(row["seed"]),
                    "source_rank": int(row["source_rank"]),
                    "selected": bool(row["selected"]),
                    "selection_reason": row["selection_reason"],
                    "source_filename": Path(str(row["pdb"])).name,
                    "pdb_sha256": row["pdb_sha256"],
                    "rmsd_state1_A": row["rmsd_state1"],
                    "rmsd_state2_A": row["rmsd_state2"],
                }
            )

    result = pd.concat(retained, ignore_index=True)
    ledger = pd.DataFrame(ledger_rows)
    return result, ledger


def load_points() -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    per_case: list[pd.DataFrame] = []
    input_rows: list[dict[str, object]] = []
    selection_ledger: pd.DataFrame | None = None

    for case in CASES:
        source_path = RESULTS / case / "rmsd_scores.csv"
        source = pd.read_csv(source_path)
        selected = source[source["method"].isin(METHODS)].copy()
        selected.insert(0, "case", case)
        before = len(selected)

        for column in ("rmsd_state1", "rmsd_state2"):
            selected[column] = pd.to_numeric(selected[column], errors="coerce")
        finite = np.isfinite(
            selected[["rmsd_state1", "rmsd_state2"]].to_numpy(float)
        ).all(axis=1)
        if not finite.all():
            raise ValueError(f"{case}: {int((~finite).sum())} selected non-finite rows")
        if (selected[["rmsd_state1", "rmsd_state2"]] < 0).any().any():
            raise ValueError(f"{case}: negative RMSD value")

        af3_count = int((selected["method"] == "alphafold3").sum())
        if af3_count != 50:
            raise ValueError(f"{case}: expected 50 AlphaFold3 rows, got {af3_count}")

        if case == "GB98":
            selected, selection_ledger = select_gb98_seed_subset(selected)
        else:
            for method in TARGET_METHODS:
                count = int((selected["method"] == method).sum())
                if count != 40:
                    raise ValueError(f"{case} {method}: expected 40 rows, got {count}")

        input_rows.append(
            {
                "case": case,
                "source_file": str(source_path.relative_to(REPO)),
                "source_size_bytes": source_path.stat().st_size,
                "source_sha256": sha256_file(source_path),
                "source_rows_all_methods": len(source),
                "selected_rows_before_gb98_seed_filter": before,
                "final_plotted_rows": len(selected),
                "alphafold3_rows": af3_count,
            }
        )
        per_case.append(selected)

    if selection_ledger is None:
        raise RuntimeError("GB98 selection ledger was not created")
    points = pd.concat(per_case, ignore_index=True)
    case_order = {value: index for index, value in enumerate(CASES)}
    method_order = {value: index for index, value in enumerate(METHODS)}
    points["_case_order"] = points["case"].map(case_order)
    points["_method_order"] = points["method"].map(method_order)
    points = points.sort_values(
        ["_case_order", "_method_order", "structure_id"], kind="stable"
    ).drop(columns=["_case_order", "_method_order"])

    if len(points) != 145_172:
        raise ValueError(f"Expected 145,172 final points, got {len(points):,}")
    for method in TARGET_METHODS:
        if int((points["method"] == method).sum()) != 560:
            raise ValueError(f"Expected 560 total {method} points")
    return points, selection_ledger, pd.DataFrame(input_rows)


def render_figure(
    points: pd.DataFrame,
    cutoffs: dict[str, float],
    output_dir: Path,
) -> tuple[pd.DataFrame, Path, Path, dict[str, float]]:
    """Render with exact cutoffs internally and x.xx labels throughout."""

    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "axes.linewidth": 0.4,
        }
    )
    fig = plt.figure(figsize=(8.5, 13.0), facecolor="white")
    n_rows, n_cols = len(CASES), len(METHODS)
    left, right, top, bottom = 0.245, 0.988, 0.935, 0.055
    grid = GridSpec(
        n_rows,
        n_cols,
        figure=fig,
        left=left,
        right=right,
        top=top,
        bottom=bottom,
        wspace=0.10,
        hspace=0.18,
    )
    row_height = (top - bottom) / n_rows
    col_width = (right - left) / n_cols

    case_limits: dict[str, float] = {}
    for case in CASES:
        values = points.loc[
            points["case"] == case, ["rmsd_state1", "rmsd_state2"]
        ].to_numpy(float)
        case_limits[case] = nice_full_range_limit(float(values.max()))

    for column, method in enumerate(METHODS):
        fig.text(
            left + (column + 0.5) * col_width,
            top + 0.012,
            METHOD_LABELS[method],
            ha="center",
            va="bottom",
            fontsize=7.0,
            fontweight="bold",
            color=METHOD_COLORS[method],
            linespacing=1.0,
        )

    count_rows: list[dict[str, object]] = []
    for row, case in enumerate(CASES):
        case_points = points[points["case"] == case]
        axis_max = case_limits[case]
        cutoff = float(cutoffs[case])
        state1, state2 = display_state_names(case)
        y_center = top - (row + 0.5) * row_height
        fig.text(
            0.040,
            y_center + 0.012,
            DISPLAY_CASE_LABELS.get(case, case),
            ha="left",
            va="center",
            fontsize=8.6,
            fontweight="bold",
        )
        fig.text(
            0.040,
            y_center - 0.007,
            f"x (State 1): {state1}\ny (State 2): {state2}",
            ha="left",
            va="center",
            fontsize=5.6,
            style="italic",
            color="#444444",
            linespacing=1.15,
        )
        fig.text(
            0.040,
            y_center - 0.025,
            f"recovery cutoff: {cutoff:.2f} Å",
            ha="left",
            va="center",
            fontsize=5.4,
            color="#B22222",
        )

        for column, method in enumerate(METHODS):
            axes = fig.add_subplot(grid[row, column])
            subset = case_points[case_points["method"] == method]
            targeted = method.startswith("af_claseq_pure_")
            axes.scatter(
                subset["rmsd_state1"],
                subset["rmsd_state2"],
                marker="o",
                s=8.0 if targeted else 1.4,
                alpha=0.8 if targeted else 0.5,
                color=METHOD_COLORS[method],
                edgecolors="none",
                zorder=3,
            )
            axes.plot(
                [0, axis_max],
                [0, axis_max],
                "k--",
                alpha=0.3,
                linewidth=0.4,
                zorder=1,
            )
            axes.axvline(
                cutoff,
                color="#B22222",
                linestyle="--",
                alpha=0.75,
                linewidth=0.5,
                zorder=2,
            )
            axes.axhline(
                cutoff,
                color="#B22222",
                linestyle="--",
                alpha=0.75,
                linewidth=0.5,
                zorder=2,
            )
            axes.set_xlim(0, axis_max)
            axes.set_ylim(0, axis_max)
            axes.set_aspect("equal", adjustable="box")
            ticks = [0.0, axis_max / 2.0, axis_max]
            axes.xaxis.set_major_locator(FixedLocator(ticks))
            axes.yaxis.set_major_locator(FixedLocator(ticks))
            # Avoid duplicated boundary numbers between adjacent bottom-row
            # panels: first shows 0+mid, interiors show mid, last shows mid+max.
            def format_x_tick(value: float, _position: int, *, col: int = column) -> str:
                at_zero = np.isclose(value, 0.0)
                at_max = np.isclose(value, axis_max)
                if col == 0 and at_max:
                    return ""
                if 0 < col < n_cols - 1 and (at_zero or at_max):
                    return ""
                if col == n_cols - 1 and at_zero:
                    return ""
                return f"{value:.2f}"

            axes.xaxis.set_major_formatter(FuncFormatter(format_x_tick))
            axes.yaxis.set_major_formatter(FormatStrFormatter("%.2f"))
            if row != n_rows - 1:
                axes.tick_params(axis="x", labelbottom=False)
            if column != 0:
                axes.tick_params(axis="y", labelleft=False)
            axes.tick_params(
                axis="both", labelsize=4.2, length=1.8, width=0.3, pad=0.8
            )
            for spine in axes.spines.values():
                spine.set_linewidth(0.4)
                spine.set_color("#555555")
            axes.text(
                0.96,
                0.94,
                f"n={len(subset):,}",
                transform=axes.transAxes,
                ha="right",
                va="top",
                fontsize=4.6,
                color="#222222",
                bbox={
                    "boxstyle": "round,pad=0.10",
                    "facecolor": "white",
                    "edgecolor": "none",
                    "alpha": 0.72,
                },
                zorder=4,
            )

            values = subset[["rmsd_state1", "rmsd_state2"]].to_numpy(float)
            outside = int(((values < 0) | (values > axis_max)).any(axis=1).sum())
            count_rows.append(
                {
                    "case": case,
                    "method": method,
                    "plotted_n": len(subset),
                    "axis_max_A": axis_max,
                    "data_max_A": float(values.max()),
                    "coordinates_outside_axes": outside,
                    "cutoff_exact_A": cutoff,
                    "cutoff_display_A": f"{cutoff:.2f}",
                }
            )

    fig.text(
        (left + right) / 2,
        0.022,
        "Cα-RMSD → state 1 reference (Å)",
        ha="center",
        va="center",
        fontsize=10.0,
    )
    fig.text(
        0.012,
        (top + bottom) / 2,
        "Cα-RMSD → state 2 reference (Å)",
        ha="center",
        va="center",
        rotation=90,
        fontsize=10.0,
    )
    fig.suptitle(
        "Conformational landscape: 7 methods × 14 benchmark cases",
        fontsize=11.2,
        fontweight="bold",
        y=0.986,
    )
    fig.text(
        (left + right) / 2,
        0.007,
        (
            "All finite points shown; GB98 AF-ClaSeq uses the predefined seed set 0–7 "
            "for both targeted ensembles (5 models × 8 seeds)."
        ),
        ha="center",
        va="bottom",
        fontsize=5.7,
        color="#333333",
    )

    output_dir.mkdir(parents=True, exist_ok=True)
    pdf_path = output_dir / "conformational_landscape_final_8seed.pdf"
    png_path = output_dir / "conformational_landscape_final_8seed_600dpi.png"
    fig.savefig(
        pdf_path,
        facecolor="white",
        metadata={
            "Title": "Conformational landscape: 7 methods x 14 benchmark cases",
            "Subject": "Final combined plot with GB98 AF-ClaSeq seeds 0-7",
            "Creator": Path(__file__).name,
        },
    )
    fig.savefig(
        png_path,
        dpi=600,
        facecolor="white",
        transparent=False,
        pil_kwargs={"compress_level": 6},
    )
    plt.close(fig)
    return pd.DataFrame(count_rows), pdf_path, png_path, case_limits


def write_package(
    output_dir: Path,
    points: pd.DataFrame,
    ledger: pd.DataFrame,
    inputs: pd.DataFrame,
    panel_counts: pd.DataFrame,
    cutoffs: dict[str, float],
    case_limits: dict[str, float],
    pdf_path: Path,
    png_path: Path,
) -> None:
    point_path = output_dir / "conformational_landscape_plotted_points.csv.gz"
    ledger_path = output_dir / "gb98_seed_0_7_selection_ledger.tsv"
    input_path = output_dir / "release_input_freeze.tsv"
    counts_path = output_dir / "panel_point_counts.tsv"
    points.to_csv(
        point_path,
        index=False,
        float_format="%.15g",
        compression={"method": "gzip", "compresslevel": 9, "mtime": 0},
    )
    ledger.to_csv(ledger_path, sep="\t", index=False, float_format="%.15g")
    inputs.to_csv(input_path, sep="\t", index=False)
    panel_counts.to_csv(counts_path, sep="\t", index=False, float_format="%.15g")

    selected_ledger = ledger[ledger["selected"]]
    selection_summary = {}
    for method in TARGET_METHODS:
        subset = selected_ledger[selected_ledger["method"] == method]
        selection_summary[method] = {
            "selected_n": int(len(subset)),
            "models": sorted(int(value) for value in subset["model"].unique()),
            "seeds": sorted(int(value) for value in subset["seed"].unique()),
            "unique_model_seed_pairs": int(
                subset[["model", "seed"]].drop_duplicates().shape[0]
            ),
            "unique_coordinate_hashes": int(subset["pdb_sha256"].nunique()),
        }

    clipped = int(panel_counts["coordinates_outside_axes"].sum())
    if clipped != 0:
        raise RuntimeError(f"Figure has {clipped} coordinates outside axes")
    if int(ledger["selected"].sum()) != 80:
        raise RuntimeError("GB98 ledger does not select exactly 80 rows")

    source_state_label_map = {
        case: {"state1": state_names(case)[0], "state2": state_names(case)[1]}
        for case in CASES
    }
    display_state_label_map = {
        case: {
            "state1": display_state_names(case)[0],
            "state2": display_state_names(case)[1],
        }
        for case in CASES
    }
    method_totals = points.groupby("method", sort=False).size().to_dict()
    case_totals = points.groupby("case", sort=False).size().to_dict()
    artifact_hashes = {
        "build_script": sha256_file(Path(__file__)),
        "plotted_points": sha256_file(point_path),
        "gb98_selection_ledger": sha256_file(ledger_path),
        "release_input_freeze": sha256_file(input_path),
        "panel_point_counts": sha256_file(counts_path),
        "pdf": sha256_file(pdf_path),
        "png_600dpi": sha256_file(png_path),
    }
    audit = {
        "status": "PASS",
        "source_results_modified": False,
        "plotted_points": int(len(points)),
        "finite_plotted_points": int(
            np.isfinite(points[["rmsd_state1", "rmsd_state2"]].to_numpy()).all(axis=1).sum()
        ),
        "coordinates_outside_axes": clipped,
        "gb98_seed_selection": {
            "basis": (
                "Seeds 0-7 are the predefined eight-seed set used by all other "
                "AF-ClaSeq benchmark targeted ensembles."
            ),
            "identical_seed_set_for_both_targets": True,
            "selected_seeds": list(SELECTED_GB98_SEEDS),
            "per_target": selection_summary,
        },
        "alphafold3_rows_per_case": {
            case: int(
                len(points[(points["case"] == case) & (points["method"] == "alphafold3")])
            )
            for case in CASES
        },
        "method_order": METHODS,
        "method_colors": METHOD_COLORS,
        "source_state_labels": source_state_label_map,
        "displayed_state_labels": display_state_label_map,
        "display_only_state_label_adjustment": (
            "PDB accession codes are omitted from the displayed MurJ and pfMATE "
            "labels; source/config strings are unchanged."
        ),
        "cutoff_lines_use_exact_A": cutoffs,
        "display_precision": "All displayed RMSD axis ticks and recovery cutoffs use x.xx A.",
        "method_totals": {key: int(value) for key, value in method_totals.items()},
        "case_totals": {key: int(value) for key, value in case_totals.items()},
        "case_axis_max_A": case_limits,
        "artifacts_sha256": artifact_hashes,
    }
    audit_json = output_dir / "figure_audit.json"
    audit_json.write_text(json.dumps(audit, indent=2, ensure_ascii=False) + "\n")

    pivot = panel_counts.pivot(index="case", columns="method", values="plotted_n")
    pivot = pivot.reindex(index=CASES, columns=METHODS)
    lines = [
        "# Final combined-figure audit",
        "",
        "**Status: PASS.** The figure contains 145,172 finite plotted structures and zero points are outside the axes.",
        "",
        "- GB98 uses seeds **0–7** for both AF-ClaSeq targeted ensembles.",
        "- Each GB98 target has a complete **5 models × 8 seeds = 40 unique structures** grid.",
        "- Seeds 0–7 are the same predefined eight-seed set used by every other benchmark case.",
        "- AlphaFold3 contributes exactly **50 structures per case**.",
        "- Source/config state strings remain unchanged; the displayed MurJ and pfMATE labels omit only their parenthetical PDB accession codes, as requested.",
        "- Method ordering and colors exactly match the originally supplied figure.",
        "- Exact cutoffs position the dashed lines; labels and visible RMSD ticks are formatted to two decimals.",
        "",
        "## Per-panel counts",
        "",
        "| Case | BioEmu | AlphaFlow | Cfold | SPEACH_AF | AlphaFold3 | AF_Cluster | AF-ClaSeq State 1 | AF-ClaSeq State 2 | Total | Axis max (Å) |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for case in CASES:
        values = [int(pivot.loc[case, method]) for method in METHODS]
        lines.append(
            f"| {case} | "
            + " | ".join(f"{value:,}" for value in values)
            + f" | {sum(values):,} | {case_limits[case]:.2f} |"
        )
    lines.extend(
        [
            "",
            "## Reproducibility files",
            "",
            "- `conformational_landscape_plotted_points.csv.gz`: exact point-data freeze.",
            "- `gb98_seed_0_7_selection_ledger.tsv`: every GB98 candidate and its selection decision.",
            "- `release_input_freeze.tsv`: hashes and counts for all 14 source RMSD tables.",
            "- `panel_point_counts.tsv`: panel counts, exact cutoffs, full-range axes, and clipping checks.",
            "- `figure_audit.json`: machine-readable audit and artifact hashes.",
            "- `build_final_8seed_figure.py`: executable builder for the complete package.",
            "",
        ]
    )
    (output_dir / "figure_audit.md").write_text("\n".join(lines))

    caption = (
        "# Proposed supplementary-figure legend\n\n"
        "**Conformational landscape: 7 methods × 14 benchmark cases.** "
        "Each point represents one finite scored structure, plotted by Cα RMSD to the "
        "State 1 reference on the x axis and the State 2 reference on the y axis. "
        "State wording is retained; parenthetical PDB accession codes are omitted from the "
        "displayed MurJ and pfMATE labels. Within each "
        "benchmark row, all panels use the same full-range square axes, and no observations "
        "are clipped. Red dashed lines mark the case-specific recovery cutoff "
        "τ = min(5 Å, D₁₂/2), applied at its exact value and displayed to two decimal places; "
        "the gray dashed diagonal denotes equal RMSD to the two references. Visible RMSD tick "
        "values are displayed to two decimal places. Panel labels report the plotted sample "
        "count n. AF-ClaSeq Pure State 1 and Pure State 2 are separate targeted ensembles. "
        "For GB98, both targeted ensembles use the predefined seeds 0–7 used by the other "
        "benchmark cases, producing 5 models × 8 seeds = 40 unique structures per target. "
        "AlphaFold3 contains 50 configured structures per case (10 seeds × 5 diffusion samples), "
        "excluding unseeded convenience copies.\n"
    )
    (output_dir / "figure_caption.md").write_text(caption)

    checksums = [
        f"{sha256_file(path)}  {path.name}"
        for path in (
            Path(__file__),
            point_path,
            ledger_path,
            input_path,
            counts_path,
            pdf_path,
            png_path,
            audit_json,
            output_dir / "figure_audit.md",
            output_dir / "figure_caption.md",
        )
    ]
    (output_dir / "SHA256SUMS").write_text("\n".join(checksums) + "\n")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=DEFAULT_OUTPUT,
        help=f"output directory (default: {DEFAULT_OUTPUT})",
    )
    args = parser.parse_args()
    with (CONFIGS / "recovery_cutoffs.yaml").open() as handle:
        cutoffs = {
            key: float(value)
            for key, value in yaml.safe_load(handle)["cutoffs"].items()
        }
    if set(cutoffs) != set(CASES):
        raise ValueError("Cutoff cases do not match the plotted cases")

    points, ledger, inputs = load_points()
    panel_counts, pdf_path, png_path, case_limits = render_figure(
        points, cutoffs, args.output_dir
    )
    write_package(
        args.output_dir,
        points,
        ledger,
        inputs,
        panel_counts,
        cutoffs,
        case_limits,
        pdf_path,
        png_path,
    )
    print("PASS: 145,172 finite points; zero coordinates outside axes")
    print("GB98: seeds 0-7, 5 models x 8 seeds = 40 unique structures per target")
    print(f"PDF: {pdf_path}")
    print(f"PNG: {png_path}")
    print(f"Audit: {args.output_dir / 'figure_audit.md'}")


if __name__ == "__main__":
    main()
