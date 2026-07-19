#!/usr/bin/env python3
"""Build cross-case Rama comparison tables.

For each case, aggregates per-structure Rama scores from results/<case>/rama_scores.csv
into mean values per method, then writes:
  results/all_combined/rama_comparison.md   (3 wide tables + mean summary)
  results/all_combined/rama_comparison.csv  (long format)

Methods included: AF-ClaSeq pure-S1, AF-ClaSeq pure-S2, BioEmu, AlphaFlow,
Cfold, SPEACH_AF, AlphaFold3, and AF-Cluster. The AF-ClaSeq landscape series is
excluded because the publication comparison uses the two pure-state ensembles.
"""

from pathlib import Path

import numpy as np
import pandas as pd


BENCHMARK_ROOT = Path(__file__).resolve().parents[1]
RESULTS_DIR = BENCHMARK_ROOT / "results"
OUT_DIR = RESULTS_DIR / "all_combined"

CASES = [
    "ABL1", "AtaR", "CALM_BOVIN", "GB98", "GLP1R", "HRAS",
    "KAD_ECOLI", "KaiB", "MurJ", "PPAC", "RfaH", "T1214", "XCL1",
    "pfMATE",
]

METHODS = [
    "af_claseq_pure_s1",
    "af_claseq_pure_s2",
    "bioemu",
    "alphaflow",
    "cfold",
    "speach_af",
    "alphafold3",
    "af_cluster",
]

METHOD_LABELS = {
    "af_claseq_pure_s1": "AF-ClaSeq pure-S1",
    "af_claseq_pure_s2": "AF-ClaSeq pure-S2",
    "bioemu": "BioEmu",
    "alphaflow": "AlphaFlow",
    "cfold": "Cfold",
    "speach_af": "SPEACH_AF",
    "alphafold3": "AlphaFold3",
    "af_cluster": "AF-Cluster",
}


def aggregate():
    rows = []
    for case in CASES:
        csv = RESULTS_DIR / case / "rama_scores.csv"
        df = pd.read_csv(csv)
        for method in METHODS:
            sub = df[df["method"] == method]
            if sub.empty:
                rows.append({
                    "case": case,
                    "method": method,
                    "n_structures": 0,
                    "rama_favored": np.nan,
                    "rama_outliers": np.nan,
                    "rama_z_abs": np.nan,
                })
                continue
            rama_z = sub["rama_z_whole"].dropna()
            rows.append({
                "case": case,
                "method": method,
                "n_structures": len(sub),
                "rama_favored": sub["rama_favored"].mean(),
                "rama_outliers": sub["rama_outliers"].mean(),
                "rama_z_abs": rama_z.abs().mean() if not rama_z.empty else np.nan,
            })
    return pd.DataFrame(rows)


def to_wide(long_df, value_col, fmt):
    pivot = long_df.pivot(index="case", columns="method", values=value_col)
    pivot = pivot.reindex(index=CASES, columns=METHODS)
    pivot.columns = [METHOD_LABELS[m] for m in pivot.columns]
    pivot.index.name = "Case"
    return pivot.applymap(lambda v: "—" if pd.isna(v) else fmt.format(v))


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    long_df = aggregate()

    # Per-case CSV (long format, raw numeric)
    csv_path = OUT_DIR / "rama_comparison.csv"
    long_df.to_csv(csv_path, index=False, float_format="%.4f")

    z_abs = to_wide(long_df, "rama_z_abs", "{:.2f}")
    outliers = to_wide(long_df, "rama_outliers", "{:.2f}")
    favored = to_wide(long_df, "rama_favored", "{:.2f}")

    means = (
        long_df.groupby("method")[["rama_favored", "rama_outliers", "rama_z_abs"]]
        .mean()
        .reindex(METHODS)
    )
    means.index = [METHOD_LABELS[m] for m in means.index]
    means.index.name = "Method"
    means_table = pd.DataFrame({
        "|Rama-Z|": means["rama_z_abs"].map("{:.2f}".format),
        "Outlier %": means["rama_outliers"].map("{:.2f}".format),
        "Favored %": means["rama_favored"].map("{:.2f}".format),
    })

    md_path = OUT_DIR / "rama_comparison.md"
    with md_path.open("w", encoding="utf-8") as f:
        f.write("# Ramachandran Comparison Across All Cases\n\n")
        f.write(
            "Per-case mean Ramachandran metrics for each method "
            "(structures averaged within each case). "
            "AF-ClaSeq is represented by its two pure-sequence states only.\n\n"
        )

        f.write("## |Rama-Z (Whole)| — closer to 0 = better\n\n")
        f.write(z_abs.to_markdown())
        f.write("\n\n")

        f.write("## Rama Outliers (%) — lower = better\n\n")
        f.write(outliers.to_markdown())
        f.write("\n\n")

        f.write("## Rama Favored (%) — higher = better\n\n")
        f.write(favored.to_markdown())
        f.write("\n\n")

        f.write(f"## Mean Across All {len(CASES)} Cases\n\n")
        f.write(means_table.to_markdown())
        f.write("\n")

    print(f"Saved: {md_path}")
    print(f"Saved: {csv_path}")


if __name__ == "__main__":
    main()
