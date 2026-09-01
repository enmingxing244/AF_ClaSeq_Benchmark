#!/usr/bin/env python3
"""Build the RMSD-recovery and hit-filtered Rama-Z benchmark tables.

The workflow has three subcommands so BioEmu trajectory extraction can run in
the mdtraj environment while Rama-Z runs in the CCTBX environment:

  prepare-case  resolve exact structures, apply revised RMSDs, and join cached Rama data
  score-case    calculate Rama-Z only for passing structures missing cached values
  aggregate     write reviewer-facing method/series tables and a hit-level audit file
"""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import os
from pathlib import Path
import re
import sys

import numpy as np
import pandas as pd
import yaml


REPO = Path(__file__).resolve().parents[1]
RESULTS = REPO / "results"
DEFAULT_PROVENANCE_ROOT = (
    REPO / "run_records/organization_2026-07-18/identifier_migration"
)

CASES = [
    "KAD_ECOLI", "ABL1", "GLP1R", "KaiB", "GB98", "AtaR", "HRAS",
    "PPAC", "CALM_BOVIN", "RfaH", "XCL1", "T1214", "MurJ", "pfMATE",
]
SERIES = [
    "bioemu", "alphaflow", "cfold", "speach_af", "alphafold3",
    "af_cluster", "af_claseq_pure_s1", "af_claseq_pure_s2",
]
SERIES_LABELS = {
    "bioemu": "BioEmu",
    "alphaflow": "AlphaFlow",
    "cfold": "Cfold",
    "speach_af": "SPEACH_AF",
    "alphafold3": "AlphaFold3",
    "af_cluster": "AF_Cluster",
    "af_claseq_pure_s1": "AF-ClaSeq Pure State 1",
    "af_claseq_pure_s2": "AF-ClaSeq Pure State 2",
}
METHOD_ORDER = [
    "bioemu", "alphaflow", "cfold", "speach_af", "alphafold3",
    "af_cluster", "af_claseq",
]
METHOD_LABELS = {
    "bioemu": "BioEmu",
    "alphaflow": "AlphaFlow",
    "cfold": "Cfold",
    "speach_af": "SPEACH_AF",
    "alphafold3": "AlphaFold3",
    "af_cluster": "AF_Cluster",
    "af_claseq": "AF-ClaSeq",
}
REVISED_RMSD_CASES = {"AtaR", "GB98", "RfaH"}
RMSD_COLUMNS = ["rmsd_state1", "rmsd_state2"]


def read_yaml(path: Path) -> dict:
    with path.open() as handle:
        return yaml.safe_load(handle)


def load_cutoffs() -> dict[str, float]:
    data = read_yaml(REPO / "configs/recovery_cutoffs.yaml")
    return {case: float(value) for case, value in data["cutoffs"].items()}


def source_id(path: str, method: str, fallback: str = "") -> str:
    text = str(path)
    if text.startswith("UNRESOLVED:") or not text:
        return fallback
    if method == "bioemu":
        match = re.search(r"#frame=(\d+)", text)
        if not match:
            match = re.search(r"(?:bioemu_)?frame_(\d+)\.pdb$", os.path.basename(text))
        if match:
            return f"frame_{int(match.group(1)):05d}.pdb"
    return os.path.basename(text)


def load_provenance(case: str, provenance_root: Path) -> pd.DataFrame:
    """Join public RMSD metrics to the ignored path-level source manifest."""

    manifest_path = provenance_root / case / "rmsd_structure_manifest.csv"
    if not manifest_path.is_file():
        raise FileNotFoundError(
            f"{case}: private provenance manifest not found: {manifest_path}"
        )
    manifest = pd.read_csv(manifest_path)
    required = {"method", "structure_id", "pdb"}
    if not required.issubset(manifest.columns):
        raise RuntimeError(f"{case}: malformed private provenance manifest")
    manifest = manifest[manifest["method"].isin(SERIES)].copy()
    if manifest.duplicated(["method", "structure_id"]).any():
        raise RuntimeError(f"{case}: duplicate private provenance identifiers")

    published = pd.read_csv(RESULTS / case / "rmsd_scores.csv")
    published = published[published["method"].isin(SERIES)].copy()
    frame = published.merge(
        manifest[["method", "structure_id", "pdb"]],
        on=["method", "structure_id"],
        how="left",
        validate="one_to_one",
    )
    if frame["pdb"].isna().any():
        raise RuntimeError(f"{case}: public RMSD rows lack private source provenance")
    frame["source_id"] = [
        source_id(path, method, structure_id)
        for path, method, structure_id in zip(
            frame["pdb"], frame["method"], frame["structure_id"]
        )
    ]
    frame = frame.rename(columns={"pdb": "actual_path"})
    return frame


def load_existing_rama(case: str) -> pd.DataFrame:
    path = RESULTS / case / "rama_scores.csv"
    columns = [
        "method", "structure_id", "rama_z_whole", "rama_favored", "rama_outliers",
    ]
    if not path.exists():
        return pd.DataFrame(columns=columns)
    frame = pd.read_csv(path)
    frame = frame[frame["method"].isin(SERIES)].copy()
    duplicated = frame.duplicated(["method", "structure_id"], keep=False)
    if duplicated.any():
        duplicate_keys = frame.loc[
            duplicated, ["method", "structure_id"]
        ].drop_duplicates()
        raise RuntimeError(f"{case}: duplicate Rama keys:\n{duplicate_keys}")
    return frame[columns]


def extract_bioemu(case_frame: pd.DataFrame, work_dir: Path) -> dict[str, str]:
    sys.path.insert(0, str(REPO / "scripts"))
    from compute_rmsd import stream_bioemu_xtc
    from structure_ids import stable_structure_id

    bio = case_frame[case_frame["method"] == "bioemu"]
    if bio.empty:
        return {}
    xtc_path = str(bio["actual_path"].iloc[0]).split("#frame=")[0]
    topology_path = str(Path(xtc_path).with_name("topology.pdb"))
    out_dir = work_dir / "bioemu_pdbs"
    out_dir.mkdir(parents=True, exist_ok=True)
    pdbs = stream_bioemu_xtc(xtc_path, topology_path, str(out_dir))
    mapping = {stable_structure_id("bioemu", path): path for path in pdbs}
    expected = set(bio["structure_id"])
    if set(mapping) != expected:
        missing = sorted(expected.difference(mapping))[:10]
        extra = sorted(set(mapping).difference(expected))[:10]
        raise RuntimeError(
            f"BioEmu frame mismatch: expected={len(expected)}, extracted={len(mapping)}, "
            f"missing={missing}, extra={extra}"
        )
    return mapping


def recompute_revised_rmsds(
    case: str,
    frame: pd.DataFrame,
    bio_paths: dict[str, str],
    workers: int,
) -> pd.DataFrame:
    sys.path.insert(0, str(REPO / "scripts"))
    from compute_rmsd import _get_ref_config, _parallel_compute

    cfg = read_yaml(REPO / "configs/per_case" / f"{case}.yaml")
    (ref1_path, ref1_chain, sup1, rmsd1,
     target_sup1, target_rmsd1) = _get_ref_config(cfg, "state1")
    (ref2_path, ref2_chain, sup2, rmsd2,
     target_sup2, target_rmsd2) = _get_ref_config(cfg, "state2")

    tasks = []
    for row in frame.itertuples(index=False):
        path = bio_paths[row.structure_id] if row.method == "bioemu" else row.actual_path
        if not os.path.isfile(path):
            raise FileNotFoundError(f"{case}: source PDB not found: {path}")
        tasks.append((
            path,
            ref1_path,
            ref2_path,
            sup1,
            rmsd1,
            sup2,
            rmsd2,
            ref1_chain,
            ref2_chain,
            "A",
            target_sup1,
            target_rmsd1,
            target_sup2,
            target_rmsd2,
            row.method,
            row.structure_id,
        ))

    results = pd.DataFrame(_parallel_compute(tasks, workers))
    results = results.rename(columns={"pdb": "resolved_path"})
    metadata = frame[["method", "source_id", "structure_id", "actual_path"]]
    if metadata.duplicated(["method", "structure_id"]).any():
        raise RuntimeError(f"{case}: duplicate provenance keys")
    results = results.merge(
        metadata,
        on=["method", "structure_id"],
        how="left",
        validate="one_to_one",
    )
    if results["actual_path"].isna().any():
        raise RuntimeError(f"{case}: recomputed RMSD rows failed provenance matching")
    is_bio = results["method"] == "bioemu"
    results.loc[is_bio, "actual_path"] = results.loc[is_bio, "resolved_path"]
    return results.drop(columns=["resolved_path"])


def validate_against_published(case: str, frame: pd.DataFrame) -> None:
    published = pd.read_csv(RESULTS / case / "rmsd_scores.csv")
    published = published[published["method"].isin(SERIES)]
    for method in SERIES:
        observed = frame[frame["method"] == method]
        expected = published[published["method"] == method]
        if len(observed) != len(expected):
            raise RuntimeError(
                f"{case}/{method}: row count changed ({len(observed)} vs {len(expected)})"
            )
        for column in RMSD_COLUMNS:
            a = np.sort(observed[column].to_numpy(dtype=float))
            b = np.sort(expected[column].to_numpy(dtype=float))
            if not np.allclose(a, b, rtol=0, atol=1e-5, equal_nan=True):
                raise RuntimeError(f"{case}/{method}: {column} does not match published values")


def prepare_case(
    case: str,
    work_dir: Path,
    workers: int,
    provenance_root: Path = DEFAULT_PROVENANCE_ROOT,
) -> None:
    work_dir.mkdir(parents=True, exist_ok=True)
    cutoff = load_cutoffs()[case]
    frame = load_provenance(case, provenance_root)
    existing_rama = load_existing_rama(case)

    frame = frame.merge(
        existing_rama,
        on=["method", "structure_id"],
        how="left",
        validate="one_to_one",
    )
    frame["rama_source"] = np.where(frame["rama_z_whole"].notna(), "existing", "")
    frame["passes_state1"] = frame["rmsd_state1"] <= cutoff
    frame["passes_state2"] = frame["rmsd_state2"] <= cutoff

    missing_bio_hits = (
        (frame["method"] == "bioemu")
        & (frame["passes_state1"] | frame["passes_state2"])
        & frame["rama_z_whole"].isna()
    ).any()
    bio_paths = {}
    if missing_bio_hits:
        bio_paths = extract_bioemu(frame, work_dir)

    if bio_paths:
        is_bio = frame["method"] == "bioemu"
        frame.loc[is_bio, "actual_path"] = frame.loc[
            is_bio, "structure_id"
        ].map(bio_paths)

    unresolved = frame["actual_path"].astype(str).str.startswith("UNRESOLVED:")
    frame.loc[unresolved, "actual_path"] = ""
    frame["case"] = case
    frame["cutoff_A"] = cutoff
    validate_against_published(case, frame)

    manifest = work_dir / "manifest.csv"
    frame.to_csv(manifest, index=False)
    pass_union = frame["passes_state1"] | frame["passes_state2"]
    missing = pass_union & frame["rama_z_whole"].isna()
    print(
        f"PREPARED {case}: N={len(frame)}, hits={int(pass_union.sum())}, "
        f"Rama to compute={int((missing & frame['actual_path'].astype(bool)).sum())}, "
        f"unresolved hits={int((missing & ~frame['actual_path'].astype(bool)).sum())}",
        flush=True,
    )


def _rama_worker(task: tuple[int, str]) -> tuple[int, dict | None]:
    index, path = task
    from compute_rama_z import compute_rama_cctbx
    return index, compute_rama_cctbx(path)


def score_case(case: str, work_dir: Path, workers: int) -> None:
    sys.path.insert(0, str(REPO / "scripts"))
    manifest = work_dir / "manifest.csv"
    frame = pd.read_csv(manifest, keep_default_na=True)
    frame["actual_path"] = frame["actual_path"].fillna("")
    frame["rama_source"] = frame["rama_source"].fillna("").astype(str)
    pass_union = frame["passes_state1"] | frame["passes_state2"]
    need = pass_union & frame["rama_z_whole"].isna() & frame["actual_path"].astype(bool)
    tasks = [(int(index), path) for index, path in frame.loc[need, "actual_path"].items()]

    if tasks:
        print(f"{case}: calculating Rama-Z for {len(tasks)} passing structures", flush=True)
        with ProcessPoolExecutor(max_workers=workers) as pool:
            futures = {pool.submit(_rama_worker, task): task for task in tasks}
            for completed, future in enumerate(as_completed(futures), start=1):
                index, result = future.result()
                if result is not None:
                    for column in ["rama_z_whole", "rama_favored", "rama_outliers"]:
                        frame.at[index, column] = result[column]
                    frame.at[index, "rama_source"] = "recomputed"
                if completed % 100 == 0:
                    print(f"  {case}: Rama {completed}/{len(tasks)}", flush=True)

    missing = pass_union & frame["rama_z_whole"].isna()
    resolvable_missing = missing & frame["actual_path"].astype(bool)
    if resolvable_missing.any():
        failed = frame.loc[resolvable_missing, ["method", "source_id", "actual_path"]]
        raise RuntimeError(f"{case}: Rama-Z failed for passing structures:\n{failed.head(20)}")
    frame.loc[missing, "rama_source"] = "unavailable_source"
    out_path = work_dir / "scored.csv"
    frame.to_csv(out_path, index=False)
    print(
        f"SCORED {case}: complete hits={int((pass_union & frame['rama_z_whole'].notna()).sum())}, "
        f"unavailable hits={int(missing.sum())}",
        flush=True,
    )


def rama_metric(frame: pd.DataFrame, pass_column: str) -> tuple[float, str]:
    passing = frame[frame[pass_column]]
    if passing.empty:
        return 0.0, "no_hits"
    if passing["rama_z_whole"].isna().any():
        return np.nan, "unavailable_source"
    return float(passing["rama_z_whole"].abs().mean()), "complete"


def summarize_group(
    case: str,
    name: str,
    label: str,
    frame: pd.DataFrame,
    cutoff: float,
    state1_name: str,
    state2_name: str,
) -> dict:
    pass1 = int(frame["passes_state1"].sum())
    pass2 = int(frame["passes_state2"].sum())
    rama1, status1 = rama_metric(frame, "passes_state1")
    rama2, status2 = rama_metric(frame, "passes_state2")
    n = len(frame)
    return {
        "case": case,
        "entry": name,
        "display_name": label,
        "state1": state1_name,
        "state2": state2_name,
        "cutoff_A": cutoff,
        "n_generated": n,
        "state1_n_generated": n,
        "state2_n_generated": n,
        "best_rmsd_state1_A": frame["rmsd_state1"].min(),
        "state1_pass_n": pass1,
        "state1_success_rate_pct": 100.0 * pass1 / n,
        "state1_mean_abs_rama_z": rama1,
        "state1_rama_status": status1,
        "best_rmsd_state2_A": frame["rmsd_state2"].min(),
        "state2_pass_n": pass2,
        "state2_success_rate_pct": 100.0 * pass2 / n,
        "state2_mean_abs_rama_z": rama2,
        "state2_rama_status": status2,
        "both_states_recovered": "Yes" if pass1 > 0 and pass2 > 0 else "No",
    }


def state_denominator(table: pd.DataFrame, state: int) -> pd.Series:
    """Return the denominator used for a state's recovery calculation.

    Older by-series tables predate the explicit state-specific columns.  Their
    single ``n_generated`` value is valid for both states, so retaining this
    fallback lets us rebuild the corrected method table without recomputing any
    structure-level measurements.
    """
    column = f"state{state}_n_generated"
    if column in table.columns:
        return table[column].fillna(table["n_generated"])
    return table["n_generated"]


def build_method_table_from_series(series_table: pd.DataFrame) -> pd.DataFrame:
    """Build method rows while keeping AF-ClaSeq target ensembles separate.

    All conventional methods use one ensemble for both reference states.  For
    AF-ClaSeq, State 1 is evaluated only on the Pure State 1 ensemble and State
    2 only on the Pure State 2 ensemble.  Pooling the two targeted ensembles
    would halve a 40/40 targeted recovery to 40/80 and can also admit cross-hits
    into the wrong state's numerator and Rama-Z subset.
    """
    expected_pairs = {(case, series) for case in CASES for series in SERIES}
    observed_pairs = set(zip(series_table["case"], series_table["entry"]))
    if observed_pairs != expected_pairs or series_table.duplicated(["case", "entry"]).any():
        missing = sorted(expected_pairs - observed_pairs)
        extra = sorted(observed_pairs - expected_pairs)
        raise RuntimeError(
            "series table cannot be converted to method table; "
            f"missing={missing[:10]}, extra={extra[:10]}"
        )

    indexed = series_table.set_index(["case", "entry"], drop=False)
    rows: list[dict] = []
    for case in CASES:
        for method in METHOD_ORDER[:-1]:
            source = indexed.loc[(case, method)].to_dict()
            n = int(source["n_generated"])
            source.update({
                "entry": method,
                "display_name": METHOD_LABELS[method],
                "state1_n_generated": n,
                "state2_n_generated": n,
            })
            rows.append(source)

        pure_s1 = indexed.loc[(case, "af_claseq_pure_s1")]
        pure_s2 = indexed.loc[(case, "af_claseq_pure_s2")]
        for shared in ["state1", "state2"]:
            if str(pure_s1[shared]) != str(pure_s2[shared]):
                raise RuntimeError(f"{case}: AF-ClaSeq {shared} labels disagree")
        if not np.isclose(float(pure_s1["cutoff_A"]), float(pure_s2["cutoff_A"])):
            raise RuntimeError(f"{case}: AF-ClaSeq cutoffs disagree")

        n1 = int(pure_s1["n_generated"])
        n2 = int(pure_s2["n_generated"])
        pass1 = int(pure_s1["state1_pass_n"])
        pass2 = int(pure_s2["state2_pass_n"])
        rows.append({
            "case": case,
            "entry": "af_claseq",
            "display_name": METHOD_LABELS["af_claseq"],
            "state1": pure_s1["state1"],
            "state2": pure_s1["state2"],
            "cutoff_A": float(pure_s1["cutoff_A"]),
            # Retained as an audit total only; state-specific metrics never use it.
            "n_generated": n1 + n2,
            "state1_n_generated": n1,
            "state2_n_generated": n2,
            "best_rmsd_state1_A": pure_s1["best_rmsd_state1_A"],
            "state1_pass_n": pass1,
            "state1_success_rate_pct": 100.0 * pass1 / n1,
            "state1_mean_abs_rama_z": pure_s1["state1_mean_abs_rama_z"],
            "state1_rama_status": pure_s1["state1_rama_status"],
            "best_rmsd_state2_A": pure_s2["best_rmsd_state2_A"],
            "state2_pass_n": pass2,
            "state2_success_rate_pct": 100.0 * pass2 / n2,
            "state2_mean_abs_rama_z": pure_s2["state2_mean_abs_rama_z"],
            "state2_rama_status": pure_s2["state2_rama_status"],
            "both_states_recovered": "Yes" if pass1 > 0 and pass2 > 0 else "No",
        })

    table = pd.DataFrame(rows)
    preferred_columns = [
        "case", "entry", "display_name", "state1", "state2", "cutoff_A",
        "n_generated", "state1_n_generated", "state2_n_generated",
        "best_rmsd_state1_A", "state1_pass_n", "state1_success_rate_pct",
        "state1_mean_abs_rama_z", "state1_rama_status",
        "best_rmsd_state2_A", "state2_pass_n", "state2_success_rate_pct",
        "state2_mean_abs_rama_z", "state2_rama_status", "both_states_recovered",
    ]
    return table[preferred_columns]


def write_atomic_csv(frame: pd.DataFrame, path: Path) -> None:
    temporary = path.with_suffix(path.suffix + ".tmp")
    frame.to_csv(temporary, index=False, float_format="%.6f")
    os.replace(temporary, path)


def write_markdown(table: pd.DataFrame, path: Path) -> None:
    temporary = path.with_suffix(path.suffix + ".tmp")
    with temporary.open("w") as handle:
        handle.write("# Quantitative conformational-state recovery benchmark\n\n")
        handle.write(
            "Recovery uses the case-specific cutoff "
            "`tau = min(5.0 Å, D12/2)`. Success rate is the percentage of all "
            "structures in the indicated evaluation ensemble with Cα RMSD at or "
            "below that state's cutoff. AF-ClaSeq uses the Pure State 1 ensemble "
            "for State 1 and the Pure State 2 ensemble for State 2; these targeted "
            "denominators are not pooled. Rama values are the mean whole-structure "
            "`|Rama-Z|` among the structures passing that state's cutoff. A Rama "
            "value of `0.00` means that no structure passed; an em dash means that "
            "a passing structure exists but its original PDB is unavailable.\n\n"
        )
        for case in CASES:
            subset = table[table["case"] == case].copy()
            state1 = subset["state1"].iloc[0]
            state2 = subset["state2"].iloc[0]
            handle.write(f"## {case}\n\n")
            handle.write(f"State 1: {state1}; State 2: {state2}.\n\n")
            shown = pd.DataFrame({
                "Method": subset["display_name"],
                "Best S1 (Å)": subset["best_rmsd_state1_A"].map(lambda x: f"{x:.2f}"),
                "S1 recovery n/N (%)": subset.apply(
                    lambda row: (
                        f"{int(row['state1_pass_n'])}/{int(row.get('state1_n_generated', row['n_generated']))} "
                        f"({row['state1_success_rate_pct']:.2f})"
                    ),
                    axis=1,
                ),
                "S1 mean |Rama-Z|": subset["state1_mean_abs_rama_z"].map(
                    lambda x: "—" if pd.isna(x) else f"{x:.2f}"
                ),
                "Best S2 (Å)": subset["best_rmsd_state2_A"].map(lambda x: f"{x:.2f}"),
                "S2 recovery n/N (%)": subset.apply(
                    lambda row: (
                        f"{int(row['state2_pass_n'])}/{int(row.get('state2_n_generated', row['n_generated']))} "
                        f"({row['state2_success_rate_pct']:.2f})"
                    ),
                    axis=1,
                ),
                "S2 mean |Rama-Z|": subset["state2_mean_abs_rama_z"].map(
                    lambda x: "—" if pd.isna(x) else f"{x:.2f}"
                ),
                "Both recovered": subset["both_states_recovered"],
            })
            headers = [str(column).replace("|", "\\|") for column in shown.columns]
            handle.write("| " + " | ".join(headers) + " |\n")
            handle.write("| " + " | ".join("---" for _ in headers) + " |\n")
            for row in shown.itertuples(index=False, name=None):
                cells = [str(value).replace("|", "\\|") for value in row]
                handle.write("| " + " | ".join(cells) + " |\n")
            handle.write("\n\n")
    temporary.write_text(temporary.read_text().rstrip() + "\n")
    os.replace(temporary, path)


def write_publication_table(table: pd.DataFrame, output_dir: Path) -> None:
    def rama_display(row: pd.Series, state: int) -> str:
        status = row[f"state{state}_rama_status"]
        if status == "no_hits":
            return "0.00"
        if status == "unavailable_source":
            return "NA*"
        return f"{row[f'state{state}_mean_abs_rama_z']:.2f}"

    shown = pd.DataFrame({
        "System": table["case"],
        "Method": table["display_name"],
        "State 1": table["state1"],
        "State 2": table["state2"],
        "Cutoff (Å)": table["cutoff_A"].map(lambda x: f"{x:.3f}"),
        "State 1 recovered, n/N (%)": table.apply(
            lambda row: (
                f"{int(row['state1_pass_n'])}/"
                f"{int(row.get('state1_n_generated', row['n_generated']))} "
                f"({row['state1_success_rate_pct']:.2f})"
            ), axis=1
        ),
        "Best RMSD to state 1 (Å)": table["best_rmsd_state1_A"].map(lambda x: f"{x:.2f}"),
        "State 1 mean |Rama-Z|": table.apply(lambda row: rama_display(row, 1), axis=1),
        "State 2 recovered, n/N (%)": table.apply(
            lambda row: (
                f"{int(row['state2_pass_n'])}/"
                f"{int(row.get('state2_n_generated', row['n_generated']))} "
                f"({row['state2_success_rate_pct']:.2f})"
            ), axis=1
        ),
        "Best RMSD to state 2 (Å)": table["best_rmsd_state2_A"].map(lambda x: f"{x:.2f}"),
        "State 2 mean |Rama-Z|": table.apply(lambda row: rama_display(row, 2), axis=1),
        "Both states recovered": table["both_states_recovered"],
    })

    csv_path = output_dir / "recovery_benchmark_table.csv"
    temporary_csv = csv_path.with_suffix(csv_path.suffix + ".tmp")
    shown.to_csv(temporary_csv, index=False)
    os.replace(temporary_csv, csv_path)

    markdown_path = output_dir / "recovery_benchmark_table.md"
    temporary_markdown = markdown_path.with_suffix(markdown_path.suffix + ".tmp")
    with temporary_markdown.open("w") as handle:
        handle.write("# Quantitative conformational-state recovery benchmark\n\n")
        handle.write(
            "Each row represents one method–system combination. Recovery was defined as "
            "Cα RMSD ≤ `tau = min(5.0 Å, D12/2)`. Rama values are the mean "
            "whole-structure `|Rama-Z|` among structures recovered for the indicated "
            "state. Recovery is reported as `n/N (%)`; AF-ClaSeq State 1 and State 2 "
            "use their separate Pure State 1 and Pure State 2 ensemble denominators. "
            "A Rama value of `0.00` means no structure passed. `NA*` indicates "
            "that passing structures were identified but their original coordinate "
            "files were unavailable.\n\n"
        )
        headers = [str(column).replace("|", "\\|") for column in shown.columns]
        handle.write("| " + " | ".join(headers) + " |\n")
        handle.write("| " + " | ".join("---" for _ in headers) + " |\n")
        for row in shown.itertuples(index=False, name=None):
            cells = [str(value).replace("|", "\\|") for value in row]
            handle.write("| " + " | ".join(cells) + " |\n")
    os.replace(temporary_markdown, markdown_path)


def validate_summary_table(
    table: pd.DataFrame,
    expected_entries: list[str],
    table_name: str,
) -> list[str]:
    expected_pairs = {(case, entry) for case in CASES for entry in expected_entries}
    observed_pairs = set(zip(table["case"], table["entry"]))
    if observed_pairs != expected_pairs or len(table) != len(expected_pairs):
        missing = sorted(expected_pairs - observed_pairs)
        extra = sorted(observed_pairs - expected_pairs)
        raise RuntimeError(
            f"{table_name}: row-key mismatch; missing={missing[:10]}, extra={extra[:10]}"
        )
    if table.duplicated(["case", "entry"]).any():
        raise RuntimeError(f"{table_name}: duplicate case/entry rows")
    if (table["n_generated"] <= 0).any():
        raise RuntimeError(f"{table_name}: non-positive generated-structure count")

    lines = [f"{table_name}: {len(table)} rows; unique case/entry keys verified"]
    for state in [1, 2]:
        passes = table[f"state{state}_pass_n"]
        rates = table[f"state{state}_success_rate_pct"]
        rama = table[f"state{state}_mean_abs_rama_z"]
        status = table[f"state{state}_rama_status"]
        denominators = state_denominator(table, state)
        if (denominators <= 0).any():
            raise RuntimeError(f"{table_name}: non-positive state {state} denominator")
        if (passes > denominators).any():
            raise RuntimeError(f"{table_name}: state {state} passes exceed denominator")
        expected_rates = 100.0 * passes / denominators
        if not np.allclose(rates, expected_rates, rtol=0, atol=1e-5):
            raise RuntimeError(f"{table_name}: state {state} success-rate mismatch")
        valid_no_hits = (status != "no_hits") | ((passes == 0) & (rama == 0))
        valid_complete = (status != "complete") | ((passes > 0) & rama.notna())
        valid_unavailable = (status != "unavailable_source") | ((passes > 0) & rama.isna())
        valid_status = status.isin(["no_hits", "complete", "unavailable_source"])
        if not (valid_no_hits & valid_complete & valid_unavailable & valid_status).all():
            raise RuntimeError(f"{table_name}: invalid state {state} Rama status/value pairing")
        lines.append(
            f"{table_name}: state {state}: "
            f"no_hits={(status == 'no_hits').sum()}, "
            f"complete={(status == 'complete').sum()}, "
            f"unavailable_source={(status == 'unavailable_source').sum()}"
        )

    expected_both = np.where(
        (table["state1_pass_n"] > 0) & (table["state2_pass_n"] > 0), "Yes", "No"
    )
    if not (table["both_states_recovered"].to_numpy() == expected_both).all():
        raise RuntimeError(f"{table_name}: both-states-recovered mismatch")
    lines.append(
        f"{table_name}: both states recovered: "
        f"Yes={(table['both_states_recovered'] == 'Yes').sum()}, "
        f"No={(table['both_states_recovered'] == 'No').sum()}"
    )
    return lines


def render_existing(output_dir: Path) -> None:
    method_table = pd.read_csv(output_dir / "recovery_benchmark_by_method.csv")
    series_table = pd.read_csv(output_dir / "recovery_benchmark_by_series.csv")
    report = []
    report.extend(validate_summary_table(method_table, METHOD_ORDER, "method table"))
    report.extend(validate_summary_table(series_table, SERIES, "series table"))
    write_markdown(method_table, output_dir / "recovery_benchmark.md")
    write_publication_table(method_table, output_dir)
    report_path = output_dir / "recovery_benchmark_validation.txt"
    temporary = report_path.with_suffix(report_path.suffix + ".tmp")
    temporary.write_text("\n".join(report) + "\n")
    os.replace(temporary, report_path)
    print("VALIDATED AND RENDERED EXISTING RECOVERY TABLES", flush=True)


def rebuild_method_table(output_dir: Path) -> None:
    """Recreate the method summary from the audited by-series source table."""
    series_path = output_dir / "recovery_benchmark_by_series.csv"
    series_table = pd.read_csv(series_path)
    validate_summary_table(series_table, SERIES, "series table")
    method_table = build_method_table_from_series(series_table)
    validate_summary_table(method_table, METHOD_ORDER, "method table")
    write_atomic_csv(method_table, output_dir / "recovery_benchmark_by_method.csv")
    render_existing(output_dir)
    print("REBUILT METHOD TABLE WITH STATE-SPECIFIC AF-CLASEQ DENOMINATORS", flush=True)


def summarize_case_series(case: str, frame: pd.DataFrame) -> pd.DataFrame:
    """Summarize every benchmark series for one fully scored case."""
    cfg = read_yaml(REPO / "configs/per_case" / f"{case}.yaml")
    cutoff = load_cutoffs()[case]
    state1_name = cfg["references"]["state1"]["name"]
    state2_name = cfg["references"]["state2"]["name"]
    rows = []
    for series in SERIES:
        subset = frame[frame["method"] == series]
        if subset.empty:
            raise RuntimeError(f"{case}: scored data contain no rows for {series}")
        rows.append(summarize_group(
            case, series, SERIES_LABELS[series], subset, cutoff,
            state1_name, state2_name,
        ))
    return pd.DataFrame(rows)


def update_case_from_scored(case: str, scored_path: Path, output_dir: Path) -> None:
    """Replace one case in the combined summaries from an audited scored file."""
    scored = pd.read_csv(scored_path)
    replacement = summarize_case_series(case, scored)
    series_path = output_dir / "recovery_benchmark_by_series.csv"
    series_table = pd.read_csv(series_path)
    for state in (1, 2):
        denominator = f"state{state}_n_generated"
        if denominator not in series_table.columns:
            series_table[denominator] = series_table["n_generated"]
        else:
            series_table[denominator] = series_table[denominator].fillna(
                series_table["n_generated"]
            )
    series_table = pd.concat(
        [series_table[series_table["case"] != case], replacement],
        ignore_index=True,
    )
    case_rank = {name: index for index, name in enumerate(CASES)}
    series_rank = {name: index for index, name in enumerate(SERIES)}
    series_table = (
        series_table.assign(
            _case_rank=series_table["case"].map(case_rank),
            _series_rank=series_table["entry"].map(series_rank),
        )
        .sort_values(["_case_rank", "_series_rank"])
        .drop(columns=["_case_rank", "_series_rank"])
        .reset_index(drop=True)
    )
    validate_summary_table(series_table, SERIES, "series table")
    method_table = build_method_table_from_series(series_table)
    validate_summary_table(method_table, METHOD_ORDER, "method table")
    write_atomic_csv(series_table, series_path)
    write_atomic_csv(method_table, output_dir / "recovery_benchmark_by_method.csv")

    # Keep the hit-level audit synchronized with the revised case summary.  The
    # other cases are carried forward unchanged and in their existing order.
    detail_path = output_dir / "recovery_passed_structures.csv.gz"
    if detail_path.is_file():
        existing_details = pd.read_csv(detail_path)
        replacement = scored[scored["passes_state1"] | scored["passes_state2"]].copy()
        replacement["series"] = replacement["method"].map(SERIES_LABELS)
        replacement["rama_z_abs"] = replacement["rama_z_whole"].abs()
        detail_columns = [
            "case", "series", "structure_id", "cutoff_A", "rmsd_state1",
            "rmsd_state2", "passes_state1", "passes_state2", "rama_z_whole",
            "rama_z_abs", "rama_source",
        ]
        replacement = replacement[detail_columns]
        if replacement["series"].isna().any():
            raise RuntimeError(f"{case}: unrecognized series in scored details")
        replacement = replacement.assign(
            _series_rank=replacement["series"].map(
                {SERIES_LABELS[name]: index for index, name in enumerate(SERIES)}
            )
        ).sort_values(["_series_rank", "structure_id"]).drop(columns="_series_rank")

        detail_frames = []
        for case_name in CASES:
            if case_name == case:
                detail_frames.append(replacement)
            else:
                detail_frames.append(existing_details[existing_details["case"] == case_name])
        revised_details = pd.concat(detail_frames, ignore_index=True)
        if set(revised_details["case"]) != set(CASES):
            raise RuntimeError("Revised hit-level audit does not contain all benchmark cases")
        temporary_details = detail_path.with_suffix(detail_path.suffix + ".tmp")
        revised_details.to_csv(
            temporary_details,
            index=False,
            compression="gzip",
            float_format="%.6f",
        )
        os.replace(temporary_details, detail_path)
        os.chmod(detail_path, 0o644)

    render_existing(output_dir)
    print(f"UPDATED {case} IN COMBINED RECOVERY TABLES FROM {scored_path}", flush=True)


def refresh_alphafold3_from_public(output_dir: Path) -> None:
    """Replace all AF3 summaries from the 50 unique public protocol outputs."""

    replacements = []
    cutoffs = load_cutoffs()
    for case in CASES:
        rmsd = pd.read_csv(RESULTS / case / "rmsd_scores.csv")
        rmsd = rmsd[rmsd["method"] == "alphafold3"].copy()
        rama = pd.read_csv(RESULTS / case / "rama_scores.csv")
        rama = rama[rama["method"] == "alphafold3"].copy()
        if len(rmsd) != 50 or len(rama) != 50:
            raise RuntimeError(
                f"{case}: expected 50 public AF3 RMSD and Rama rows; "
                f"found {len(rmsd)} and {len(rama)}"
            )
        scored = rmsd.merge(
            rama[["method", "structure_id", "rama_z_whole"]],
            on=["method", "structure_id"],
            how="left",
            validate="one_to_one",
        )
        if scored["rama_z_whole"].isna().any():
            raise RuntimeError(f"{case}: AF3 Rama-Z join is incomplete")
        cutoff = cutoffs[case]
        scored["passes_state1"] = scored["rmsd_state1"] <= cutoff
        scored["passes_state2"] = scored["rmsd_state2"] <= cutoff
        cfg = read_yaml(REPO / "configs/per_case" / f"{case}.yaml")
        replacements.append(
            summarize_group(
                case,
                "alphafold3",
                SERIES_LABELS["alphafold3"],
                scored,
                cutoff,
                cfg["references"]["state1"]["name"],
                cfg["references"]["state2"]["name"],
            )
        )

    series_path = output_dir / "recovery_benchmark_by_series.csv"
    series_table = pd.read_csv(series_path)
    target = series_table["entry"] == "alphafold3"
    if int(target.sum()) != len(CASES):
        raise RuntimeError("series table does not contain one AF3 row per case")
    unaffected_before = series_table[~target].reset_index(drop=True)
    series_table = pd.concat(
        [series_table[~target], pd.DataFrame(replacements)], ignore_index=True
    )
    case_rank = {name: index for index, name in enumerate(CASES)}
    series_rank = {name: index for index, name in enumerate(SERIES)}
    series_table = (
        series_table.assign(
            _case_rank=series_table["case"].map(case_rank),
            _series_rank=series_table["entry"].map(series_rank),
        )
        .sort_values(["_case_rank", "_series_rank"])
        .drop(columns=["_case_rank", "_series_rank"])
        .reset_index(drop=True)
    )
    unaffected_after = series_table[series_table["entry"] != "alphafold3"].reset_index(
        drop=True
    )
    pd.testing.assert_frame_equal(
        unaffected_before,
        unaffected_after,
        check_dtype=False,
        check_exact=True,
    )
    validate_summary_table(series_table, SERIES, "series table")
    method_table = build_method_table_from_series(series_table)
    validate_summary_table(method_table, METHOD_ORDER, "method table")
    write_atomic_csv(series_table, series_path)
    write_atomic_csv(method_table, output_dir / "recovery_benchmark_by_method.csv")
    render_existing(output_dir)
    print("REFRESHED ALL ALPHAFOLD3 SUMMARIES FROM 50 UNIQUE OUTPUTS", flush=True)


def update_pure_case_from_candidates(
    case: str,
    rmsd_path: Path,
    rama_path: Path,
    expected_count: int,
    output_dir: Path,
) -> None:
    """Replace only one case's two AF-ClaSeq targeted-ensemble summaries.

    This path is useful when the two pure ensembles have been regenerated but
    every conventional-method summary has already been audited.  It prevents a
    targeted provenance correction from perturbing any unrelated table row.
    """
    pure_series = ["af_claseq_pure_s1", "af_claseq_pure_s2"]
    rmsd = pd.read_csv(rmsd_path)
    rama = pd.read_csv(rama_path)
    for label, frame in [("RMSD", rmsd), ("Rama", rama)]:
        if not {"method", "pdb"}.issubset(frame.columns):
            raise RuntimeError(f"{label} candidates lack method/pdb keys")
        if set(frame["method"]) != set(pure_series):
            raise RuntimeError(f"{label} candidates contain unexpected methods")
        counts = frame.groupby("method").size().to_dict()
        expected = {series: expected_count for series in pure_series}
        if counts != expected:
            raise RuntimeError(f"{label} candidate counts {counts} != {expected}")
        if frame.duplicated(["method", "pdb"]).any():
            raise RuntimeError(f"{label} candidates contain duplicate method/PDB keys")

    scored = rmsd.merge(
        rama[["method", "pdb", "rama_z_whole"]],
        on=["method", "pdb"],
        how="left",
        validate="one_to_one",
    )
    for column in ["rmsd_state1", "rmsd_state2", "rama_z_whole"]:
        values = pd.to_numeric(scored[column], errors="coerce")
        if values.isna().any() or not np.isfinite(values).all():
            raise RuntimeError(f"pure candidates contain non-finite {column} values")

    cutoff = load_cutoffs()[case]
    cfg = read_yaml(REPO / "configs/per_case" / f"{case}.yaml")
    state1_name = cfg["references"]["state1"]["name"]
    state2_name = cfg["references"]["state2"]["name"]
    scored["passes_state1"] = scored["rmsd_state1"] <= cutoff
    scored["passes_state2"] = scored["rmsd_state2"] <= cutoff
    replacement = pd.DataFrame([
        summarize_group(
            case,
            series,
            SERIES_LABELS[series],
            scored[scored["method"] == series],
            cutoff,
            state1_name,
            state2_name,
        )
        for series in pure_series
    ])

    series_path = output_dir / "recovery_benchmark_by_series.csv"
    series_table = pd.read_csv(series_path)
    for state in (1, 2):
        denominator = f"state{state}_n_generated"
        if denominator not in series_table.columns:
            series_table[denominator] = series_table["n_generated"]
        else:
            series_table[denominator] = series_table[denominator].fillna(
                series_table["n_generated"]
            )
    target = (series_table["case"] == case) & series_table["entry"].isin(pure_series)
    if int(target.sum()) != 2:
        raise RuntimeError(f"{case}: expected two existing pure-series summary rows")
    unaffected_before = series_table[~target].reset_index(drop=True)
    series_table = pd.concat([series_table[~target], replacement], ignore_index=True)
    case_rank = {name: index for index, name in enumerate(CASES)}
    series_rank = {name: index for index, name in enumerate(SERIES)}
    series_table = (
        series_table.assign(
            _case_rank=series_table["case"].map(case_rank),
            _series_rank=series_table["entry"].map(series_rank),
        )
        .sort_values(["_case_rank", "_series_rank"])
        .drop(columns=["_case_rank", "_series_rank"])
        .reset_index(drop=True)
    )
    unaffected_after = series_table[
        ~((series_table["case"] == case) & series_table["entry"].isin(pure_series))
    ].reset_index(drop=True)
    pd.testing.assert_frame_equal(
        unaffected_before,
        unaffected_after,
        check_dtype=False,
        check_exact=True,
    )
    validate_summary_table(series_table, SERIES, "series table")
    method_table = build_method_table_from_series(series_table)
    validate_summary_table(method_table, METHOD_ORDER, "method table")
    write_atomic_csv(series_table, series_path)
    write_atomic_csv(method_table, output_dir / "recovery_benchmark_by_method.csv")
    render_existing(output_dir)
    print(
        f"UPDATED {case} AF-CLASEQ PURE SUMMARIES FROM {rmsd_path} AND {rama_path}",
        flush=True,
    )


def aggregate(work_root: Path, output_dir: Path) -> None:
    frames = []
    series_rows = []

    for case in CASES:
        frame = pd.read_csv(work_root / case / "scored.csv")
        frames.append(frame)
        series_rows.extend(summarize_case_series(case, frame).to_dict("records"))

    series_table = pd.DataFrame(series_rows)
    method_table = build_method_table_from_series(series_table)
    output_dir.mkdir(parents=True, exist_ok=True)
    write_atomic_csv(method_table, output_dir / "recovery_benchmark_by_method.csv")
    write_atomic_csv(series_table, output_dir / "recovery_benchmark_by_series.csv")

    details = pd.concat(frames, ignore_index=True)
    details = details[details["passes_state1"] | details["passes_state2"]].copy()
    details["series"] = details["method"].map(SERIES_LABELS)
    details["rama_z_abs"] = details["rama_z_whole"].abs()
    detail_columns = [
        "case", "series", "structure_id", "cutoff_A", "rmsd_state1",
        "rmsd_state2", "passes_state1", "passes_state2", "rama_z_whole",
        "rama_z_abs", "rama_source",
    ]
    detail_path = output_dir / "recovery_passed_structures.csv.gz"
    detail_temporary = detail_path.with_suffix(detail_path.suffix + ".tmp")
    details[detail_columns].to_csv(
        detail_temporary,
        index=False,
        compression="gzip",
        float_format="%.6f",
    )
    os.replace(detail_temporary, detail_path)
    os.chmod(detail_path, 0o644)
    render_existing(output_dir)
    print(f"WROTE {len(method_table)} method rows and {len(series_table)} series rows", flush=True)
    print(f"PASSING STRUCTURES {len(details)}", flush=True)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    subparsers = parser.add_subparsers(dest="command", required=True)

    for command in ["prepare-case", "score-case"]:
        sub = subparsers.add_parser(command)
        sub.add_argument("--case", required=True, choices=CASES)
        sub.add_argument("--work-dir", required=True, type=Path)
        sub.add_argument("--workers", type=int, default=32)
        if command == "prepare-case":
            sub.add_argument(
                "--provenance-root",
                type=Path,
                default=DEFAULT_PROVENANCE_ROOT,
                help="ignored root containing per-case deterministic source manifests",
            )

    sub = subparsers.add_parser("aggregate")
    sub.add_argument("--work-root", required=True, type=Path)
    sub.add_argument("--output-dir", default=RESULTS / "all_combined", type=Path)

    sub = subparsers.add_parser("render-existing")
    sub.add_argument("--output-dir", default=RESULTS / "all_combined", type=Path)

    sub = subparsers.add_parser("rebuild-method-table")
    sub.add_argument("--output-dir", default=RESULTS / "all_combined", type=Path)

    sub = subparsers.add_parser("refresh-alphafold3")
    sub.add_argument("--output-dir", default=RESULTS / "all_combined", type=Path)

    sub = subparsers.add_parser("update-case")
    sub.add_argument("--case", required=True, choices=CASES)
    sub.add_argument("--scored", required=True, type=Path)
    sub.add_argument("--output-dir", default=RESULTS / "all_combined", type=Path)

    sub = subparsers.add_parser("update-pure-case")
    sub.add_argument("--case", required=True, choices=CASES)
    sub.add_argument("--rmsd", required=True, type=Path)
    sub.add_argument("--rama", required=True, type=Path)
    sub.add_argument("--expected-count", type=int, default=40)
    sub.add_argument("--output-dir", default=RESULTS / "all_combined", type=Path)

    args = parser.parse_args()
    if args.command == "prepare-case":
        prepare_case(
            args.case,
            args.work_dir,
            args.workers,
            args.provenance_root,
        )
    elif args.command == "score-case":
        score_case(args.case, args.work_dir, args.workers)
    elif args.command == "render-existing":
        render_existing(args.output_dir)
    elif args.command == "rebuild-method-table":
        rebuild_method_table(args.output_dir)
    elif args.command == "refresh-alphafold3":
        refresh_alphafold3_from_public(args.output_dir)
    elif args.command == "update-case":
        update_case_from_scored(args.case, args.scored, args.output_dir)
    elif args.command == "update-pure-case":
        update_pure_case_from_candidates(
            args.case,
            args.rmsd,
            args.rama,
            args.expected_count,
            args.output_dir,
        )
    else:
        aggregate(args.work_root, args.output_dir)


if __name__ == "__main__":
    main()
