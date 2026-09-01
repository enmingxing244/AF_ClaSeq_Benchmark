#!/usr/bin/env python3
"""Recompute and transactionally replace AF-ClaSeq targeted pure ensembles.

The three subcommands are intentionally separated because RMSD runs in the
ColabFold environment whereas Rama-Z requires CCTBX.  Candidate files are
written first; production result CSVs are changed only by ``apply`` after all
counts, paths, RMSDs, and Rama-Z values have passed validation.
"""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import stat
import sys

import pandas as pd
import yaml


REPO = Path(__file__).resolve().parents[1]
RESULTS = REPO / "results"
PURE_METHODS = ("af_claseq_pure_s1", "af_claseq_pure_s2")


def atomic_csv(frame: pd.DataFrame, path: Path, *, mode: int | None = None) -> None:
    temporary = path.with_suffix(path.suffix + ".tmp")
    frame.to_csv(temporary, index=False)
    if mode is not None:
        os.chmod(temporary, mode)
    os.replace(temporary, path)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def load_config(case: str, config_path: Path | None = None) -> tuple[Path, dict]:
    path = config_path or REPO / "configs" / "per_case" / f"{case}.yaml"
    with path.open() as handle:
        cfg = yaml.safe_load(handle)
    if cfg.get("case_name") != case:
        raise ValueError(
            f"requested case {case!r} does not match config case_name "
            f"{cfg.get('case_name')!r}"
        )
    return path, cfg


def source_files(
    case: str, expected_count: int, cfg: dict
) -> tuple[dict[str, list[Path]], dict[str, Path]]:
    mapping = {
        "af_claseq_pure_s1": Path(cfg["af_claseq"]["pure_pred_state1"]),
        "af_claseq_pure_s2": Path(cfg["af_claseq"]["pure_pred_state2"]),
    }
    sources: dict[str, list[Path]] = {}
    roots: dict[str, Path] = {}
    for method, directory in mapping.items():
        if not directory.is_absolute():
            directory = REPO / directory
        if not directory.is_dir():
            raise FileNotFoundError(f"{case}/{method}: source directory not found: {directory}")
        pdbs = sorted(path for path in directory.rglob("*.pdb") if path.is_file())
        if len(pdbs) != expected_count:
            raise RuntimeError(
                f"{case}/{method}: expected {expected_count} PDBs, found {len(pdbs)} in {directory}"
            )
        if len({path.name for path in pdbs}) != len(pdbs):
            raise RuntimeError(f"{case}/{method}: duplicate PDB basenames")
        if any(path.stat().st_size == 0 for path in pdbs):
            raise RuntimeError(f"{case}/{method}: empty PDB file found")
        sources[method] = pdbs
        roots[method] = directory
    return sources, roots


def validate_candidate_keys(frame: pd.DataFrame, expected_count: int, label: str) -> None:
    required = {"method", "structure_id", "pdb"}
    if not required.issubset(frame.columns):
        raise RuntimeError(f"{label}: missing keys {sorted(required - set(frame.columns))}")
    if set(frame["method"]) != set(PURE_METHODS):
        raise RuntimeError(f"{label}: unexpected methods: {sorted(set(frame['method']))}")
    counts = frame.groupby("method").size().to_dict()
    expected = {method: expected_count for method in PURE_METHODS}
    if counts != expected:
        raise RuntimeError(f"{label}: count mismatch: {counts} != {expected}")
    if frame.duplicated(["method", "pdb"]).any():
        raise RuntimeError(f"{label}: duplicate method/PDB rows")
    if frame.duplicated(["method", "structure_id"]).any():
        raise RuntimeError(f"{label}: duplicate method/structure_id rows")
    missing = [path for path in frame["pdb"].map(Path) if not path.is_file()]
    if missing:
        raise RuntimeError(f"{label}: missing source PDBs: {missing[:5]}")


def compute_rmsd(
    case: str,
    work_dir: Path,
    expected_count: int,
    workers: int,
    config_path: Path | None = None,
) -> None:
    sys.path.insert(0, str(REPO / "scripts"))
    from compute_rmsd import _get_ref_config, _parallel_compute
    from structure_ids import assign_structure_ids

    _, cfg = load_config(case, config_path)
    sources, source_roots = source_files(case, expected_count, cfg)
    (ref1_path, ref1_chain, sup1, rmsd1,
     target_sup1, target_rmsd1) = _get_ref_config(cfg, "state1")
    (ref2_path, ref2_chain, sup2, rmsd2,
     target_sup2, target_rmsd2) = _get_ref_config(cfg, "state2")
    target_chain = cfg.get("af_claseq", {}).get("chain_id", "A")
    tasks = []
    for method in PURE_METHODS:
        identifiers = assign_structure_ids(
            method, [str(path) for path in sources[method]], source_roots[method]
        )
        for pdb in sources[method]:
            tasks.append((
                str(pdb),
                str(
                    Path(ref1_path)
                    if Path(ref1_path).is_absolute()
                    else REPO / ref1_path
                ),
                str(
                    Path(ref2_path)
                    if Path(ref2_path).is_absolute()
                    else REPO / ref2_path
                ),
                sup1,
                rmsd1,
                sup2,
                rmsd2,
                ref1_chain,
                ref2_chain,
                target_chain,
                target_sup1,
                target_rmsd1,
                target_sup2,
                target_rmsd2,
                method,
                identifiers[str(pdb)],
            ))
    frame = pd.DataFrame(_parallel_compute(tasks, workers)).sort_values(
        ["method", "structure_id"]
    ).reset_index(drop=True)
    validate_candidate_keys(frame, expected_count, "RMSD candidates")
    for column in ["rmsd_state1", "rmsd_state2"]:
        values = pd.to_numeric(frame[column], errors="coerce")
        if values.isna().any() or not values.map(math.isfinite).all():
            raise RuntimeError(f"RMSD candidates: non-finite values in {column}")

    work_dir.mkdir(parents=True, exist_ok=True)
    output = work_dir / "rmsd_candidates.csv"
    atomic_csv(frame, output, mode=0o644)
    report = {
        "case": case,
        "expected_count_per_state": expected_count,
        "source_counts": {method: len(paths) for method, paths in sources.items()},
        "source_list_sha256": {
            method: hashlib.sha256(
                "\n".join(str(path) for path in paths).encode()
            ).hexdigest()
            for method, paths in sources.items()
        },
        "rmsd_candidate_sha256": sha256(output),
    }
    (work_dir / "source_validation.json").write_text(
        json.dumps(report, indent=2) + "\n"
    )
    print(f"WROTE {output} ({len(frame)} rows)", flush=True)


def compute_rama(case: str, work_dir: Path, expected_count: int, workers: int) -> None:
    sys.path.insert(0, str(REPO / "scripts"))
    from compute_rama_z import _process_single

    rmsd_path = work_dir / "rmsd_candidates.csv"
    rmsd = pd.read_csv(rmsd_path)
    validate_candidate_keys(rmsd, expected_count, "RMSD candidates")
    tasks = [
        (row.pdb, row.method, row.structure_id)
        for row in rmsd.itertuples(index=False)
    ]
    paths = {
        (row.method, row.structure_id): row.pdb
        for row in rmsd.itertuples(index=False)
    }
    results = []
    with ProcessPoolExecutor(max_workers=workers) as pool:
        futures = {pool.submit(_process_single, task): task for task in tasks}
        for completed, future in enumerate(as_completed(futures), start=1):
            result = future.result()
            if result is None:
                raise RuntimeError(f"Rama-Z failed for {futures[future][0]}")
            result["pdb"] = paths[(result["method"], result["structure_id"])]
            results.append(result)
            if completed % 20 == 0:
                print(f"Rama-Z {completed}/{len(tasks)}", flush=True)
    frame = pd.DataFrame(results).sort_values(
        ["method", "structure_id"]
    ).reset_index(drop=True)
    validate_candidate_keys(frame, expected_count, "Rama candidates")
    values = pd.to_numeric(frame["rama_z_whole"], errors="coerce")
    if values.isna().any() or not values.map(math.isfinite).all():
        raise RuntimeError("Rama candidates: incomplete whole-structure Rama-Z values")
    output = work_dir / "rama_candidates.csv"
    atomic_csv(frame, output, mode=0o644)
    print(f"WROTE {output} ({len(frame)} rows)", flush=True)


def insert_replacement(original: pd.DataFrame, replacement: pd.DataFrame) -> pd.DataFrame:
    pure = original["method"].isin(PURE_METHODS)
    if not pure.any():
        raise RuntimeError("Production table contains no existing pure-state rows to replace")
    insertion = int(pure.to_numpy().nonzero()[0][0])
    before = original.iloc[:insertion]
    after = original.iloc[insertion:]
    before = before[~before["method"].isin(PURE_METHODS)]
    after = after[~after["method"].isin(PURE_METHODS)]
    return pd.concat([before, replacement, after], ignore_index=True)


def align_columns(replacement: pd.DataFrame, columns: list[str], label: str) -> pd.DataFrame:
    missing = [column for column in columns if column not in replacement.columns]
    extra = [column for column in replacement.columns if column not in columns]
    if missing or extra:
        raise RuntimeError(f"{label}: schema mismatch; missing={missing}, extra={extra}")
    return replacement[columns]


def apply_candidates(case: str, work_dir: Path, expected_count: int) -> None:
    rmsd = pd.read_csv(work_dir / "rmsd_candidates.csv")
    rama = pd.read_csv(work_dir / "rama_candidates.csv")
    validate_candidate_keys(rmsd, expected_count, "RMSD candidates")
    validate_candidate_keys(rama, expected_count, "Rama candidates")
    if set(zip(rmsd["method"], rmsd["pdb"])) != set(zip(rama["method"], rama["pdb"])):
        raise RuntimeError("RMSD and Rama candidate key sets differ")

    rmsd = rmsd.sort_values(["method", "structure_id"]).reset_index(drop=True)
    rama = rama.sort_values(["method", "structure_id"]).reset_index(drop=True)

    targets = {
        "results_rmsd": RESULTS / case / "rmsd_scores.csv",
        "results_rama": RESULTS / case / "rama_scores.csv",
    }
    # RMSD tables are required because they contain every benchmark series.
    # A legacy case may not yet have a Rama table; in that situation the fresh
    # pure-state candidates become the initial Rama table instead of blocking
    # replacement (MurJ is the motivating case).
    for label in ["results_rmsd"]:
        path = targets[label]
        if not path.is_file():
            raise FileNotFoundError(f"{label}: production CSV not found: {path}")

    snapshots = work_dir / "pre_apply_snapshots"
    snapshots.mkdir(parents=True, exist_ok=True)
    original_hashes: dict[str, str | None] = {}
    for label, path in targets.items():
        if path.is_file():
            original_hashes[label] = sha256(path)
            shutil.copy2(path, snapshots / f"{label}.csv")
        else:
            original_hashes[label] = None

    public_rmsd = rmsd.drop(columns=["pdb"])
    public_rama = rama.drop(columns=["pdb"])
    replacements = {
        "results_rmsd": public_rmsd,
        "results_rama": public_rama,
    }

    merged_outputs: dict[str, pd.DataFrame] = {}
    for label, path in targets.items():
        if path.is_file():
            original = pd.read_csv(path)
            replacement = align_columns(replacements[label], list(original.columns), label)
        else:
            original = pd.DataFrame(columns=replacements[label].columns)
            replacement = replacements[label].copy()
        unaffected_before = original[~original["method"].isin(PURE_METHODS)].reset_index(drop=True)
        if original.empty:
            merged = replacement.reset_index(drop=True)
        elif original["method"].isin(PURE_METHODS).any():
            merged = insert_replacement(original, replacement)
        else:
            merged = pd.concat([original, replacement], ignore_index=True)
        unaffected_after = merged[~merged["method"].isin(PURE_METHODS)].reset_index(drop=True)
        pd.testing.assert_frame_equal(
            unaffected_before, unaffected_after, check_dtype=False, check_exact=True
        )
        counts = merged[merged["method"].isin(PURE_METHODS)].groupby("method").size().to_dict()
        expected = {method: expected_count for method in PURE_METHODS}
        if counts != expected:
            raise RuntimeError(f"{label}: merged pure counts {counts} != {expected}")
        merged_outputs[label] = merged

    for label, path in targets.items():
        mode = stat.S_IMODE(path.stat().st_mode) if path.is_file() else 0o644
        path.parent.mkdir(parents=True, exist_ok=True)
        atomic_csv(merged_outputs[label], path, mode=mode)

    report = {
        "case": case,
        "expected_count_per_state": expected_count,
        "candidate_rows": {"rmsd": len(rmsd), "rama": len(rama)},
        "pre_apply_sha256": original_hashes,
        "post_apply_sha256": {label: sha256(path) for label, path in targets.items()},
        "snapshots": str(snapshots),
    }
    report_path = work_dir / "apply_validation.json"
    report_path.write_text(json.dumps(report, indent=2) + "\n")
    print(f"APPLIED {case}: replaced only {', '.join(PURE_METHODS)}", flush=True)
    print(f"WROTE {report_path}", flush=True)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    subparsers = parser.add_subparsers(dest="command", required=True)
    for command in ["compute-rmsd", "compute-rama", "apply"]:
        sub = subparsers.add_parser(command)
        sub.add_argument("--case", required=True)
        sub.add_argument("--work-dir", required=True, type=Path)
        sub.add_argument("--expected-count", type=int, default=40)
        if command != "apply":
            sub.add_argument("--workers", type=int, default=8)
        if command == "compute-rmsd":
            sub.add_argument(
                "--config",
                type=Path,
                help="resolved case YAML (default: configs/per_case/<case>.yaml)",
            )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    if args.expected_count <= 0:
        raise ValueError("--expected-count must be positive")
    if args.command == "compute-rmsd":
        compute_rmsd(
            args.case,
            args.work_dir,
            args.expected_count,
            args.workers,
            args.config,
        )
    elif args.command == "compute-rama":
        compute_rama(args.case, args.work_dir, args.expected_count, args.workers)
    else:
        apply_candidates(args.case, args.work_dir, args.expected_count)


if __name__ == "__main__":
    main()
