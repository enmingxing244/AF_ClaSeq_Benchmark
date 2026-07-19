#!/usr/bin/env python3
"""Audit AF-ClaSeq targeted-ensemble provenance across all benchmark cases.

The audit combines the ignored deterministic-ID provenance manifest with the
public RMSD table. It verifies source completeness, state-specific denominators,
finite RMSDs, persistent Rama-Z coverage of every target-state hit, sampling
grid metadata encoded in filenames, and exact-file duplicates.  Detailed JSON
and TSV output contains private source paths and therefore defaults to the
Git-ignored ``run_records/`` tree.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
from pathlib import Path
import re

import numpy as np
import pandas as pd
import yaml


REPO = Path(__file__).resolve().parents[1]
CASES = [
    "KAD_ECOLI", "ABL1", "GLP1R", "KaiB", "GB98", "AtaR", "HRAS",
    "PPAC", "CALM_BOVIN", "RfaH", "XCL1", "T1214", "MurJ", "pfMATE",
]
PURE = ["af_claseq_pure_s1", "af_claseq_pure_s2"]
PAIR_PATTERN = re.compile(r"_model_(\d+)_seed_(\d+)\.pdb$")


def read_yaml(path: Path) -> dict:
    with path.open() as handle:
        return yaml.safe_load(handle)


def file_sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def finite_count(frame: pd.DataFrame, columns: list[str]) -> int:
    values = frame[columns].apply(pd.to_numeric, errors="coerce")
    return int(np.isfinite(values.to_numpy()).all(axis=1).sum())


def resolve_config_source(value: str) -> Path:
    path = Path(value)
    return path if path.is_absolute() else REPO / path


def source_id(value: str) -> str:
    return Path(str(value)).name


def audit(output_dir: Path, provenance_root: Path) -> pd.DataFrame:
    cutoffs = read_yaml(REPO / "configs/recovery_cutoffs.yaml")["cutoffs"]
    method_table = pd.read_csv(
        REPO / "results/all_combined/recovery_benchmark_by_method.csv"
    ).set_index(["case", "entry"])
    rows: list[dict] = []

    for case in CASES:
        cfg = read_yaml(REPO / "configs/per_case" / f"{case}.yaml")
        public = pd.read_csv(REPO / "results" / case / "rmsd_scores.csv")
        provenance = pd.read_csv(
            provenance_root / case / "rmsd_structure_manifest.csv"
        )
        rama_path = REPO / "results" / case / "rama_scores.csv"
        rama = pd.read_csv(rama_path) if rama_path.is_file() else pd.DataFrame()
        table_row = method_table.loc[(case, "af_claseq")]
        case_rows: list[dict] = []

        for state, series in enumerate(PURE, start=1):
            pub = public[public["method"] == series].copy()
            prov = provenance[provenance["method"] == series].copy()
            joined = pub.merge(
                prov[["method", "structure_id", "pdb"]],
                on=["method", "structure_id"],
                how="left",
                validate="one_to_one",
            )
            joined["source_id"] = joined["pdb"].map(source_id)
            selected_paths = [Path(str(value)) for value in joined["pdb"]]
            resolved_paths = [path for path in selected_paths if path.is_file()]
            parents = {path.parent for path in selected_paths}
            provenance_source = next(iter(parents)) if len(parents) == 1 else None
            source_files = (
                sorted(provenance_source.glob("*.pdb"))
                if provenance_source is not None and provenance_source.is_dir()
                else []
            )
            selected_set = {path.resolve() for path in resolved_paths}
            source_set = {path.resolve() for path in source_files}

            target_column = f"rmsd_state{state}"
            cutoff = float(cutoffs[case])
            hits = joined[target_column].le(cutoff)
            hit_ids = set(joined.loc[hits, "structure_id"])
            best = float(joined[target_column].min())

            if rama.empty:
                rama_series = pd.DataFrame(columns=["structure_id", "rama_z_whole"])
            else:
                rama_series = rama[rama["method"] == series].copy()
                if "structure_id" not in rama_series:
                    raise RuntimeError(
                        f"{case}: Rama table has not been migrated to structure_id"
                    )
            rama_finite = rama_series[
                pd.to_numeric(rama_series.get("rama_z_whole"), errors="coerce")
                .map(lambda value: math.isfinite(value) if pd.notna(value) else False)
            ].copy()
            covered_hit_ids = hit_ids.intersection(set(rama_finite["structure_id"]))
            hit_rama = rama_finite[rama_finite["structure_id"].isin(hit_ids)]
            rama_mean = (
                float(hit_rama["rama_z_whole"].abs().mean())
                if hit_ids and len(covered_hit_ids) == len(hit_ids)
                else (0.0 if not hit_ids else np.nan)
            )

            pairs = []
            for path in selected_paths:
                match = PAIR_PATTERN.search(path.name)
                if match:
                    pairs.append((int(match.group(1)), int(match.group(2))))
            models = sorted({model for model, _ in pairs})
            seeds = sorted({seed for _, seed in pairs})
            cartesian = {(model, seed) for model in models for seed in seeds}
            pair_set = set(pairs)
            pair_grid_complete = bool(pairs) and pair_set == cartesian
            pair_rows_unique = len(pairs) == len(pair_set)

            hashes = [file_sha256(path) for path in resolved_paths]
            within_duplicate_files = len(hashes) - len(set(hashes))

            configured = resolve_config_source(
                cfg["af_claseq"][f"pure_pred_state{state}"]
            )
            table_n = int(table_row[f"state{state}_n_generated"])
            table_hits = int(table_row[f"state{state}_pass_n"])
            table_best = float(table_row[f"best_rmsd_state{state}_A"])
            table_rama = float(table_row[f"state{state}_mean_abs_rama_z"])
            expected_rate = 100.0 * int(hits.sum()) / len(joined)
            table_rate = float(table_row[f"state{state}_success_rate_pct"])

            critical: list[str] = []
            warnings: list[str] = []
            if len(joined) != len(prov):
                critical.append("public/provenance row-count mismatch")
            if len(resolved_paths) != len(joined):
                critical.append("unresolved selected PDBs")
            if provenance_source is None:
                critical.append("multiple provenance source directories")
            if source_files and selected_set != source_set:
                critical.append("selected rows do not equal source directory")
            if finite_count(joined, ["rmsd_state1", "rmsd_state2"]) != len(joined):
                critical.append("non-finite RMSD")
            if table_n != len(joined) or table_hits != int(hits.sum()):
                critical.append("table denominator/hit mismatch")
            if not np.isclose(table_best, best, rtol=0, atol=5e-6):
                critical.append("table best-RMSD mismatch")
            if not np.isclose(table_rate, expected_rate, rtol=0, atol=5e-6):
                critical.append("table success-rate mismatch")
            if len(covered_hit_ids) != len(hit_ids):
                critical.append("incomplete persistent Rama-Z hit coverage")
            elif not np.isclose(table_rama, rama_mean, rtol=0, atol=5e-6):
                critical.append("table Rama-Z mismatch")
            if not configured.is_dir():
                warnings.append("configured source missing")
            elif provenance_source is not None and configured.resolve() != provenance_source.resolve():
                warnings.append("configured source differs from provenance source")
            if within_duplicate_files:
                warnings.append("exact duplicate PDB files")
            if not pair_grid_complete or not pair_rows_unique:
                warnings.append("non-simple model/seed grid")

            record = {
                "case": case,
                "state": state,
                "series": series,
                "state_name": cfg["references"][f"state{state}"]["name"],
                "cutoff_A": cutoff,
                "configured_source": str(configured),
                "configured_source_exists": configured.is_dir(),
                "provenance_source": str(provenance_source or ""),
                "selected_rows": len(joined),
                "source_pdb_count": len(source_files),
                "selected_resolved": len(resolved_paths),
                "selected_equals_source": bool(source_files) and selected_set == source_set,
                "finite_rmsd_rows": finite_count(joined, ["rmsd_state1", "rmsd_state2"]),
                "table_denominator": table_n,
                "target_hits": int(hits.sum()),
                "table_target_hits": table_hits,
                "success_rate_pct": expected_rate,
                "best_rmsd_A": best,
                "rama_rows": len(rama_series),
                "rama_target_hits_covered": len(covered_hit_ids),
                "rama_target_hits": len(hit_ids),
                "rama_mean_abs_hits": rama_mean,
                "table_rama_mean_abs": table_rama,
                "models": ",".join(map(str, models)),
                "seeds": ",".join(map(str, seeds)),
                "model_seed_pairs": len(pair_set),
                "model_seed_grid_complete": pair_grid_complete,
                "model_seed_rows_unique": pair_rows_unique,
                "within_exact_file_duplicates": within_duplicate_files,
                "critical_findings": "; ".join(critical),
                "warnings": "; ".join(warnings),
                "status": "FAIL" if critical else ("WARN" if warnings else "PASS"),
                "_file_hashes": set(hashes),
            }
            case_rows.append(record)

        cross_overlap = len(case_rows[0]["_file_hashes"].intersection(case_rows[1]["_file_hashes"]))
        for record in case_rows:
            record["cross_state_exact_file_overlap"] = cross_overlap
            if cross_overlap:
                record["status"] = "FAIL"
                finding = "exact cross-state PDB overlap"
                record["critical_findings"] = "; ".join(
                    item for item in [record["critical_findings"], finding] if item
                )
            del record["_file_hashes"]
            rows.append(record)

    frame = pd.DataFrame(rows)
    output_dir.mkdir(parents=True, exist_ok=True)
    frame.to_csv(output_dir / "afclaseq_pure_ensemble_audit.tsv", sep="\t", index=False)
    (output_dir / "afclaseq_pure_ensemble_audit.json").write_text(
        json.dumps(frame.to_dict("records"), indent=2) + "\n"
    )
    write_markdown(frame, output_dir / "afclaseq_pure_ensemble_audit.md")
    return frame


def write_markdown(frame: pd.DataFrame, path: Path) -> None:
    counts = frame["status"].value_counts().to_dict()
    lines = [
        "# AF-ClaSeq pure-ensemble audit\n",
        "This release audit checks the state-specific denominators, source-ensemble "
        "completeness, finite RMSDs, persistent Rama-Z coverage, filename sampling "
        "grids, and exact-file duplicates. The path-bearing provenance ledger and "
        "detailed manuscript-source review are preserved with the private run record "
        "and are intentionally excluded from the public repository.\n",
        f"**Summary:** PASS={counts.get('PASS', 0)}, WARN={counts.get('WARN', 0)}, "
        f"FAIL={counts.get('FAIL', 0)} across {len(frame)} state-specific ensembles.\n",
        "| Case | State | Rows/source | Recovery | Rama coverage | Grid | Duplicates | Status |",
        "|---|---:|---:|---:|---:|---|---:|---|",
    ]
    for row in frame.itertuples(index=False):
        grid = (
            f"{len(str(row.models).split(','))} models × "
            f"{len(str(row.seeds).split(','))} seeds"
            if row.models and row.seeds
            else "unparsed"
        )
        details = "; ".join(item for item in [row.critical_findings, row.warnings] if item)
        status = row.status if not details else f"{row.status}: {details}"
        lines.append(
            f"| {row.case} | {row.state} | {row.selected_rows}/{row.source_pdb_count} | "
            f"{row.target_hits}/{row.table_denominator} ({row.success_rate_pct:.2f}%) | "
            f"{row.rama_target_hits_covered}/{row.rama_target_hits} | {grid} | "
            f"{row.within_exact_file_duplicates} | {status} |"
        )
    path.write_text("\n".join(lines) + "\n")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=REPO / "run_records/afclaseq_pure_ensemble_audit",
        help="private output directory (default: ignored run_records tree)",
    )
    parser.add_argument(
        "--public-summary",
        type=Path,
        help="optionally write a sanitized Markdown summary to this path",
    )
    parser.add_argument(
        "--provenance-root",
        type=Path,
        default=(
            REPO
            / "run_records/organization_2026-07-18/identifier_migration"
        ),
        help="ignored directory containing per-case deterministic-ID manifests",
    )
    args = parser.parse_args()
    frame = audit(args.output_dir, args.provenance_root)
    if args.public_summary:
        args.public_summary.parent.mkdir(parents=True, exist_ok=True)
        write_markdown(frame, args.public_summary)
    counts = frame["status"].value_counts().to_dict()
    print(
        f"AUDITED {len(frame)} ensembles: PASS={counts.get('PASS', 0)}, "
        f"WARN={counts.get('WARN', 0)}, FAIL={counts.get('FAIL', 0)}"
    )
    if (frame["status"] == "FAIL").any():
        raise SystemExit(1)


if __name__ == "__main__":
    main()
