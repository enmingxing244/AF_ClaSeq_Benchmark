#!/usr/bin/env python3
"""One-time migration from legacy path/order IDs to deterministic public IDs.

This utility requires the ignored ``results_backup`` path ledgers retained on
the originating analysis system.  It never publishes those paths: exact
path-to-ID mappings are written only beneath the ignored private-record root.
By default it performs a complete dry run.  Pass ``--apply`` only after the
pre-organization snapshots have been verified.
"""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict, deque
import csv
from decimal import Decimal, InvalidOperation
import os
from pathlib import Path
import re
import sys
import tempfile


REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
from structure_ids import (  # noqa: E402
    bioemu_frame_index,
    is_alphafold3_protocol_sample,
    stable_structure_id,
)


CASES = (
    "ABL1", "AtaR", "CALM_BOVIN", "GB98", "GLP1R", "HRAS",
    "KAD_ECOLI", "KaiB", "MurJ", "PPAC", "RfaH", "T1214",
    "XCL1", "pfMATE",
)
RMSD_COLUMNS = ("method", "structure_id", "rmsd_state1", "rmsd_state2")
RAMA_METRICS = (
    "rama_favored", "rama_allowed", "rama_outliers", "n_residues",
    "rama_z_whole", "rama_z_whole_sigma", "rama_z_helix",
    "rama_z_helix_sigma", "rama_z_sheet", "rama_z_sheet_sigma",
    "rama_z_loop", "rama_z_loop_sigma",
)
RAMA_COLUMNS = (*RAMA_METRICS, "method", "structure_id")


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8-sig") as handle:
        return list(csv.DictReader(handle))


def number_token(value: str) -> str:
    text = (value or "").strip()
    if not text:
        return ""
    try:
        return str(Decimal(text).normalize())
    except InvalidOperation:
        return text


def rmsd_metric_key(row: dict[str, str]) -> tuple[str, ...]:
    # Independent full recomputation can differ at the last floating-point bit
    # across process order or library builds. Ten decimal places is far tighter
    # than the reported precision while preserving an exact multiset audit.
    return (
        row["method"],
        f"{float(row['rmsd_state1']):.10f}",
        f"{float(row['rmsd_state2']):.10f}",
    )


def source_basename(value: str) -> str:
    return Path(str(value).split("#frame=", 1)[0]).name


def rama_match_key(row: dict[str, str]) -> tuple[str, ...]:
    return (
        row["method"],
        source_basename(row.get("pdb", "")),
        *(number_token(row.get(column, "")) for column in RAMA_METRICS),
    )


def source_key(method: str, source: str) -> tuple[str, str | int]:
    if method == "bioemu":
        frame = bioemu_frame_index(source)
        if frame is not None:
            return ("frame", frame)
    return ("path", os.path.normpath(source))


def common_source_root(rows: list[dict[str, str]], method: str) -> Path | None:
    if method == "bioemu":
        return None
    parents = [str(Path(row["pdb"]).parent) for row in rows]
    if not parents:
        raise RuntimeError(f"no provenance sources for {method}")
    return Path(os.path.commonpath(parents))


def derived_rmsd_rows(
    case: str,
    public_rows: list[dict[str, str]],
    backup_rows: list[dict[str, str]],
) -> tuple[list[dict[str, str]], list[dict[str, str]]]:
    if Counter(map(rmsd_metric_key, public_rows)) != Counter(
        map(rmsd_metric_key, backup_rows)
    ):
        raise RuntimeError(f"{case}: public/backup RMSD numeric multisets differ")

    by_method: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in backup_rows:
        by_method[row["method"]].append(row)

    output: list[dict[str, str]] = []
    manifest: list[dict[str, str]] = []
    for method, rows in sorted(by_method.items()):
        root = common_source_root(rows, method)
        for row in rows:
            identifier = stable_structure_id(method, row["pdb"], root)
            output.append(
                {
                    "method": method,
                    "structure_id": identifier,
                    "rmsd_state1": row["rmsd_state1"],
                    "rmsd_state2": row["rmsd_state2"],
                }
            )
            manifest.append(
                {"method": method, "structure_id": identifier, "pdb": row["pdb"]}
            )

    output.sort(key=lambda row: (row["method"], row["structure_id"]))
    manifest.sort(key=lambda row: (row["method"], row["structure_id"]))
    return output, manifest


def load_recomputed_context(
    case: str,
    public_rows: list[dict[str, str]],
    manifest_path: Path,
) -> tuple[list[dict[str, str]], list[dict[str, str]]]:
    recomputed_path = manifest_path.parent / "results" / "rmsd_scores.csv"
    if not recomputed_path.is_file():
        raise RuntimeError(f"{case}: missing recomputed RMSD table {recomputed_path}")

    recomputed_rows = read_csv(recomputed_path)
    manifest = read_csv(manifest_path)
    if Counter(map(rmsd_metric_key, public_rows)) != Counter(
        map(rmsd_metric_key, recomputed_rows)
    ):
        raise RuntimeError(f"{case}: recomputed/public RMSD numeric multisets differ")

    recomputed_keys = {
        (row["method"], row["structure_id"]) for row in recomputed_rows
    }
    manifest_keys = {(row["method"], row["structure_id"]) for row in manifest}
    if len(recomputed_rows) != len(manifest) or recomputed_keys != manifest_keys:
        raise RuntimeError(f"{case}: recomputed RMSD manifest does not match recomputed CSV")
    return recomputed_rows, manifest


def exclude_alphafold3_convenience_duplicate(
    case: str,
    rmsd_rows: list[dict[str, str]],
    manifest: list[dict[str, str]],
) -> tuple[
    list[dict[str, str]],
    list[dict[str, str]],
    set[tuple[str, str | int]],
    dict[str, str],
    dict[str, str],
]:
    """Exclude the unseeded AF3 convenience copy from scored public rows.

    The raw file remains untouched. Its RMSD pair must exactly duplicate a
    configured seed/sample result before it is excluded.
    """

    extras = [
        row
        for row in manifest
        if row["method"] == "alphafold3"
        and not is_alphafold3_protocol_sample(row["pdb"])
    ]
    if len(extras) != 1:
        raise RuntimeError(
            f"{case}: expected one AlphaFold3 convenience copy, found {len(extras)}"
        )
    extra = extras[0]
    expected_name = f"{case.lower()}_model.pdb"
    if source_basename(extra["pdb"]).lower() != expected_name:
        raise RuntimeError(
            f"{case}: unexpected AlphaFold3 convenience filename "
            f"{source_basename(extra['pdb'])}"
        )

    matching_rows = [
        row
        for row in rmsd_rows
        if row["method"] == "alphafold3"
        and row["structure_id"] == extra["structure_id"]
    ]
    if len(matching_rows) != 1:
        raise RuntimeError(f"{case}: convenience copy has no unique RMSD row")
    removed_rmsd = matching_rows[0]
    duplicate_candidates = [
        row
        for row in rmsd_rows
        if row["method"] == "alphafold3"
        and row["structure_id"] != extra["structure_id"]
        and rmsd_metric_key(row) == rmsd_metric_key(removed_rmsd)
    ]
    if not duplicate_candidates:
        raise RuntimeError(
            f"{case}: AlphaFold3 convenience RMSD is not an exact duplicate"
        )

    filtered_rmsd = [
        row for row in rmsd_rows if row["structure_id"] != extra["structure_id"]
    ]
    filtered_manifest = [
        row for row in manifest if row["structure_id"] != extra["structure_id"]
    ]
    af3_count = sum(row["method"] == "alphafold3" for row in filtered_rmsd)
    if af3_count != 50:
        raise RuntimeError(f"{case}: expected 50 unique AlphaFold3 rows, found {af3_count}")

    excluded_record = {
        **extra,
        "duplicate_of_structure_id": duplicate_candidates[0]["structure_id"],
        "reason": "unseeded convenience copy of a configured seed/sample output",
    }
    return (
        filtered_rmsd,
        filtered_manifest,
        {source_key(extra["method"], extra["pdb"])},
        excluded_record,
        removed_rmsd,
    )


def select_rama_sources(
    case: str,
    public_rows: list[dict[str, str]],
    backup_rows: list[dict[str, str]],
) -> list[tuple[dict[str, str], str]]:
    pools: dict[tuple[str, ...], deque[dict[str, str]]] = {}
    grouped: dict[tuple[str, ...], list[dict[str, str]]] = defaultdict(list)
    for row in backup_rows:
        grouped[rama_match_key(row)].append(row)
    for key, rows in grouped.items():
        pools[key] = deque(sorted(rows, key=lambda row: row["pdb"]))

    selected: list[tuple[dict[str, str], str]] = []
    for row in public_rows:
        pool = pools.get(rama_match_key(row))
        if pool:
            source = pool.popleft()["pdb"]
        else:
            source = row.get("pdb", "")
            if not source:
                raise RuntimeError(f"{case}: Rama row has no recoverable source")
        selected.append((row, source))

    leftovers = sum(len(pool) for pool in pools.values())
    if leftovers:
        raise RuntimeError(f"{case}: {leftovers} backup Rama rows were not consumed")
    return selected


def migrate_rama_rows(
    case: str,
    public_rows: list[dict[str, str]],
    backup_rows: list[dict[str, str]],
    rmsd_manifest: list[dict[str, str]],
    excluded_source_keys: set[tuple[str, str | int]],
) -> tuple[list[dict[str, str]], list[dict[str, str]], list[dict[str, str]]]:
    exact: dict[tuple[str, str | int], str] = {}
    by_basename: dict[tuple[str, str], list[str]] = defaultdict(list)
    for row in rmsd_manifest:
        key = source_key(row["method"], row["pdb"])
        if key in exact:
            raise RuntimeError(f"{case}: duplicate RMSD source key {key}")
        exact[key] = row["structure_id"]
        by_basename[(row["method"], source_basename(row["pdb"]))].append(
            row["structure_id"]
        )

    output: list[dict[str, str]] = []
    retained_legacy: list[dict[str, str]] = []
    excluded_legacy: list[dict[str, str]] = []
    for row, source in select_rama_sources(case, public_rows, backup_rows):
        is_af3_convenience = (
            row["method"] == "alphafold3"
            and not is_alphafold3_protocol_sample(source)
        )
        if (
            source_key(row["method"], source) in excluded_source_keys
            or is_af3_convenience
        ):
            excluded_legacy.append(row)
            continue
        identifier = exact.get(source_key(row["method"], source))
        if identifier is None:
            candidates = by_basename[
                (row["method"], source_basename(source))
            ]
            if len(candidates) != 1:
                raise RuntimeError(
                    f"{case}: unresolved/ambiguous Rama source "
                    f"{row['method']}:{source_basename(source)} ({len(candidates)} matches)"
                )
            identifier = candidates[0]
        output.append(
            {
                **{column: row.get(column, "") for column in RAMA_METRICS},
                "method": row["method"],
                "structure_id": identifier,
            }
        )
        retained_legacy.append(row)

    output.sort(key=lambda row: (row["method"], row["structure_id"]))
    return output, retained_legacy, excluded_legacy


def write_csv_atomic(
    path: Path,
    fieldnames: tuple[str, ...] | list[str],
    rows: list[dict[str, str]],
) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(
        "w", newline="", encoding="utf-8", dir=path.parent, delete=False
    ) as handle:
        temporary = Path(handle.name)
        writer = csv.DictWriter(handle, fieldnames=fieldnames, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    os.replace(temporary, path)


def validate_identifiers(
    case: str,
    rmsd_rows: list[dict[str, str]],
    rama_rows: list[dict[str, str]],
) -> None:
    rmsd_keys = [(row["method"], row["structure_id"]) for row in rmsd_rows]
    rama_keys = [(row["method"], row["structure_id"]) for row in rama_rows]
    if len(rmsd_keys) != len(set(rmsd_keys)):
        raise RuntimeError(f"{case}: duplicate RMSD IDs")
    if len(rama_keys) != len(set(rama_keys)):
        raise RuntimeError(f"{case}: duplicate Rama IDs")
    missing = set(rama_keys).difference(rmsd_keys)
    if missing:
        raise RuntimeError(f"{case}: {len(missing)} Rama IDs lack RMSD rows")
    if any("/" in identifier or "\\" in identifier for _, identifier in rmsd_keys + rama_keys):
        raise RuntimeError(f"{case}: public identifier contains a path separator")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--apply", action="store_true", help="write validated public CSVs")
    parser.add_argument(
        "--recomputed-manifests",
        type=Path,
        help="root containing <case>/rmsd_structure_manifest.csv for recomputed cases",
    )
    parser.add_argument(
        "--private-record-root",
        type=Path,
        default=REPO / "run_records/organization_2026-07-18/identifier_migration",
    )
    args = parser.parse_args()

    validated = []
    for case in CASES:
        public_rmsd_path = REPO / "results" / case / "rmsd_scores.csv"
        public_rama_path = REPO / "results" / case / "rama_scores.csv"
        backup_rmsd_path = REPO / "results_backup" / case / "rmsd_scores.csv"
        backup_rama_path = REPO / "results_backup" / case / "rama_scores.csv"
        public_rmsd = read_csv(public_rmsd_path)
        public_rama = read_csv(public_rama_path)
        if "structure_id" in public_rama[0]:
            raise RuntimeError(f"{case}: Rama table is already migrated")

        manifest_path = (
            args.recomputed_manifests / case / "rmsd_structure_manifest.csv"
            if args.recomputed_manifests
            else Path()
        )
        if args.recomputed_manifests and manifest_path.is_file():
            new_rmsd, rmsd_manifest = load_recomputed_context(
                case, public_rmsd, manifest_path
            )
            mode = "recomputed"
        else:
            backup_rmsd = read_csv(backup_rmsd_path)
            new_rmsd, rmsd_manifest = derived_rmsd_rows(
                case, public_rmsd, backup_rmsd
            )
            mode = "ledger migration"

        (
            new_rmsd,
            rmsd_manifest,
            excluded_source_keys,
            excluded_af3_record,
            removed_rmsd,
        ) = exclude_alphafold3_convenience_duplicate(
            case, new_rmsd, rmsd_manifest
        )

        backup_rama = read_csv(backup_rama_path) if backup_rama_path.is_file() else []
        new_rama, retained_public_rama, excluded_public_rama = migrate_rama_rows(
            case,
            public_rama,
            backup_rama,
            rmsd_manifest,
            excluded_source_keys,
        )
        expected_rama_exclusions = int(
            any(row["method"] == "alphafold3" for row in public_rama)
        )
        if len(excluded_public_rama) != expected_rama_exclusions:
            raise RuntimeError(
                f"{case}: expected {expected_rama_exclusions} excluded AlphaFold3 "
                f"Rama row(s), found {len(excluded_public_rama)}"
            )
        if excluded_public_rama:
            removed_rama_key = (
                excluded_public_rama[0]["method"],
                *(
                    number_token(excluded_public_rama[0].get(column, ""))
                    for column in RAMA_METRICS
                ),
            )
            retained_rama_keys = {
                (
                    row["method"],
                    *(number_token(row.get(column, "")) for column in RAMA_METRICS),
                )
                for row in retained_public_rama
            }
            if removed_rama_key not in retained_rama_keys:
                raise RuntimeError(
                    f"{case}: AlphaFold3 convenience Rama metrics are not duplicated"
                )
        validate_identifiers(case, new_rmsd, new_rama)

        expected_rmsd_metrics = Counter(map(rmsd_metric_key, public_rmsd))
        # The convenience file is an exact metric duplicate, so removing one
        # occurrence from the original multiset must yield the migrated table.
        removed_rmsd_key = rmsd_metric_key(removed_rmsd)
        expected_rmsd_metrics[removed_rmsd_key] -= 1
        if not expected_rmsd_metrics[removed_rmsd_key]:
            del expected_rmsd_metrics[removed_rmsd_key]
        if expected_rmsd_metrics != Counter(map(rmsd_metric_key, new_rmsd)):
            raise RuntimeError(f"{case}: RMSD metrics changed during migration")
        old_rama_metrics = Counter(
            (row["method"], *(number_token(row.get(c, "")) for c in RAMA_METRICS))
            for row in retained_public_rama
        )
        new_rama_metrics = Counter(
            (row["method"], *(number_token(row.get(c, "")) for c in RAMA_METRICS))
            for row in new_rama
        )
        if old_rama_metrics != new_rama_metrics:
            raise RuntimeError(f"{case}: Rama metrics changed during migration")

        validated.append(
            (
                case,
                public_rmsd_path,
                public_rama_path,
                new_rmsd,
                new_rama,
                rmsd_manifest,
                excluded_af3_record,
            )
        )
        print(
            f"{case}: {len(new_rmsd)} RMSD, {len(new_rama)} Rama; "
            f"IDs validated ({mode})"
        )

    if args.apply:
        print("All cases validated; applying public-ID migration and AF3 de-duplication.")
        for (
            case,
            public_rmsd_path,
            public_rama_path,
            new_rmsd,
            new_rama,
            rmsd_manifest,
            excluded_af3_record,
        ) in validated:
            write_csv_atomic(public_rmsd_path, RMSD_COLUMNS, new_rmsd)
            write_csv_atomic(public_rama_path, RAMA_COLUMNS, new_rama)
            record_dir = args.private_record_root / case
            write_csv_atomic(
                record_dir / "rmsd_structure_manifest.csv",
                ("method", "structure_id", "pdb"),
                rmsd_manifest,
            )
            write_csv_atomic(
                record_dir / "excluded_alphafold3_convenience.csv",
                (
                    "method",
                    "structure_id",
                    "pdb",
                    "duplicate_of_structure_id",
                    "reason",
                ),
                [excluded_af3_record],
            )
            print(f"APPLIED {case}")
        print("APPLIED ALL CASES")
    else:
        print("DRY RUN ONLY")


if __name__ == "__main__":
    main()
