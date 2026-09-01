#!/usr/bin/env python3
"""Build or verify path-safe per-structure release manifests.

The input provenance ledgers live under the ignored ``run_records/`` boundary
and may contain absolute local paths.  This tool uses those paths only to
reconstruct the logical locator that produced each deterministic public
``structure_id``.  It writes no local path and does not read coordinate files.

Coordinate/trajectory checksums are intentionally left blank in these Git-side
logical-ID manifests.  The external v1 release records authoritative object
hashes in ``SOURCE_INVENTORY.tsv.gz`` and joins plotted keys to them in
``PLOTTED_SOURCE_MAP.tsv.gz``.
"""

from __future__ import annotations

import argparse
import csv
import io
import os
from pathlib import Path, PurePosixPath
import sys
import tempfile


REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
from structure_ids import logical_source_locator, stable_structure_id  # noqa: E402


CASES = (
    "ABL1",
    "AtaR",
    "CALM_BOVIN",
    "GB98",
    "GLP1R",
    "HRAS",
    "KAD_ECOLI",
    "KaiB",
    "MurJ",
    "PPAC",
    "RfaH",
    "T1214",
    "XCL1",
    "pfMATE",
)
OUTPUT_COLUMNS = (
    "case",
    "method",
    "structure_id",
    "logical_source_locator",
    "source_sha256",
)
DEFAULT_PROVENANCE_ROOT = (
    REPO / "run_records/public_release_2026-09-01/identifier_migration"
)
DEFAULT_OUTPUT_ROOT = REPO / "manifests/structures"


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8-sig") as handle:
        return list(csv.DictReader(handle))


def _candidate_roots(rows: list[dict[str, str]]) -> list[Path]:
    """Return increasingly broad roots that could have defined relative keys."""

    common = Path(os.path.commonpath([str(Path(row["pdb"]).parent) for row in rows]))
    return [common, *common.parents]


def derive_source_root(method: str, rows: list[dict[str, str]]) -> Path | None:
    """Recover and verify the source root used by deterministic IDs."""

    if method == "bioemu":
        for row in rows:
            observed = stable_structure_id(method, row["pdb"])
            if observed != row["structure_id"]:
                raise RuntimeError(
                    f"{method}: {row['structure_id']} does not match BioEmu frame locator"
                )
        return None

    for root in _candidate_roots(rows):
        if all(
            stable_structure_id(method, row["pdb"], root) == row["structure_id"]
            for row in rows
        ):
            return root
    raise RuntimeError(
        f"{method}: no common source root regenerates all deterministic identifiers"
    )


def validate_locator(method: str, locator: str) -> None:
    """Reject absolute, parent-traversing, or method-mismatched public locators."""

    if not locator or "\\" in locator:
        raise RuntimeError(f"unsafe logical source locator: {locator!r}")
    path = PurePosixPath(locator)
    if path.is_absolute() or ".." in path.parts or path.parts[0] != method:
        raise RuntimeError(f"unsafe logical source locator: {locator!r}")


def build_case_rows(
    case: str,
    provenance_root: Path,
) -> list[dict[str, str]]:
    public_path = REPO / "results" / case / "rmsd_scores.csv"
    private_path = provenance_root / case / "rmsd_structure_manifest.csv"
    if not public_path.is_file():
        raise FileNotFoundError(f"missing public RMSD table: {public_path}")
    if not private_path.is_file():
        raise FileNotFoundError(f"missing private source manifest: {private_path}")

    public_rows = read_csv(public_path)
    private_rows = read_csv(private_path)
    required_public = {"method", "structure_id"}
    required_private = {"method", "structure_id", "pdb"}
    if public_rows and not required_public.issubset(public_rows[0]):
        raise RuntimeError(f"{case}: public RMSD table lacks method/structure_id")
    if private_rows and not required_private.issubset(private_rows[0]):
        raise RuntimeError(f"{case}: private manifest lacks method/structure_id/pdb")

    public_keys = [(row["method"], row["structure_id"]) for row in public_rows]
    private_keys = [(row["method"], row["structure_id"]) for row in private_rows]
    if len(public_keys) != len(set(public_keys)):
        raise RuntimeError(f"{case}: duplicate public RMSD identifiers")
    if len(private_keys) != len(set(private_keys)):
        raise RuntimeError(f"{case}: duplicate private provenance identifiers")
    if set(public_keys) != set(private_keys) or len(public_keys) != len(private_keys):
        missing = sorted(set(public_keys).difference(private_keys))[:5]
        extra = sorted(set(private_keys).difference(public_keys))[:5]
        raise RuntimeError(
            f"{case}: public/private key mismatch; missing={missing}, extra={extra}"
        )

    public_key_set = set(public_keys)
    by_method: dict[str, list[dict[str, str]]] = {}
    for row in private_rows:
        by_method.setdefault(row["method"], []).append(row)

    output: list[dict[str, str]] = []
    seen_locators: set[tuple[str, str]] = set()
    for method, method_rows in sorted(by_method.items()):
        source_root = derive_source_root(method, method_rows)
        for row in method_rows:
            locator = logical_source_locator(method, row["pdb"], source_root)
            validate_locator(method, locator)
            regenerated = stable_structure_id(method, row["pdb"], source_root)
            if regenerated != row["structure_id"]:
                raise RuntimeError(
                    f"{case}/{method}: failed to regenerate {row['structure_id']}"
                )
            locator_key = (method, locator)
            if locator_key in seen_locators:
                raise RuntimeError(f"{case}: duplicate logical locator {locator!r}")
            seen_locators.add(locator_key)
            key = (method, row["structure_id"])
            if key not in public_key_set:
                raise RuntimeError(f"{case}: private-only identifier {key!r}")
            output.append(
                {
                    "case": case,
                    "method": method,
                    "structure_id": row["structure_id"],
                    "logical_source_locator": locator,
                    # Object hashes live in the external archive inventory.
                    "source_sha256": "",
                }
            )

    output.sort(key=lambda row: (row["method"], row["structure_id"]))
    if len(output) != len(public_rows):
        raise RuntimeError(
            f"{case}: output coverage {len(output)} != public RMSD rows {len(public_rows)}"
        )
    return output


def render(rows: list[dict[str, str]]) -> str:
    stream = io.StringIO(newline="")
    writer = csv.DictWriter(stream, fieldnames=OUTPUT_COLUMNS, lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return stream.getvalue()


def write_atomic(path: Path, content: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(
        "w", encoding="utf-8", dir=path.parent, delete=False
    ) as handle:
        temporary = Path(handle.name)
        handle.write(content)
    os.replace(temporary, path)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--write", action="store_true")
    mode.add_argument("--check", action="store_true")
    parser.add_argument(
        "--provenance-root",
        type=Path,
        default=DEFAULT_PROVENANCE_ROOT,
        help="ignored root containing <case>/rmsd_structure_manifest.csv",
    )
    parser.add_argument(
        "--output-root",
        type=Path,
        default=DEFAULT_OUTPUT_ROOT,
        help="public output directory (default: manifests/structures)",
    )
    args = parser.parse_args()

    total = 0
    for case in CASES:
        content = render(build_case_rows(case, args.provenance_root))
        output = args.output_root / f"{case}.csv"
        row_count = content.count("\n") - 1
        total += row_count
        if args.write:
            write_atomic(output, content)
            print(f"Wrote {output.relative_to(REPO)} ({row_count} rows)")
        else:
            observed = output.read_text(encoding="utf-8") if output.is_file() else ""
            if observed != content:
                raise SystemExit(f"structure manifest is missing or out of date: {output}")
            print(f"Verified {output.relative_to(REPO)} ({row_count} rows)")
    action = "Wrote" if args.write else "Verified"
    print(f"{action} {len(CASES)} structure manifests ({total} rows total)")


if __name__ == "__main__":
    main()
