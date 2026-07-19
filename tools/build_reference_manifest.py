#!/usr/bin/env python3
"""Build or verify the public checksum manifest for processed references."""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
from pathlib import Path
import re


REPO = Path(__file__).resolve().parents[1]
OUTPUT = REPO / "manifests/reference_structures.csv"
PDB_LINE = re.compile(r'^\s+pdb:\s*["\']([^"\']+)["\']\s*$', re.MULTILINE)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def render() -> str:
    rows = []
    for config in sorted((REPO / "configs/per_case").glob("*.yaml")):
        paths = PDB_LINE.findall(config.read_text(encoding="utf-8"))
        if len(paths) != 2:
            raise RuntimeError(f"{config}: expected two reference PDB paths")
        for state, logical_path in enumerate(paths, start=1):
            path = REPO / logical_path
            if not path.is_file():
                raise FileNotFoundError(path)
            rows.append(
                {
                    "case": config.stem,
                    "state": f"state{state}",
                    "archive_path": logical_path,
                    "size_bytes": str(path.stat().st_size),
                    "sha256": sha256(path),
                }
            )

    stream = io.StringIO(newline="")
    writer = csv.DictWriter(
        stream,
        fieldnames=("case", "state", "archive_path", "size_bytes", "sha256"),
        lineterminator="\n",
    )
    writer.writeheader()
    writer.writerows(rows)
    return stream.getvalue()


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--write", action="store_true", help="write the manifest")
    mode.add_argument("--check", action="store_true", help="verify the manifest")
    args = parser.parse_args()

    expected = render()
    if args.write:
        OUTPUT.parent.mkdir(parents=True, exist_ok=True)
        OUTPUT.write_text(expected, encoding="utf-8")
        print(f"Wrote {OUTPUT.relative_to(REPO)}")
        return
    observed = OUTPUT.read_text(encoding="utf-8") if OUTPUT.is_file() else ""
    if observed != expected:
        raise SystemExit("reference manifest is missing or out of date")
    print(f"Verified {OUTPUT.relative_to(REPO)}")


if __name__ == "__main__":
    main()
