#!/usr/bin/env python3
"""Build or verify SHA-256 checksums for every public result artifact."""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
from pathlib import Path


REPO = Path(__file__).resolve().parents[1]
RESULTS = REPO / "results"
OUTPUT = REPO / "manifests/public_results.csv"
FORBIDDEN_SUFFIXES = {".err", ".log", ".out", ".pyc", ".sbatch"}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def render() -> str:
    rows = []
    for path in sorted(candidate for candidate in RESULTS.rglob("*") if candidate.is_file()):
        if path.suffix.lower() in FORBIDDEN_SUFFIXES or "__pycache__" in path.parts:
            raise RuntimeError(f"noncanonical file remains under results: {path}")
        rows.append(
            {
                "path": path.relative_to(REPO).as_posix(),
                "size_bytes": str(path.stat().st_size),
                "sha256": sha256(path),
            }
        )

    stream = io.StringIO(newline="")
    writer = csv.DictWriter(
        stream,
        fieldnames=("path", "size_bytes", "sha256"),
        lineterminator="\n",
    )
    writer.writeheader()
    writer.writerows(rows)
    return stream.getvalue()


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--write", action="store_true")
    mode.add_argument("--check", action="store_true")
    args = parser.parse_args()

    expected = render()
    if args.write:
        OUTPUT.parent.mkdir(parents=True, exist_ok=True)
        OUTPUT.write_text(expected, encoding="utf-8")
        print(f"Wrote {OUTPUT.relative_to(REPO)}")
        return
    observed = OUTPUT.read_text(encoding="utf-8") if OUTPUT.is_file() else ""
    if observed != expected:
        raise SystemExit("public result manifest is missing or out of date")
    print(f"Verified {OUTPUT.relative_to(REPO)}")


if __name__ == "__main__":
    main()
