#!/usr/bin/env python3
"""Build or verify a checksum ledger for an ignored provenance archive."""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import os
from pathlib import Path


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def collect(root: Path, output: Path, workers: int) -> list[tuple[str, int, str]]:
    output_resolved = output.resolve()
    files = sorted(
        (
            path
            for path in root.rglob("*")
            if path.is_file() and path.resolve() != output_resolved
        ),
        key=lambda path: path.relative_to(root).as_posix(),
    )
    with ThreadPoolExecutor(max_workers=workers) as pool:
        hashes = pool.map(sha256, files)
        return [
            (path.relative_to(root).as_posix(), path.stat().st_size, digest)
            for path, digest in zip(files, hashes)
        ]


def write_atomic(rows: list[tuple[str, int, str]], output: Path) -> None:
    temporary = output.with_suffix(output.suffix + ".tmp")
    with temporary.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["relative_path", "size_bytes", "sha256"])
        writer.writerows(rows)
    os.replace(temporary, output)
    os.chmod(output, 0o600)


def read_rows(path: Path) -> list[tuple[str, int, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        expected = ["relative_path", "size_bytes", "sha256"]
        if reader.fieldnames != expected:
            raise RuntimeError(f"unexpected inventory schema: {reader.fieldnames}")
        return [
            (row["relative_path"], int(row["size_bytes"]), row["sha256"])
            for row in reader
        ]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path, help="Ignored archive directory")
    parser.add_argument(
        "--output",
        type=Path,
        help="Ledger path (default: ROOT/file_inventory_sha256.tsv)",
    )
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()

    root = args.root.resolve()
    output = (
        args.output.resolve()
        if args.output
        else root / "file_inventory_sha256.tsv"
    )
    if not root.is_dir():
        raise SystemExit(f"archive root does not exist: {root}")
    if args.workers < 1:
        raise SystemExit("--workers must be positive")

    rows = collect(root, output, args.workers)
    if args.check:
        if not output.is_file():
            raise SystemExit(f"inventory does not exist: {output}")
        recorded = read_rows(output)
        if recorded != rows:
            raise SystemExit(f"inventory is stale or invalid: {output}")
        print(f"Verified {output} ({len(rows)} files)")
    else:
        output.parent.mkdir(parents=True, exist_ok=True)
        write_atomic(rows, output)
        print(f"Wrote {output} ({len(rows)} files)")


if __name__ == "__main__":
    main()
