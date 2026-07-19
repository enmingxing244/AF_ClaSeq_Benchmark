#!/usr/bin/env python3
"""Render the Supplementary Figure 10 legend as a Word document."""

from __future__ import annotations

import argparse
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import zipfile


REPO = Path(__file__).resolve().parents[1]
COMBINED = REPO / "results/all_combined"
DEFAULT_INPUT = COMBINED / "Supplementary_Figure_10_Legend.md"
DEFAULT_OUTPUT = COMBINED / "Supplementary_Figure_10_Legend.docx"


def validate(path: Path) -> None:
    with zipfile.ZipFile(path) as archive:
        document = archive.read("word/document.xml").decode("utf-8")
    if "Supplementary Fig. 10" not in document:
        raise RuntimeError("legend title is absent from generated DOCX")
    if "40–85" not in document and "40-85" not in document:
        raise RuntimeError("corrected AF-ClaSeq sample range is absent from DOCX")
    if "50 for AlphaFold3" not in document:
        raise RuntimeError("deduplicated AlphaFold3 sample count is absent from DOCX")
    if "m:oMath" not in document:
        raise RuntimeError("cutoff formula was not converted to native Word math")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=DEFAULT_INPUT)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    args = parser.parse_args()

    pandoc = shutil.which("pandoc")
    if not pandoc:
        raise RuntimeError("Pandoc is required to build the Word document")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="figure_legend_docx_") as temp_name:
        temporary = Path(temp_name) / "legend.docx"
        subprocess.run(
            [
                pandoc,
                "--from=gfm+tex_math_dollars",
                "--to=docx",
                str(args.input),
                "--output",
                str(temporary),
            ],
            check=True,
        )
        validate(temporary)
        shutil.copy2(temporary, args.output)
    os.chmod(args.output, 0o644)
    print(f"WROTE {args.output}")


if __name__ == "__main__":
    main()
