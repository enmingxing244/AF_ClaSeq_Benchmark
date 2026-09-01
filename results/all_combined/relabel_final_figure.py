#!/usr/bin/env python3
"""Replace two visible case labels without replotting benchmark points."""

from __future__ import annotations

import argparse
import hashlib
from io import BytesIO
import json
from pathlib import Path
import subprocess
import tempfile

from PIL import Image
from pypdf import PdfReader, PdfWriter
from pypdf.generic import ArrayObject, ContentStream, NameObject, TextStringObject
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen import canvas


REPLACEMENTS = {
    "KAD_ECOLI": "Adenylate kinase",
    "CALM_BOVIN": "Calmodulin",
}
CASE_ROWS = {"KAD_ECOLI": 0, "CALM_BOVIN": 8}
FONT_NAME = "DejaVuSans-Bold-SuppFig10"
FONT_PATH = "/usr/share/fonts/dejavu-sans-fonts/DejaVuSans-Bold.ttf"


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def relabel_pdf(source: Path, output: Path) -> None:
    reader = PdfReader(source)
    if len(reader.pages) != 1:
        raise RuntimeError(f"Expected a one-page figure PDF, found {len(reader.pages)}")
    page = reader.pages[0]
    content = ContentStream(page.get_contents(), reader)
    observed: dict[str, int] = {label: 0 for label in REPLACEMENTS}

    for operands, operator in content.operations:
        if operator != b"TJ" or not operands:
            continue
        parts = operands[0]
        visible = "".join(str(part) for part in parts if isinstance(part, TextStringObject))
        if visible not in REPLACEMENTS:
            continue
        # Remove the old internal identifier. New display text is added below
        # as a normal embedded-font overlay at the exact Matplotlib position.
        operands[0] = ArrayObject()
        observed[visible] += 1

    if observed != {"KAD_ECOLI": 1, "CALM_BOVIN": 1}:
        raise RuntimeError(f"Unexpected label occurrences: {observed}")
    page[NameObject("/Contents")] = content

    width = float(page.mediabox.width)
    height = float(page.mediabox.height)
    pdfmetrics.registerFont(TTFont(FONT_NAME, FONT_PATH))
    font_size = 8.6
    ascent = pdfmetrics.getAscent(FONT_NAME) * font_size / 1000.0
    descent = pdfmetrics.getDescent(FONT_NAME) * font_size / 1000.0
    left, top, bottom = 0.040, 0.935, 0.055
    row_height = (top - bottom) / 14.0

    overlay_buffer = BytesIO()
    overlay_canvas = canvas.Canvas(overlay_buffer, pagesize=(width, height))
    overlay_canvas.setFont(FONT_NAME, font_size)
    for internal, row in CASE_ROWS.items():
        center_y = (top - (row + 0.5) * row_height + 0.012) * height
        baseline_y = center_y - (ascent + descent) / 2.0
        overlay_canvas.drawString(left * width, baseline_y, REPLACEMENTS[internal])
    overlay_canvas.save()
    overlay_buffer.seek(0)
    overlay_page = PdfReader(overlay_buffer).pages[0]
    page.merge_page(overlay_page)

    writer = PdfWriter()
    writer.add_page(page)
    if reader.metadata:
        writer.add_metadata(reader.metadata)
    output.parent.mkdir(parents=True, exist_ok=True)
    temporary = output.with_suffix(output.suffix + ".tmp")
    with temporary.open("wb") as handle:
        writer.write(handle)
    temporary.replace(output)


def render_png(pdf: Path, output: Path) -> None:
    with tempfile.TemporaryDirectory(prefix="suppfig10_labels_") as directory:
        prefix = Path(directory) / "figure"
        subprocess.run(
            ["pdftocairo", "-png", "-r", "600", "-singlefile", str(pdf), str(prefix)],
            check=True,
        )
        rendered = prefix.with_suffix(".png")
        rendered.replace(output)
    with Image.open(output) as image:
        if image.size == (5100, 7801):
            cropped = image.crop((0, 0, 5100, 7800))
            cropped.save(output, format="PNG", optimize=True)
        elif image.size != (5100, 7800):
            raise RuntimeError(f"Unexpected rendered size: {image.size}")


def verify_labels(pdf: Path) -> None:
    with tempfile.TemporaryDirectory(prefix="suppfig10_text_") as directory:
        text_path = Path(directory) / "figure.txt"
        subprocess.run(["pdftotext", str(pdf), str(text_path)], check=True)
        text = text_path.read_text()
    for internal, displayed in REPLACEMENTS.items():
        if displayed not in text:
            raise RuntimeError(f"Displayed label absent from PDF: {displayed}")
        if internal in text:
            raise RuntimeError(f"Internal identifier remains visible in PDF: {internal}")


def update_audit(output_dir: Path, source_pdf_sha256: str) -> None:
    audit_path = output_dir / "figure_audit.json"
    audit = json.loads(audit_path.read_text())
    audit["displayed_case_labels"] = {
        case: REPLACEMENTS.get(case, case) for case in audit["case_totals"]
    }
    audit["display_only_case_label_adjustment"] = (
        "KAD_ECOLI and CALM_BOVIN are displayed as Adenylate kinase and "
        "Calmodulin; internal identifiers and point data are unchanged."
    )
    audit["label_only_revision"] = {
        "source_pdf_sha256": source_pdf_sha256,
        "point_data_recomputed": False,
        "structures_rescored": False,
    }
    audit["artifacts_sha256"]["pdf"] = sha256(
        output_dir / "conformational_landscape_final_8seed.pdf"
    )
    audit["artifacts_sha256"]["png_600dpi"] = sha256(
        output_dir / "conformational_landscape_final_8seed_600dpi.png"
    )
    audit["artifacts_sha256"]["relabel_script"] = sha256(Path(__file__))
    audit_path.write_text(json.dumps(audit, indent=2, ensure_ascii=False) + "\n")

    audit_md = output_dir / "figure_audit.md"
    text = audit_md.read_text()
    anchor = "- Method ordering and colors exactly match the originally supplied figure."
    addition = (
        "- Visible case labels use **Adenylate kinase** and **Calmodulin**; "
        "internal identifiers remain `KAD_ECOLI` and `CALM_BOVIN`.\n"
    )
    if addition.strip() not in text:
        text = text.replace(anchor, addition + anchor)
    audit_md.write_text(text)

    caption = output_dir / "figure_caption.md"
    text = caption.read_text()
    anchor = "Each point represents one finite scored structure, plotted by Cα RMSD to the "
    addition = (
        "The displayed system names use Adenylate kinase and Calmodulin while "
        "the underlying case identifiers remain unchanged. "
    )
    if addition not in text:
        text = text.replace(anchor, addition + anchor)
    caption.write_text(text)

    checksum_files = [
        output_dir / "build_final_8seed_figure.py",
        output_dir / "relabel_final_figure.py",
        output_dir / "conformational_landscape_plotted_points.csv.gz",
        output_dir / "gb98_seed_0_7_selection_ledger.tsv",
        output_dir / "release_input_freeze.tsv",
        output_dir / "panel_point_counts.tsv",
        output_dir / "conformational_landscape_final_8seed.pdf",
        output_dir / "conformational_landscape_final_8seed_600dpi.png",
        audit_path,
        audit_md,
        caption,
    ]
    (output_dir / "SHA256SUMS").write_text(
        "\n".join(f"{sha256(path)}  {path.name}" for path in checksum_files) + "\n"
    )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-pdf", required=True, type=Path)
    parser.add_argument("--output-pdf", required=True, type=Path)
    parser.add_argument("--output-png", required=True, type=Path)
    parser.add_argument("--audit-dir", type=Path)
    args = parser.parse_args()

    source_pdf_sha256 = sha256(args.input_pdf)
    relabel_pdf(args.input_pdf, args.output_pdf)
    verify_labels(args.output_pdf)
    render_png(args.output_pdf, args.output_png)
    if args.audit_dir is not None:
        update_audit(args.audit_dir, source_pdf_sha256)
    print(f"PASS: relabeled PDF: {args.output_pdf}")
    print(f"PASS: relabeled PNG: {args.output_png}")


if __name__ == "__main__":
    main()
