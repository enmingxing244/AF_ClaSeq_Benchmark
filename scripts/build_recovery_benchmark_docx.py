#!/usr/bin/env python3
"""Build a journal-style, portrait-Letter Word table for the benchmark.

The output uses an ICLR/Nature-like long-table structure: one method per row,
seven-method system blocks, two-tier state headers, atomic numeric cells, and
sparse horizontal rules. State-specific recovery denominators are shown inside
each state block, which keeps the table compact and correctly represents the
separate AF-ClaSeq Pure State 1 and Pure State 2 ensembles.
"""

from __future__ import annotations

import argparse
import csv
import html
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import zipfile
import xml.etree.ElementTree as ET

from reportlab.lib import colors
from reportlab.lib.enums import TA_CENTER, TA_LEFT
from reportlab.lib.pagesizes import letter
from reportlab.lib.styles import ParagraphStyle
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import LongTable, Paragraph, SimpleDocTemplate, Spacer, TableStyle


REPO = Path(__file__).resolve().parents[1]
RESULTS = REPO / "results" / "all_combined"
INPUT = RESULTS / "recovery_benchmark_by_method.csv"
OUTPUT = RESULTS / "Supplementary_Table_Conformational_State_Recovery_Benchmark_Portrait_Letter.docx"

CASE_ORDER = [
    "KAD_ECOLI", "ABL1", "GLP1R", "KaiB", "GB98", "AtaR", "HRAS",
    "PPAC", "CALM_BOVIN", "RfaH", "XCL1", "T1214", "MurJ", "pfMATE",
]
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

# US Letter portrait content width with Word's 0.5-inch "Narrow" margins.
# The shared N column is deliberately omitted: each state reports n/N (%) so
# AF-ClaSeq's independently generated Pure State 1 and Pure State 2 ensembles
# can use their correct state-specific denominators.
COLUMN_WIDTHS = [1900, 1250, 1500, 1000, 800, 1500, 1000, 800, 1050]
TABLE_WIDTH = sum(COLUMN_WIDTHS)

W = "http://schemas.openxmlformats.org/wordprocessingml/2006/main"
NS = {"w": W}
ET.register_namespace("w", W)


def qn(name: str) -> str:
    prefix, local = name.split(":", 1)
    if prefix != "w":
        raise ValueError(name)
    return f"{{{W}}}{local}"


def child(parent: ET.Element, tag: str) -> ET.Element:
    found = parent.find(f"w:{tag}", NS)
    if found is None:
        found = ET.SubElement(parent, qn(f"w:{tag}"))
    return found


def set_val(element: ET.Element, value: str) -> None:
    element.set(qn("w:val"), value)


def state_denominator(row: dict[str, str], state: int) -> int:
    """Return a state-specific denominator, with legacy-table fallback."""
    value = row.get(f"state{state}_n_generated") or row.get("n_generated")
    if value is None or value == "":
        raise RuntimeError(
            f"Missing State {state} denominator for {row.get('case')}/{row.get('entry')}"
        )
    denominator = int(float(value))
    if denominator <= 0:
        raise RuntimeError(
            f"Non-positive State {state} denominator for "
            f"{row.get('case')}/{row.get('entry')}: {value}"
        )
    return denominator


def load_rows() -> dict[tuple[str, str], dict[str, str]]:
    with INPUT.open(newline="") as handle:
        rows = list(csv.DictReader(handle))
    # Recompute displayed/ranked rates from n/N. This prevents a stale pooled
    # percentage from surviving when state-specific denominator columns exist.
    for row in rows:
        for state in (1, 2):
            denominator = state_denominator(row, state)
            passed = int(float(row[f"state{state}_pass_n"]))
            if passed < 0 or passed > denominator:
                raise RuntimeError(
                    f"Invalid State {state} recovery count for "
                    f"{row.get('case')}/{row.get('entry')}: {passed}/{denominator}"
                )
            row[f"state{state}_success_rate_pct"] = str(100.0 * passed / denominator)
    indexed = {(row["case"], row["entry"]): row for row in rows}
    expected = {(case, method) for case in CASE_ORDER for method in METHOD_ORDER}
    if set(indexed) != expected:
        missing = sorted(expected - set(indexed))
        extra = sorted(set(indexed) - expected)
        raise RuntimeError(f"Unexpected table keys; missing={missing}, extra={extra}")
    return indexed


def rank_methods(
    indexed: dict[tuple[str, str], dict[str, str]],
    case: str,
    column: str,
    *,
    higher_is_better: bool,
    valid_status_column: str | None = None,
    positive_only: bool = False,
) -> dict[str, str]:
    values: dict[str, float] = {}
    for method in METHOD_ORDER:
        row = indexed[(case, method)]
        if valid_status_column and row[valid_status_column] != "complete":
            continue
        value = float(row[column])
        if positive_only and value <= 0:
            continue
        values[method] = value
    distinct = sorted(set(values.values()), reverse=higher_is_better)
    marks: dict[str, str] = {}
    if distinct:
        for method, value in values.items():
            if value == distinct[0]:
                marks[method] = "best"
            elif len(distinct) > 1 and value == distinct[1]:
                marks[method] = "second"
    return marks


def build_rankings(
    indexed: dict[tuple[str, str], dict[str, str]],
) -> dict[tuple[str, int, str, str], str]:
    rankings: dict[tuple[str, int, str, str], str] = {}
    for case in CASE_ORDER:
        for state in (1, 2):
            definitions = {
                "recovery": (
                    f"state{state}_success_rate_pct",
                    True,
                    None,
                    True,
                ),
                "rmsd": (
                    f"best_rmsd_state{state}_A",
                    False,
                    None,
                    False,
                ),
            }
            for metric, (column, higher, status_column, positive_only) in definitions.items():
                marks = rank_methods(
                    indexed,
                    case,
                    column,
                    higher_is_better=higher,
                    valid_status_column=status_column,
                    positive_only=positive_only,
                )
                for method, mark in marks.items():
                    rankings[(case, state, metric, method)] = mark
    return rankings


def emphasize(text: str, mark: str | None) -> str:
    escaped = html.escape(text)
    if mark == "best":
        return f"<strong>{escaped}</strong>"
    if mark == "second":
        return f"<u>{escaped}</u>"
    return escaped


def rama_value(row: dict[str, str], state: int) -> str:
    status = row[f"state{state}_rama_status"]
    if status == "no_hits":
        # The user-requested zero sentinel is retained and explicitly footnoted.
        return "0.00†"
    if status == "unavailable_source":
        return "NA‡"
    return f"{float(row[f'state{state}_mean_abs_rama_z']):.2f}"


def system_cell(row: dict[str, str]) -> str:
    return (
        f"<strong>{html.escape(row['case'])}</strong><br>"
        f"S1: {html.escape(row['state1'])}<br>"
        f"S2: {html.escape(row['state2'])}<br>"
        f"τ = {float(row['cutoff_A']):.3f} Å"
    )


def metric_cells(
    row: dict[str, str],
    state: int,
    rankings: dict[tuple[str, int, str, str], str],
) -> list[str]:
    case = row["case"]
    method = row["entry"]
    denominator = state_denominator(row, state)
    passed = int(float(row[f"state{state}_pass_n"]))
    recovery_rate = 100.0 * passed / denominator
    recovered = (
        f"{passed:,}/{denominator:,} "
        f"({recovery_rate:.2f})"
    )
    rmsd = f"{float(row[f'best_rmsd_state{state}_A']):.2f}"
    return [
        emphasize(recovered, rankings.get((case, state, "recovery", method))),
        emphasize(rmsd, rankings.get((case, state, "rmsd", method))),
        html.escape(rama_value(row, state)),
    ]


def build_html(indexed: dict[tuple[str, str], dict[str, str]]) -> str:
    rankings = build_rankings(indexed)
    body: list[str] = []
    for case in CASE_ORDER:
        for method_index, method in enumerate(METHOD_ORDER):
            row = indexed[(case, method)]
            cells: list[str] = []
            if method_index == 0:
                cells.append(
                    f'<td class="system" rowspan="{len(METHOD_ORDER)}">{system_cell(row)}</td>'
                )
            method_label = html.escape(METHOD_LABELS[method])
            if method == "af_claseq":
                method_label = f"<strong>{method_label}</strong>"
            cells.extend(
                [
                    f'<td class="method">{method_label}</td>',
                ]
            )
            cells.extend(
                f'<td class="number">{value}</td>'
                for value in metric_cells(row, 1, rankings)
            )
            cells.extend(
                f'<td class="number">{value}</td>'
                for value in metric_cells(row, 2, rankings)
            )
            cells.append(
                f'<td class="both">{html.escape(row["both_states_recovered"])}</td>'
            )
            classes = []
            if method_index == 0:
                classes.append("system-start")
            if method == "af_claseq":
                classes.append("af-claseq")
            class_attribute = f' class="{" ".join(classes)}"' if classes else ""
            body.append(f"<tr{class_attribute}>" + "".join(cells) + "</tr>")

    return f"""<!DOCTYPE html>
<html>
<head>
<meta charset="utf-8"><title>Conformational-state recovery benchmark</title>
<style>
@page {{ size: Letter portrait; margin: 0.5in; }}
body {{ font-family: Arial, Helvetica, sans-serif; color: #000; margin: 0; }}
.caption {{ font-size: 8.5pt; margin: 0 0 5pt 0; }}
table {{ border-collapse: collapse; table-layout: fixed; width: 100%; font-size: 7pt; }}
col.system {{ width: 17.59%; }} col.method {{ width: 11.57%; }}
col.recovered {{ width: 13.89%; }} col.rmsd {{ width: 9.26%; }}
col.rama {{ width: 7.41%; }} col.both {{ width: 9.72%; }}
thead {{ display: table-header-group; }}
th, td {{ border: 0; padding: 1.5pt 2.2pt; vertical-align: middle; }}
th {{ text-align: center; font-weight: 700; line-height: 1.08; }}
td {{ text-align: center; line-height: 1.12; }}
td.system, td.method {{ text-align: left; }}
thead tr:first-child th {{ border-top: 1.2pt solid #000; }}
thead tr:last-child th {{ border-bottom: 0.8pt solid #000; }}
tbody tr.system-start td {{ border-top: 0.45pt solid #666; }}
tbody tr.af-claseq td {{ border-top: 0.3pt solid #999; }}
tbody tr:last-child td {{ border-bottom: 1.2pt solid #000; }}
tbody {{ break-inside: avoid-page; }}
.notes {{ font-size: 6.5pt; line-height: 1.2; margin: 3pt 0 0 0; }}
</style>
</head>
<body>
<p class="caption"><strong>Supplementary Table 1 | Quantitative comparison of conformational-state recovery across seven methods and fourteen benchmark systems</strong></p>
<table>
<colgroup>
<col class="system"><col class="method">
<col class="recovered"><col class="rmsd"><col class="rama">
<col class="recovered"><col class="rmsd"><col class="rama"><col class="both">
</colgroup>
<thead>
<tr>
<th rowspan="2">System and reference states</th>
<th rowspan="2">Method</th>
<th colspan="3">State 1</th>
<th colspan="3">State 2</th>
<th rowspan="2">Both states</th>
</tr>
<tr>
<th>Recovery n/N (%) ↑</th><th>Best Cα RMSD (Å) ↓</th><th>Mean |Rama-Z|</th>
<th>Recovery n/N (%) ↑</th><th>Best Cα RMSD (Å) ↓</th><th>Mean |Rama-Z|</th>
</tr>
</thead>
<tbody>{''.join(body)}</tbody>
</table>
<p class="notes"><strong>Notes.</strong> A structure was recovered for a state when its Cα RMSD to that reference was ≤ τ<sub>case</sub>, where τ<sub>case</sub> = min(5.0 Å, D<sub>12</sub>/2). When the two states used different RMSD definitions, the smaller directional reference-to-reference RMSD was used for D<sub>12</sub>. Recovery n/N (%) reports the recovered count over the state-specific ensemble denominator; best RMSD is the minimum within that same ensemble.</p>
<p class="notes">Mean |Rama-Z| is the mean absolute whole-structure Rama-Z among structures recovered for the indicated state and is not rank-emphasized because it is conditional on the recovered subset. Bold and underlined numerical entries denote the best and second-best values, respectively, within a system and state; ties share the same emphasis. Unequal N should be considered when interpreting best-of-N RMSD.</p>
<p class="notes">For methods that evaluate one ensemble against both references, the same N applies to both state columns. AF-ClaSeq Pure State 1 and Pure State 2 are separate targeted ensembles: State 1 recovery, best RMSD, and Rama-Z use the Pure State 1 ensemble and its denominator, whereas the corresponding State 2 metrics use the Pure State 2 ensemble and its denominator; the two denominators are not pooled. “Both states” means that the method contains at least one recovered structure for each reference; it does not require a single structure to satisfy both criteria. †0.00 is a reporting sentinel indicating that no structure passed the recovery criterion, not a Rama-Z score. ‡NA indicates that passing structures were identified but their original coordinates were unavailable for Rama-Z calculation.</p>
</body>
</html>
"""


def set_run_font(
    run: ET.Element,
    size: int,
    *,
    bold: bool | None = None,
    color: str = "000000",
) -> None:
    rpr = child(run, "rPr")
    fonts = child(rpr, "rFonts")
    for attribute in ["ascii", "hAnsi", "eastAsia", "cs"]:
        fonts.set(qn(f"w:{attribute}"), "Arial")
    set_val(child(rpr, "sz"), str(size))
    set_val(child(rpr, "szCs"), str(size))
    set_val(child(rpr, "color"), color)
    if bold is not None:
        set_val(child(rpr, "b"), "1" if bold else "0")


def set_cell_width(cell_element: ET.Element, width: int) -> None:
    tcpr = child(cell_element, "tcPr")
    tcw = child(tcpr, "tcW")
    tcw.set(qn("w:w"), str(width))
    tcw.set(qn("w:type"), "dxa")


def set_cell_border(
    cell_element: ET.Element,
    side: str,
    *,
    value: str,
    size: int = 0,
    color: str = "000000",
) -> None:
    tcpr = child(cell_element, "tcPr")
    borders = child(tcpr, "tcBorders")
    border = child(borders, side)
    set_val(border, value)
    border.set(qn("w:sz"), str(size))
    border.set(qn("w:color"), color)
    border.set(qn("w:space"), "0")


def set_vertical_alignment(cell_element: ET.Element, value: str) -> None:
    set_val(child(child(cell_element, "tcPr"), "vAlign"), value)


def cell_span(cell_element: ET.Element) -> int:
    span = cell_element.find("w:tcPr/w:gridSpan", NS)
    return int(span.get(qn("w:val"))) if span is not None else 1


def logical_cells(row: ET.Element) -> list[tuple[int, int, ET.Element]]:
    logical_column = 0
    cells: list[tuple[int, int, ET.Element]] = []
    for cell_element in row.findall("w:tc", NS):
        span = cell_span(cell_element)
        cells.append((logical_column, span, cell_element))
        logical_column += span
    return cells


def set_row_height(row: ET.Element, height: int, rule: str = "atLeast") -> None:
    trpr = child(row, "trPr")
    tr_height = child(trpr, "trHeight")
    tr_height.set(qn("w:val"), str(height))
    tr_height.set(qn("w:hRule"), rule)


def style_cell_paragraphs(
    cell_element: ET.Element,
    *,
    font_size: int,
    bold: bool | None,
    alignment: str,
    keep_next: bool,
) -> None:
    for paragraph in cell_element.findall(".//w:p", NS):
        ppr = child(paragraph, "pPr")
        spacing = child(ppr, "spacing")
        spacing.set(qn("w:before"), "0")
        spacing.set(qn("w:after"), "0")
        spacing.set(qn("w:line"), "200")
        spacing.set(qn("w:lineRule"), "atLeast")
        set_val(child(ppr, "jc"), alignment)
        set_val(child(ppr, "keepLines"), "1")
        if keep_next:
            set_val(child(ppr, "keepNext"), "1")
        for run in paragraph.findall("w:r", NS):
            set_run_font(run, size=font_size, bold=bold)


def style_document_xml(xml_bytes: bytes) -> bytes:
    root = ET.fromstring(xml_bytes)
    body = root.find("w:body", NS)
    if body is None:
        raise RuntimeError("DOCX body not found")

    sectpr = body.find("w:sectPr", NS)
    if sectpr is None:
        sectpr = ET.SubElement(body, qn("w:sectPr"))
    pgsz = child(sectpr, "pgSz")
    pgsz.set(qn("w:w"), "12240")
    pgsz.set(qn("w:h"), "15840")
    pgsz.set(qn("w:orient"), "portrait")
    pgmar = child(sectpr, "pgMar")
    for name, value in {
        "top": "720", "right": "720", "bottom": "720", "left": "720",
        "header": "360", "footer": "360", "gutter": "0",
    }.items():
        pgmar.set(qn(f"w:{name}"), value)

    table = body.find("w:tbl", NS)
    if table is None:
        raise RuntimeError("Benchmark table not found in generated DOCX")
    table_pr = child(table, "tblPr")
    table_width = child(table_pr, "tblW")
    table_width.set(qn("w:w"), str(TABLE_WIDTH))
    table_width.set(qn("w:type"), "dxa")
    set_val(child(table_pr, "tblLayout"), "fixed")

    margins = child(table_pr, "tblCellMar")
    for side in ["top", "left", "bottom", "right"]:
        margin = child(margins, side)
        margin.set(qn("w:w"), "45")
        margin.set(qn("w:type"), "dxa")

    # Remove the spreadsheet-style grid: journal rules are applied per row.
    borders = child(table_pr, "tblBorders")
    for border_name in ["top", "left", "bottom", "right", "insideH", "insideV"]:
        border = child(borders, border_name)
        set_val(border, "nil")
        border.set(qn("w:sz"), "0")

    grid = child(table, "tblGrid")
    for existing in list(grid):
        grid.remove(existing)
    for width in COLUMN_WIDTHS:
        column = ET.SubElement(grid, qn("w:gridCol"))
        column.set(qn("w:w"), str(width))

    rows = table.findall("w:tr", NS)
    expected_rows = 2 + len(CASE_ORDER) * len(METHOD_ORDER)
    if len(rows) != expected_rows:
        raise RuntimeError(f"Expected {expected_rows} table rows, found {len(rows)}")

    for row_index, row in enumerate(rows):
        trpr = child(row, "trPr")
        set_val(child(trpr, "cantSplit"), "1")
        header = row_index < 2
        if header:
            set_val(child(trpr, "tblHeader"), "1")
            set_row_height(row, 320 if row_index == 0 else 600)
        else:
            set_row_height(row, 270)

        body_index = row_index - 2
        method_index = body_index % len(METHOD_ORDER) if not header else -1
        group_start = not header and method_index == 0
        af_claseq_row = not header and method_index == len(METHOD_ORDER) - 1
        final_row = row_index == len(rows) - 1

        cells = logical_cells(row)
        if sum(span for _, span, _ in cells) != len(COLUMN_WIDTHS):
            raise RuntimeError(f"Row {row_index} does not span nine logical columns")
        for logical_column, span, cell_element in cells:
            width = sum(COLUMN_WIDTHS[logical_column:logical_column + span])
            set_cell_width(cell_element, width)
            set_vertical_alignment(cell_element, "center")

            for side in ["top", "left", "bottom", "right"]:
                set_cell_border(cell_element, side, value="nil")
            if row_index == 0:
                set_cell_border(cell_element, "top", value="single", size=14)
            if row_index == 1:
                set_cell_border(cell_element, "bottom", value="single", size=10)
            if group_start:
                set_cell_border(cell_element, "top", value="single", size=6, color="7F7F7F")
            if af_claseq_row:
                set_cell_border(cell_element, "top", value="single", size=4, color="A6A6A6")
            if final_row:
                set_cell_border(cell_element, "bottom", value="single", size=14)

            alignment = "left" if logical_column in (0, 1) and not header else "center"
            style_cell_paragraphs(
                cell_element,
                font_size=14,
                bold=True if header else None,
                alignment=alignment,
                keep_next=not header and not af_claseq_row,
            )

    table_position = list(body).index(table)
    for paragraph in body.findall("w:p", NS):
        position = list(body).index(paragraph)
        text = "".join(node.text or "" for node in paragraph.findall(".//w:t", NS))
        ppr = child(paragraph, "pPr")
        spacing = child(ppr, "spacing")
        spacing.set(qn("w:before"), "0")
        spacing.set(qn("w:after"), "90" if position < table_position else "25")
        spacing.set(qn("w:line"), "220")
        spacing.set(qn("w:lineRule"), "atLeast")
        if position < table_position:
            set_val(child(ppr, "keepNext"), "1")
        for run in paragraph.findall("w:r", NS):
            set_run_font(run, size=17 if position < table_position else 13)
        if text.startswith("Supplementary Table 1"):
            for run in paragraph.findall("w:r", NS):
                set_run_font(run, size=17, bold=True)

    return ET.tostring(root, encoding="utf-8", xml_declaration=True)


def style_docx(source: Path, destination: Path) -> None:
    temporary = destination.with_suffix(".tmp.docx")
    with zipfile.ZipFile(source, "r") as zin, zipfile.ZipFile(
        temporary, "w", compression=zipfile.ZIP_DEFLATED
    ) as zout:
        for info in zin.infolist():
            data = zin.read(info.filename)
            if info.filename == "word/document.xml":
                data = style_document_xml(data)
            zout.writestr(info, data)
    os.replace(temporary, destination)


def validate_docx(path: Path) -> None:
    with zipfile.ZipFile(path, "r") as archive:
        bad = archive.testzip()
        if bad is not None:
            raise RuntimeError(f"Corrupt DOCX member: {bad}")
        root = ET.fromstring(archive.read("word/document.xml"))
    table = root.find(".//w:tbl", NS)
    rows = table.findall("w:tr", NS) if table is not None else []
    expected_rows = 2 + len(CASE_ORDER) * len(METHOD_ORDER)
    if len(rows) != expected_rows:
        raise RuntimeError(f"DOCX validation found {len(rows)} rows; expected {expected_rows}")
    for row_index, row in enumerate(rows):
        if sum(span for _, span, _ in logical_cells(row)) != 9:
            raise RuntimeError(f"DOCX row {row_index} does not span nine columns")
    for row in rows[:2]:
        header_properties = row.find("w:trPr", NS)
        if header_properties is None or header_properties.find("w:tblHeader", NS) is None:
            raise RuntimeError("DOCX validation did not find both repeating header rows")
    layout = table.find("w:tblPr/w:tblLayout", NS) if table is not None else None
    if layout is None or layout.get(qn("w:val")) != "fixed":
        raise RuntimeError("DOCX validation did not find fixed table layout")
    table_width = table.find("w:tblPr/w:tblW", NS) if table is not None else None
    if table_width is None or table_width.get(qn("w:w")) != str(TABLE_WIDTH):
        raise RuntimeError("DOCX validation did not find the 7.5-inch table width")
    grid_widths = [
        int(column.get(qn("w:w")))
        for column in table.findall("w:tblGrid/w:gridCol", NS)
    ]
    if grid_widths != COLUMN_WIDTHS:
        raise RuntimeError(
            f"DOCX validation found unexpected column widths: {grid_widths}"
        )
    sectpr = root.find(".//w:sectPr", NS)
    pgsz = sectpr.find("w:pgSz", NS) if sectpr is not None else None
    if (
        pgsz is None
        or pgsz.get(qn("w:w")) != "12240"
        or pgsz.get(qn("w:h")) != "15840"
        or pgsz.get(qn("w:orient")) != "portrait"
    ):
        raise RuntimeError("DOCX validation did not find US Letter portrait geometry")
    pgmar = sectpr.find("w:pgMar", NS) if sectpr is not None else None
    if pgmar is None or any(
        pgmar.get(qn(f"w:{side}")) != expected
        for side, expected in {
            "top": "720", "right": "720", "bottom": "720", "left": "720",
            "header": "360", "footer": "360",
        }.items()
    ):
        raise RuntimeError("DOCX validation did not find 0.5-inch Narrow margins")
    document_text = "".join(node.text or "" for node in root.findall(".//w:t", NS))
    for required in [
        "Supplementary Table 1", "State 1", "State 2", "n/N (%)", "MurJ",
    ]:
        if required not in document_text:
            raise RuntimeError(f"DOCX validation did not find required text: {required}")


def register_pdf_fonts() -> tuple[str, str]:
    # Liberation Sans is metrically compatible with Arial and is embedded in
    # the PDF so Greek symbols and footnote marks remain portable.
    regular_path = Path("/usr/share/fonts/liberation-sans/LiberationSans-Regular.ttf")
    bold_path = Path("/usr/share/fonts/liberation-sans/LiberationSans-Bold.ttf")
    if not regular_path.exists() or not bold_path.exists():
        return "Helvetica", "Helvetica-Bold"
    regular_name = "RecoveryTableSans"
    bold_name = "RecoveryTableSans-Bold"
    if regular_name not in pdfmetrics.getRegisteredFontNames():
        pdfmetrics.registerFont(TTFont(regular_name, regular_path))
        pdfmetrics.registerFont(TTFont(bold_name, bold_path))
        pdfmetrics.registerFontFamily(
            regular_name,
            normal=regular_name,
            bold=bold_name,
            italic=regular_name,
            boldItalic=bold_name,
        )
    return regular_name, bold_name


def reportlab_markup(text: str) -> str:
    return (
        text.replace("<strong>", "<b>")
        .replace("</strong>", "</b>")
        .replace("<br>", "<br/>")
    )


def build_pdf(
    indexed: dict[tuple[str, str], dict[str, str]],
    output: Path,
) -> int:
    regular_font, bold_font = register_pdf_fonts()
    page_width, page_height = letter
    margin = 36
    available_width = page_width - 2 * margin
    column_widths = [available_width * width / TABLE_WIDTH for width in COLUMN_WIDTHS]

    body_style = ParagraphStyle(
        "BenchmarkBody",
        fontName=regular_font,
        fontSize=6.4,
        leading=7.25,
        alignment=TA_CENTER,
        spaceAfter=0,
        spaceBefore=0,
    )
    left_style = ParagraphStyle(
        "BenchmarkLeft",
        parent=body_style,
        alignment=TA_LEFT,
    )
    header_style = ParagraphStyle(
        "BenchmarkHeader",
        parent=body_style,
        fontName=bold_font,
        fontSize=6.3,
        leading=7.0,
    )
    caption_style = ParagraphStyle(
        "BenchmarkCaption",
        fontName=bold_font,
        fontSize=8.5,
        leading=9.6,
        alignment=TA_LEFT,
    )
    note_style = ParagraphStyle(
        "BenchmarkNotes",
        fontName=regular_font,
        fontSize=6.2,
        leading=7.3,
        alignment=TA_LEFT,
        spaceBefore=2.5,
    )

    def paragraph(text: str, style: ParagraphStyle = body_style) -> Paragraph:
        return Paragraph(reportlab_markup(text), style)

    rankings = build_rankings(indexed)
    data: list[list[object]] = [
        [
            paragraph("System and reference states", header_style),
            paragraph("Method", header_style),
            paragraph("State 1", header_style), "", "",
            paragraph("State 2", header_style), "", "",
            paragraph("Both states", header_style),
        ],
        [
            "", "",
            paragraph("Recovery n/N (%) ↑", header_style),
            paragraph("Best Cα RMSD (Å) ↓", header_style),
            paragraph("Mean |Rama-Z|", header_style),
            paragraph("Recovery n/N (%) ↑", header_style),
            paragraph("Best Cα RMSD (Å) ↓", header_style),
            paragraph("Mean |Rama-Z|", header_style),
            "",
        ],
    ]
    system_spans: list[tuple[int, int]] = []
    for case in CASE_ORDER:
        first_row = len(data)
        for method_index, method in enumerate(METHOD_ORDER):
            row = indexed[(case, method)]
            system = paragraph(system_cell(row), left_style) if method_index == 0 else ""
            method_label = html.escape(METHOD_LABELS[method])
            if method == "af_claseq":
                method_label = f"<b>{method_label}</b>"
            s1 = [paragraph(value) for value in metric_cells(row, 1, rankings)]
            s2 = [paragraph(value) for value in metric_cells(row, 2, rankings)]
            data.append(
                [
                    system,
                    paragraph(method_label, left_style),
                    *s1,
                    *s2,
                    paragraph(html.escape(row["both_states_recovered"])),
                ]
            )
        system_spans.append((first_row, len(data) - 1))

    table_style: list[tuple] = [
        ("SPAN", (0, 0), (0, 1)),
        ("SPAN", (1, 0), (1, 1)),
        ("SPAN", (2, 0), (4, 0)),
        ("SPAN", (5, 0), (7, 0)),
        ("SPAN", (8, 0), (8, 1)),
        ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
        ("LEFTPADDING", (0, 0), (-1, -1), 1.6),
        ("RIGHTPADDING", (0, 0), (-1, -1), 1.6),
        ("TOPPADDING", (0, 0), (-1, -1), 1.25),
        ("BOTTOMPADDING", (0, 0), (-1, -1), 1.25),
        ("LINEABOVE", (0, 0), (-1, 0), 1.1, colors.black),
        ("LINEBELOW", (0, 1), (-1, 1), 0.8, colors.black),
        ("LINEBELOW", (0, len(data) - 1), (-1, len(data) - 1), 1.1, colors.black),
    ]
    for first_row, last_row in system_spans:
        table_style.extend(
            [
                ("SPAN", (0, first_row), (0, last_row)),
                ("LINEABOVE", (0, first_row), (-1, first_row), 0.4, colors.HexColor("#666666")),
                ("LINEABOVE", (1, last_row), (-1, last_row), 0.25, colors.HexColor("#999999")),
            ]
        )

    table = LongTable(
        data,
        colWidths=column_widths,
        repeatRows=2,
        splitByRow=1,
        hAlign="CENTER",
        style=TableStyle(table_style),
    )

    title = paragraph(
        "Supplementary Table 1 | Quantitative comparison of conformational-state "
        "recovery across seven methods and fourteen benchmark systems",
        caption_style,
    )
    notes = [
        paragraph(
            "<b>Notes.</b> A structure was recovered for a state when its Cα RMSD to that "
            "reference was ≤ τ<sub>case</sub>, "
            "where τ<sub>case</sub> = min(5.0 Å, D<sub>12</sub>/2). When the two states used "
            "different RMSD definitions, the smaller directional reference-to-reference RMSD "
            "was used for D<sub>12</sub>. Recovery n/N (%) reports the recovered count over "
            "the state-specific ensemble denominator; best RMSD is the minimum within that "
            "same ensemble.",
            note_style,
        ),
        paragraph(
            "Mean |Rama-Z| is the mean absolute whole-structure Rama-Z among recovered "
            "structures and is not rank-emphasized because it is conditional on the recovered "
            "subset. Bold and underlined numerical entries denote the best and second-best "
            "values, respectively, within a system and state; ties share the same emphasis. "
            "Unequal N should be considered when interpreting best-of-N RMSD.",
            note_style,
        ),
        paragraph(
            "For methods that evaluate one ensemble against both references, the same N applies "
            "to both state columns. AF-ClaSeq Pure State 1 and Pure State 2 are separate targeted "
            "ensembles: State 1 recovery, best RMSD, and Rama-Z use the Pure State 1 ensemble and "
            "its denominator, whereas the corresponding State 2 metrics use the Pure State 2 "
            "ensemble and its denominator; the two denominators are not pooled. “Both states” "
            "means that the method contains at least one recovered structure for each reference; "
            "it does not require a single structure to satisfy both criteria. †0.00 is a reporting "
            "sentinel indicating that no structure passed, not a Rama-Z score. ‡NA indicates that "
            "passing structures were identified but their original coordinates were unavailable.",
            note_style,
        ),
    ]

    def page_footer(canvas, document) -> None:
        canvas.saveState()
        canvas.setFont(regular_font, 6.5)
        if document.page > 1:
            canvas.drawString(
                margin,
                page_height - 13,
                "Supplementary Table 1 (continued)",
            )
        canvas.drawRightString(
            page_width - margin,
            10,
            f"Supplementary Table 1 | page {document.page}",
        )
        canvas.restoreState()

    document = SimpleDocTemplate(
        str(output),
        pagesize=letter,
        leftMargin=margin,
        rightMargin=margin,
        topMargin=margin,
        bottomMargin=margin,
        title="Conformational-state recovery benchmark",
    )
    document.build(
        [title, Spacer(1, 4), table, Spacer(1, 4), *notes],
        onFirstPage=page_footer,
        onLaterPages=page_footer,
    )
    os.chmod(output, 0o644)
    pdfinfo = shutil.which("pdfinfo")
    if not pdfinfo:
        raise RuntimeError("pdfinfo is required to validate the generated PDF")
    info = subprocess.check_output([pdfinfo, str(output)], text=True)
    pages_line = next(line for line in info.splitlines() if line.startswith("Pages:"))
    return int(pages_line.split(":", 1)[1].strip())


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output",
        type=Path,
        default=OUTPUT,
        help=f"Output DOCX path (default: {OUTPUT})",
    )
    parser.add_argument(
        "--html-output",
        type=Path,
        help="Optional styled HTML preview path",
    )
    parser.add_argument(
        "--pdf-output",
        type=Path,
        help="Optional PDF path (default: the DOCX output path with .pdf suffix)",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    output = args.output.resolve()
    pdf_output = (
        args.pdf_output.resolve() if args.pdf_output else output.with_suffix(".pdf")
    )
    output.parent.mkdir(parents=True, exist_ok=True)
    pdf_output.parent.mkdir(parents=True, exist_ok=True)
    indexed = load_rows()
    html_text = build_html(indexed)
    if args.html_output:
        html_output = args.html_output.resolve()
        html_output.parent.mkdir(parents=True, exist_ok=True)
        html_output.write_text(html_text, encoding="utf-8")
    with tempfile.TemporaryDirectory(prefix="recovery_docx_") as temp_name:
        temp_dir = Path(temp_name)
        html_path = temp_dir / "benchmark.html"
        raw_docx = temp_dir / "benchmark_raw.docx"
        html_path.write_text(html_text, encoding="utf-8")
        pandoc = shutil.which("pandoc")
        if not pandoc:
            raise RuntimeError("Pandoc is required to build the Word document")
        subprocess.run(
            [pandoc, "--from=html", "--to=docx", str(html_path), "-o", str(raw_docx)],
            check=True,
        )
        style_docx(raw_docx, output)
    validate_docx(output)
    os.chmod(output, 0o644)
    pdf_pages = build_pdf(indexed, pdf_output)
    print(f"WROTE {output}")
    print(f"WROTE {pdf_output} ({pdf_pages} pages)")
    print(
        "VALIDATED 98 method rows in 14 system blocks; two repeating header "
        "rows; US Letter portrait; 0.5-inch margins"
    )


if __name__ == "__main__":
    main()
