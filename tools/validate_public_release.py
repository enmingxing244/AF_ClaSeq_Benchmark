#!/usr/bin/env python3
"""Read-only validation for the public AF-ClaSeq benchmark release.

The validator deliberately does not rewrite, delete, move, or generate any
repository artifact.  It checks the boundary used by the public repository:
curated metrics and publication artifacts belong in ``results/`` while raw
structures, scheduler records, candidates, and snapshots do not.

Run from any directory with::

    python -B tools/validate_public_release.py

The command exits non-zero when an error is found.  Missing optional plots and
publication documents are warnings unless ``--strict-artifacts`` is supplied.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import math
import os
import re
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Sequence


EXPECTED_CASES = (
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

EXPECTED_METHODS = (
    "bioemu",
    "alphaflow",
    "cfold",
    "speach_af",
    "alphafold3",
    "af_cluster",
    "af_claseq",
)

RMSD_COLUMNS = (
    "method",
    "structure_id",
    "rmsd_state1",
    "rmsd_state2",
)

RAMA_METRIC_COLUMNS = (
    "rama_favored",
    "rama_allowed",
    "rama_outliers",
    "n_residues",
    "rama_z_whole",
    "rama_z_whole_sigma",
    "rama_z_helix",
    "rama_z_helix_sigma",
    "rama_z_sheet",
    "rama_z_sheet_sigma",
    "rama_z_loop",
    "rama_z_loop_sigma",
)

# CCTBX leaves a secondary-structure-specific pair blank when a model does not
# contain enough residues of that class.  Those blanks are scientifically
# meaningful "not applicable" values, not malformed numbers.
RAMA_OPTIONAL_Z_COLUMNS = {
    "rama_z_helix",
    "rama_z_helix_sigma",
    "rama_z_sheet",
    "rama_z_sheet_sigma",
    "rama_z_loop",
    "rama_z_loop_sigma",
}

RAMA_COLUMNS = (*RAMA_METRIC_COLUMNS, "method", "structure_id")
# Backward-compatible exported name for callers that imported the original
# accepted-schema collection.
RAMA_ACCEPTED_COLUMNS = (RAMA_COLUMNS,)

RECOVERY_REQUIRED_COLUMNS = (
    "case",
    "entry",
    "n_generated",
    "state1_n_generated",
    "state2_n_generated",
    "state1_pass_n",
    "state1_success_rate_pct",
    "state2_pass_n",
    "state2_success_rate_pct",
)

RECOVERY_DETAIL_COLUMNS = (
    "case",
    "series",
    "structure_id",
    "cutoff_A",
    "rmsd_state1",
    "rmsd_state2",
    "passes_state1",
    "passes_state2",
    "rama_z_whole",
    "rama_z_abs",
    "rama_source",
)

RECOVERY_SERIES_TO_METHOD = {
    "BioEmu": "bioemu",
    "AlphaFlow": "alphaflow",
    "Cfold": "cfold",
    "SPEACH_AF": "speach_af",
    "AlphaFold3": "alphafold3",
    "AF_Cluster": "af_cluster",
    "AF-ClaSeq Pure State 1": "af_claseq_pure_s1",
    "AF-ClaSeq Pure State 2": "af_claseq_pure_s2",
}
RECOVERY_METHOD_TO_SERIES = {
    method: series for series, method in RECOVERY_SERIES_TO_METHOD.items()
}

TEXT_SUFFIXES = {
    ".csv",
    ".json",
    ".md",
    ".py",
    ".sbatch",
    ".sh",
    ".toml",
    ".tsv",
    ".txt",
    ".yaml",
    ".yml",
}

FORBIDDEN_RESULT_SUFFIXES = {".err", ".log", ".out", ".pyc", ".sbatch", ".tmp"}

PRIVATE_POSIX_PATH_RE = re.compile(
    # Generic /tmp paths are portable runtime locations (for example mktemp
    # templates), not machine- or user-specific publication leaks.
    r"(?<![A-Za-z0-9:+.-])/(?:fs|users?|home|scratch|gpfs|lustre|nfs|mnt)"
    r"(?:/|\b)",
    re.IGNORECASE,
)
PRIVATE_WINDOWS_PATH_RE = re.compile(
    r"(?<![A-Za-z0-9])(?:[A-Za-z]:[\\/])(?:Users|Documents and Settings)[\\/]",
    re.IGNORECASE,
)
WINDOWS_ABSOLUTE_RE = re.compile(r"^[A-Za-z]:[\\/]")


@dataclass(frozen=True)
class Issue:
    """One validation finding."""

    severity: str
    code: str
    path: str
    message: str

    def render(self) -> str:
        location = f" [{self.path}]" if self.path else ""
        return f"{self.severity} {self.code}{location}: {self.message}"


class PublicReleaseValidator:
    """Perform non-mutating validation of a repository checkout."""

    def __init__(
        self,
        root: Path,
        *,
        check_git: bool = True,
        strict_artifacts: bool = False,
    ) -> None:
        self.root = root.resolve()
        self.check_git = check_git
        self.strict_artifacts = strict_artifacts
        self.issues: list[Issue] = []

    def error(self, code: str, path: Path | str, message: str) -> None:
        self.issues.append(Issue("ERROR", code, self._display(path), message))

    def warning(self, code: str, path: Path | str, message: str) -> None:
        self.issues.append(Issue("WARNING", code, self._display(path), message))

    def artifact_issue(self, code: str, path: Path | str, message: str) -> None:
        if self.strict_artifacts:
            self.error(code, path, message)
        else:
            self.warning(code, path, message)

    def _display(self, path: Path | str) -> str:
        if not path:
            return ""
        candidate = Path(path)
        try:
            return candidate.resolve().relative_to(self.root).as_posix()
        except (OSError, ValueError):
            return str(path)

    def run(self) -> list[Issue]:
        self._validate_case_inventory()
        self._validate_configs()
        self._validate_case_csvs()
        self._validate_recovery_table()
        self._validate_recovery_passed_structures()
        self._validate_results_layout()
        self._validate_public_text_paths()
        self._validate_optional_artifacts()
        return self.issues

    def _validate_case_inventory(self) -> None:
        config_dir = self.root / "configs" / "per_case"
        results_dir = self.root / "results"
        expected = set(EXPECTED_CASES)

        if not config_dir.is_dir():
            self.error("CONFIG_DIR_MISSING", config_dir, "case configuration directory is absent")
            config_cases: set[str] = set()
        else:
            config_cases = {path.stem for path in config_dir.glob("*.yaml")}

        missing_configs = expected - config_cases
        extra_configs = config_cases - expected
        if missing_configs:
            self.error(
                "CASE_CONFIG_MISSING",
                config_dir,
                f"missing case configs: {', '.join(sorted(missing_configs))}",
            )
        if extra_configs:
            self.error(
                "CASE_CONFIG_UNEXPECTED",
                config_dir,
                f"unexpected case configs: {', '.join(sorted(extra_configs))}",
            )

        if not results_dir.is_dir():
            self.error("RESULTS_DIR_MISSING", results_dir, "public results directory is absent")
            return

        result_cases = {
            path.name
            for path in results_dir.iterdir()
            if path.is_dir() and path.name != "all_combined" and not path.name.startswith(".")
        }
        missing_results = expected - result_cases
        extra_results = result_cases - expected
        if missing_results:
            self.error(
                "CASE_RESULTS_MISSING",
                results_dir,
                f"missing result directories: {', '.join(sorted(missing_results))}",
            )
        if extra_results:
            self.error(
                "CASE_RESULTS_UNEXPECTED",
                results_dir,
                f"unexpected public result directories: {', '.join(sorted(extra_results))}",
            )

    def _validate_configs(self) -> None:
        for case in EXPECTED_CASES:
            path = self.root / "configs" / "per_case" / f"{case}.yaml"
            if not path.is_file():
                continue

            absolute_values: list[tuple[int, str]] = []
            wrong_case_name = False
            try:
                with path.open(encoding="utf-8") as handle:
                    for line_number, line in enumerate(handle, 1):
                        content = _strip_yaml_comment(line).strip()
                        if not content or ":" not in content:
                            continue
                        key, value = content.split(":", 1)
                        key = key.strip().strip("'\"")
                        value = value.strip()
                        if key == "case_name" and _unquote(value) != case:
                            wrong_case_name = True
                        for scalar in _yaml_scalar_candidates(value):
                            if _is_absolute_reference(scalar):
                                absolute_values.append((line_number, scalar))
            except (OSError, UnicodeError) as exc:
                self.error("CONFIG_READ", path, str(exc))
                continue

            if wrong_case_name:
                self.error(
                    "CONFIG_CASE_NAME",
                    path,
                    f"case_name must match filename stem {case!r}",
                )
            if absolute_values:
                preview = "; ".join(
                    f"line {line}: {value!r}" for line, value in absolute_values[:5]
                )
                remainder = len(absolute_values) - min(len(absolute_values), 5)
                if remainder:
                    preview += f"; plus {remainder} more"
                self.error(
                    "CONFIG_ABSOLUTE_PATH",
                    path,
                    "public configs must use logical or repository-relative references; " + preview,
                )

    def _validate_case_csvs(self) -> None:
        for case in EXPECTED_CASES:
            case_dir = self.root / "results" / case
            rmsd = case_dir / "rmsd_scores.csv"
            rama = case_dir / "rama_scores.csv"
            if not rmsd.is_file():
                self.error("RMSD_MISSING", rmsd, "canonical RMSD table is absent")
            else:
                self._validate_rmsd_csv(rmsd)
            if not rama.is_file():
                self.error("RAMA_MISSING", rama, "canonical Ramachandran table is absent")
            else:
                self._validate_rama_csv(rama)

    def _validate_rmsd_csv(self, path: Path) -> None:
        try:
            with path.open(newline="", encoding="utf-8-sig") as handle:
                reader = csv.DictReader(handle)
                header = tuple(reader.fieldnames or ())
                if header != RMSD_COLUMNS:
                    self.error(
                        "RMSD_SCHEMA",
                        path,
                        f"expected columns {RMSD_COLUMNS!r}; found {header!r}",
                    )
                    return

                rows = 0
                seen: set[tuple[str, str]] = set()
                duplicate_examples: list[str] = []
                bad_identifier_examples: list[str] = []
                bad_numeric_examples: list[str] = []
                duplicate_count = bad_identifier_count = bad_numeric_count = 0
                alphafold3_rows = 0

                for row_number, row in enumerate(reader, 2):
                    rows += 1
                    method = (row.get("method") or "").strip()
                    if method == "alphafold3":
                        alphafold3_rows += 1
                    identifier = (row.get("structure_id") or "").strip()
                    key = (method, identifier)
                    if not method or not _is_public_identifier(identifier):
                        bad_identifier_count += 1
                        if len(bad_identifier_examples) < 5:
                            bad_identifier_examples.append(f"row {row_number}: {key!r}")
                    if key in seen:
                        duplicate_count += 1
                        if len(duplicate_examples) < 5:
                            duplicate_examples.append(f"row {row_number}: {key!r}")
                    seen.add(key)
                    for column in ("rmsd_state1", "rmsd_state2"):
                        if not _is_finite_number(row.get(column), minimum=0.0):
                            bad_numeric_count += 1
                            if len(bad_numeric_examples) < 5:
                                bad_numeric_examples.append(
                                    f"row {row_number} {column}={row.get(column)!r}"
                                )

                if rows == 0:
                    self.error("RMSD_EMPTY", path, "canonical RMSD table has no records")
                if bad_identifier_count:
                    self.error(
                        "RMSD_IDENTIFIER",
                        path,
                        _summarize_examples(bad_identifier_count, bad_identifier_examples),
                    )
                if duplicate_count:
                    self.error(
                        "RMSD_DUPLICATE",
                        path,
                        _summarize_examples(duplicate_count, duplicate_examples),
                    )
                if bad_numeric_count:
                    self.error(
                        "RMSD_NUMERIC",
                        path,
                        _summarize_examples(bad_numeric_count, bad_numeric_examples),
                    )
                if alphafold3_rows and alphafold3_rows != 50:
                    self.error(
                        "ALPHAFOLD3_SAMPLE_COUNT",
                        path,
                        "expected 50 unique protocol outputs (10 seeds x 5 samples); "
                        f"found {alphafold3_rows}",
                    )
        except (csv.Error, OSError, UnicodeError) as exc:
            self.error("RMSD_READ", path, str(exc))

    def _validate_rama_csv(self, path: Path) -> None:
        try:
            with path.open(newline="", encoding="utf-8-sig") as handle:
                reader = csv.DictReader(handle)
                header = tuple(reader.fieldnames or ())
                if header != RAMA_COLUMNS:
                    self.error(
                        "RAMA_SCHEMA",
                        path,
                        "expected canonical Rama metrics followed by method and "
                        f"structure_id; found {header!r}",
                    )
                    return
                identifier_column = "structure_id"

                rows = 0
                seen: set[tuple[str, str]] = set()
                rama_keys: set[tuple[str, str]] = set()
                duplicate_examples: list[str] = []
                bad_identifier_examples: list[str] = []
                bad_numeric_examples: list[str] = []
                duplicate_count = bad_identifier_count = bad_numeric_count = 0
                for row_number, row in enumerate(reader, 2):
                    rows += 1
                    method = (row.get("method") or "").strip()
                    identifier = (row.get(identifier_column) or "").strip()
                    key = (method, identifier)
                    if key in seen:
                        duplicate_count += 1
                        if len(duplicate_examples) < 5:
                            duplicate_examples.append(f"row {row_number}: {key!r}")
                    seen.add(key)
                    rama_keys.add(key)
                    if not method or not _is_public_identifier(identifier):
                        bad_identifier_count += 1
                        if len(bad_identifier_examples) < 5:
                            bad_identifier_examples.append(
                                f"row {row_number}: method={method!r}, "
                                f"{identifier_column}={identifier!r}"
                            )

                    for column in RAMA_METRIC_COLUMNS:
                        if column in RAMA_OPTIONAL_Z_COLUMNS and not (
                            row.get(column) or ""
                        ).strip():
                            continue
                        minimum = 1.0 if column == "n_residues" else None
                        if column.endswith("_sigma"):
                            minimum = 0.0
                        if column in {"rama_favored", "rama_allowed", "rama_outliers"}:
                            if not _is_finite_number(row.get(column), minimum=0.0, maximum=100.0):
                                valid = False
                            else:
                                valid = True
                        else:
                            valid = _is_finite_number(row.get(column), minimum=minimum)
                        if not valid:
                            bad_numeric_count += 1
                            if len(bad_numeric_examples) < 5:
                                bad_numeric_examples.append(
                                    f"row {row_number} {column}={row.get(column)!r}"
                                )

                if rows == 0:
                    self.error("RAMA_EMPTY", path, "canonical Rama table has no records")
                if bad_identifier_count:
                    self.error(
                        "RAMA_IDENTIFIER",
                        path,
                        _summarize_examples(bad_identifier_count, bad_identifier_examples),
                    )
                if duplicate_count:
                    self.error(
                        "RAMA_DUPLICATE",
                        path,
                        _summarize_examples(duplicate_count, duplicate_examples),
                    )
                if bad_numeric_count:
                    self.error(
                        "RAMA_NUMERIC",
                        path,
                        _summarize_examples(bad_numeric_count, bad_numeric_examples),
                    )

                rmsd_path = path.with_name("rmsd_scores.csv")
                if rmsd_path.is_file():
                    with rmsd_path.open(newline="", encoding="utf-8-sig") as rmsd_handle:
                        rmsd_keys = {
                            (
                                (row.get("method") or "").strip(),
                                (row.get("structure_id") or "").strip(),
                            )
                            for row in csv.DictReader(rmsd_handle)
                        }
                    missing = rama_keys.difference(rmsd_keys)
                    if missing:
                        self.error(
                            "RAMA_RMSD_JOIN",
                            path,
                            f"{len(missing)} Rama identifiers have no RMSD row; "
                            f"examples: {sorted(missing)[:5]!r}",
                        )
        except (csv.Error, OSError, UnicodeError) as exc:
            self.error("RAMA_READ", path, str(exc))

    def _validate_recovery_table(self) -> None:
        path = self.root / "results" / "all_combined" / "recovery_benchmark_by_method.csv"
        if not path.exists():
            self.warning(
                "RECOVERY_TABLE_MISSING",
                path,
                "method-level recovery table is optional, but was not found",
            )
            return

        try:
            with path.open(newline="", encoding="utf-8-sig") as handle:
                reader = csv.DictReader(handle)
                header = tuple(reader.fieldnames or ())
                missing_columns = set(RECOVERY_REQUIRED_COLUMNS) - set(header)
                if missing_columns:
                    self.error(
                        "RECOVERY_SCHEMA",
                        path,
                        f"missing columns: {', '.join(sorted(missing_columns))}",
                    )
                    return
                rows = list(reader)
        except (csv.Error, OSError, UnicodeError) as exc:
            self.error("RECOVERY_READ", path, str(exc))
            return

        expected_keys = {
            (case, method) for case in EXPECTED_CASES for method in EXPECTED_METHODS
        }
        keys = [(row["case"].strip(), row["entry"].strip()) for row in rows]
        key_set = set(keys)
        if len(rows) != 98 or key_set != expected_keys or len(keys) != len(key_set):
            missing = sorted(expected_keys - key_set)
            extra = sorted(key_set - expected_keys)
            duplicate_count = len(keys) - len(key_set)
            details = [f"found {len(rows)} rows and {len(key_set)} unique keys; expected 98"]
            if missing:
                details.append(f"missing={missing[:8]!r}")
            if extra:
                details.append(f"unexpected={extra[:8]!r}")
            if duplicate_count:
                details.append(f"duplicate rows={duplicate_count}")
            self.error("RECOVERY_KEYS", path, "; ".join(details))

        denominator_errors: list[str] = []
        rate_errors: list[str] = []
        for row_number, row in enumerate(rows, 2):
            case = row["case"].strip()
            method = row["entry"].strip()
            parsed = {}
            for column in (
                "n_generated",
                "state1_n_generated",
                "state2_n_generated",
                "state1_pass_n",
                "state2_pass_n",
            ):
                try:
                    parsed[column] = _parse_nonnegative_int(row[column])
                except (TypeError, ValueError):
                    denominator_errors.append(
                        f"row {row_number} {column}={row.get(column)!r}"
                    )
            if len(parsed) != 5:
                continue

            for state in ("state1", "state2"):
                denominator = parsed[f"{state}_n_generated"]
                passes = parsed[f"{state}_pass_n"]
                if denominator <= 0 or passes > denominator:
                    denominator_errors.append(
                        f"row {row_number} {state}: {passes}/{denominator}"
                    )
                    continue
                try:
                    recorded_rate = float(row[f"{state}_success_rate_pct"])
                except (TypeError, ValueError):
                    rate_errors.append(
                        f"row {row_number} {state}_success_rate_pct="
                        f"{row.get(f'{state}_success_rate_pct')!r}"
                    )
                    continue
                expected_rate = 100.0 * passes / denominator
                if not math.isfinite(recorded_rate) or not math.isclose(
                    recorded_rate, expected_rate, abs_tol=0.005
                ):
                    rate_errors.append(
                        f"row {row_number} {case}/{method} {state}: "
                        f"recorded {recorded_rate!r}, expected {expected_rate:.6f} "
                        f"from {passes}/{denominator}"
                    )

            if method == "af_claseq":
                state1_total = parsed["state1_n_generated"]
                state2_total = parsed["state2_n_generated"]
                combined_total = parsed["n_generated"]
                if combined_total != state1_total + state2_total:
                    denominator_errors.append(
                        f"row {row_number} {case}/af_claseq: n_generated={combined_total}, "
                        f"but state denominators are {state1_total}+{state2_total}"
                    )

        if denominator_errors:
            self.error(
                "RECOVERY_DENOMINATOR",
                path,
                _summarize_examples(len(denominator_errors), denominator_errors),
            )
        if rate_errors:
            self.error(
                "RECOVERY_RATE",
                path,
                _summarize_examples(len(rate_errors), rate_errors),
            )

        cutoff_path = self.root / "configs" / "recovery_cutoffs.yaml"
        cutoffs: dict[str, float] = {}
        try:
            with cutoff_path.open(encoding="utf-8") as handle:
                for line in handle:
                    match = re.match(
                        r"^\s{2}([A-Za-z0-9_]+):\s*([0-9]+(?:\.[0-9]+)?)\s*$",
                        _strip_yaml_comment(line),
                    )
                    if match:
                        cutoffs[match.group(1)] = float(match.group(2))
        except OSError as exc:
            self.error("RECOVERY_CUTOFF_READ", cutoff_path, str(exc))

        if set(cutoffs) != set(EXPECTED_CASES):
            self.error(
                "RECOVERY_CUTOFF_KEYS",
                cutoff_path,
                "cutoff cases do not match the 14 expected benchmark systems",
            )
            return

        source_errors: list[str] = []
        rmsd_cache: dict[str, list[dict[str, str]]] = {}
        for row_number, row in enumerate(rows, 2):
            case = row["case"].strip()
            method = row["entry"].strip()
            rmsd_path = self.root / "results" / case / "rmsd_scores.csv"
            if case not in rmsd_cache:
                try:
                    with rmsd_path.open(newline="", encoding="utf-8-sig") as handle:
                        rmsd_cache[case] = list(csv.DictReader(handle))
                except (csv.Error, OSError, UnicodeError) as exc:
                    source_errors.append(f"{case}: cannot read RMSD source: {exc}")
                    rmsd_cache[case] = []
            rmsd_rows = rmsd_cache[case]
            if not rmsd_rows:
                continue

            cutoff = cutoffs[case]
            groups: dict[str, list[dict[str, str]]] = {}
            for source_row in rmsd_rows:
                groups.setdefault(source_row["method"], []).append(source_row)
            if method == "af_claseq":
                state1_rows = groups.get("af_claseq_pure_s1", [])
                state2_rows = groups.get("af_claseq_pure_s2", [])
                expected_total = len(state1_rows) + len(state2_rows)
            else:
                state1_rows = state2_rows = groups.get(method, [])
                expected_total = len(state1_rows)
            if not state1_rows or not state2_rows:
                source_errors.append(
                    f"row {row_number} {case}/{method}: source ensemble is absent"
                )
                continue

            expected = {
                "n_generated": expected_total,
                "state1_n_generated": len(state1_rows),
                "state2_n_generated": len(state2_rows),
                "state1_pass_n": sum(
                    float(source["rmsd_state1"]) <= cutoff for source in state1_rows
                ),
                "state2_pass_n": sum(
                    float(source["rmsd_state2"]) <= cutoff for source in state2_rows
                ),
            }
            for column, value in expected.items():
                try:
                    observed = _parse_nonnegative_int(row[column])
                except (TypeError, ValueError):
                    continue
                if observed != value:
                    source_errors.append(
                        f"row {row_number} {case}/{method} {column}: "
                        f"recorded {observed}, source CSV gives {value}"
                    )

            for state, source_rows in ((1, state1_rows), (2, state2_rows)):
                column = f"best_rmsd_state{state}_A"
                if column not in row:
                    source_errors.append(f"row {row_number}: missing {column}")
                    continue
                expected_best = min(
                    float(source[f"rmsd_state{state}"]) for source in source_rows
                )
                try:
                    observed_best = float(row[column])
                except (TypeError, ValueError):
                    source_errors.append(
                        f"row {row_number} {column}={row.get(column)!r}"
                    )
                    continue
                if not math.isclose(observed_best, expected_best, abs_tol=5e-6):
                    source_errors.append(
                        f"row {row_number} {case}/{method} {column}: "
                        f"recorded {observed_best}, source CSV gives {expected_best}"
                    )
            try:
                recorded_cutoff = float(row["cutoff_A"])
            except (KeyError, TypeError, ValueError):
                source_errors.append(f"row {row_number}: missing/invalid cutoff_A")
            else:
                if not math.isclose(recorded_cutoff, cutoff, abs_tol=5e-7):
                    source_errors.append(
                        f"row {row_number} {case}/{method}: cutoff {recorded_cutoff} "
                        f"!= configured {cutoff}"
                    )

        if source_errors:
            self.error(
                "RECOVERY_SOURCE_MISMATCH",
                path,
                _summarize_examples(len(source_errors), source_errors),
            )

    def _validate_recovery_passed_structures(self) -> None:
        """Validate the public hit-level recovery ledger and its rollups."""

        path = (
            self.root
            / "results"
            / "all_combined"
            / "recovery_passed_structures.csv.gz"
        )
        if not path.is_file():
            self.artifact_issue(
                "RECOVERY_DETAILS_MISSING",
                path,
                "optional public hit-level recovery ledger is absent",
            )
            return

        try:
            with gzip.open(path, "rt", newline="", encoding="utf-8-sig") as handle:
                reader = csv.DictReader(handle)
                header = tuple(reader.fieldnames or ())
                if header != RECOVERY_DETAIL_COLUMNS:
                    self.error(
                        "RECOVERY_DETAILS_SCHEMA",
                        path,
                        f"expected columns {RECOVERY_DETAIL_COLUMNS!r}; found {header!r}",
                    )
                    return
                rows = list(reader)
        except (csv.Error, gzip.BadGzipFile, OSError, UnicodeError) as exc:
            self.error("RECOVERY_DETAILS_READ", path, str(exc))
            return

        cutoff_path = self.root / "configs" / "recovery_cutoffs.yaml"
        cutoffs: dict[str, float] = {}
        try:
            with cutoff_path.open(encoding="utf-8") as handle:
                for line in handle:
                    match = re.match(
                        r"^\s{2}([A-Za-z0-9_]+):\s*([0-9]+(?:\.[0-9]+)?)\s*$",
                        _strip_yaml_comment(line),
                    )
                    if match:
                        cutoffs[match.group(1)] = float(match.group(2))
        except OSError as exc:
            self.error("RECOVERY_DETAILS_CUTOFF_READ", cutoff_path, str(exc))
            return
        if set(cutoffs) != set(EXPECTED_CASES):
            self.error(
                "RECOVERY_DETAILS_CUTOFF_KEYS",
                cutoff_path,
                "cutoff cases do not match the 14 expected benchmark systems",
            )
            return

        rmsd_lookup: dict[tuple[str, str, str], tuple[float, float]] = {}
        expected_hit_keys: set[tuple[str, str, str]] = set()
        source_errors: list[str] = []
        recovery_methods = set(RECOVERY_METHOD_TO_SERIES)
        for case in EXPECTED_CASES:
            rmsd_path = self.root / "results" / case / "rmsd_scores.csv"
            try:
                with rmsd_path.open(newline="", encoding="utf-8-sig") as handle:
                    rmsd_rows = list(csv.DictReader(handle))
            except (csv.Error, OSError, UnicodeError) as exc:
                source_errors.append(f"{case}: cannot read RMSD source: {exc}")
                continue
            for source_row in rmsd_rows:
                method = (source_row.get("method") or "").strip()
                if method not in recovery_methods:
                    continue
                identifier = (source_row.get("structure_id") or "").strip()
                try:
                    rmsd1 = float(source_row["rmsd_state1"])
                    rmsd2 = float(source_row["rmsd_state2"])
                except (KeyError, TypeError, ValueError):
                    source_errors.append(
                        f"{case}/{method}/{identifier}: invalid public RMSD values"
                    )
                    continue
                key = (case, RECOVERY_METHOD_TO_SERIES[method], identifier)
                if key in rmsd_lookup:
                    source_errors.append(f"duplicate public RMSD key {key!r}")
                    continue
                rmsd_lookup[key] = (rmsd1, rmsd2)
                cutoff = cutoffs[case]
                if rmsd1 <= cutoff or rmsd2 <= cutoff:
                    expected_hit_keys.add(key)
        if source_errors:
            self.error(
                "RECOVERY_DETAILS_RMSD_SOURCE",
                path,
                _summarize_examples(len(source_errors), source_errors),
            )

        parsed_rows: dict[tuple[str, str, str], dict[str, object]] = {}
        row_errors: list[str] = []
        duplicate_errors: list[str] = []
        for row_number, row in enumerate(rows, 2):
            case = (row.get("case") or "").strip()
            series = (row.get("series") or "").strip()
            identifier = (row.get("structure_id") or "").strip()
            key = (case, series, identifier)
            if key in parsed_rows:
                duplicate_errors.append(f"row {row_number}: {key!r}")
                continue
            if case not in cutoffs:
                row_errors.append(f"row {row_number}: unknown case {case!r}")
                continue
            if series not in RECOVERY_SERIES_TO_METHOD:
                row_errors.append(f"row {row_number}: unknown series {series!r}")
                continue
            if not _is_public_identifier(identifier):
                row_errors.append(
                    f"row {row_number}: unsafe structure_id {identifier!r}"
                )
                continue
            if PRIVATE_POSIX_PATH_RE.search(identifier) or PRIVATE_WINDOWS_PATH_RE.search(
                identifier
            ):
                row_errors.append(
                    f"row {row_number}: private path in structure_id {identifier!r}"
                )
                continue

            try:
                cutoff = float(row["cutoff_A"])
                rmsd1 = float(row["rmsd_state1"])
                rmsd2 = float(row["rmsd_state2"])
                passes1 = _parse_bool(row["passes_state1"])
                passes2 = _parse_bool(row["passes_state2"])
            except (KeyError, TypeError, ValueError) as exc:
                row_errors.append(f"row {row_number}: invalid metric/flag: {exc}")
                continue
            if not all(math.isfinite(value) and value >= 0 for value in (cutoff, rmsd1, rmsd2)):
                row_errors.append(f"row {row_number}: non-finite/negative RMSD or cutoff")
                continue
            expected_cutoff = cutoffs[case]
            if not math.isclose(cutoff, expected_cutoff, abs_tol=5e-7):
                row_errors.append(
                    f"row {row_number}: cutoff {cutoff} != configured {expected_cutoff}"
                )
            if not passes1 and not passes2:
                row_errors.append(f"row {row_number}: row passes neither state")

            source = (row.get("rama_source") or "").strip()
            if source not in {"existing", "recomputed", "unavailable_source"}:
                row_errors.append(
                    f"row {row_number}: invalid rama_source {source!r}"
                )
                continue
            try:
                rama_whole = _parse_optional_finite(row.get("rama_z_whole"))
                rama_abs = _parse_optional_finite(row.get("rama_z_abs"))
            except ValueError as exc:
                row_errors.append(f"row {row_number}: invalid Rama-Z value: {exc}")
                continue
            if source == "unavailable_source":
                if rama_whole is not None or rama_abs is not None:
                    row_errors.append(
                        f"row {row_number}: unavailable Rama source has a score"
                    )
            elif rama_whole is None or rama_abs is None:
                row_errors.append(f"row {row_number}: scored Rama source lacks a score")
            elif not math.isclose(rama_abs, abs(rama_whole), abs_tol=5e-6):
                row_errors.append(
                    f"row {row_number}: rama_z_abs != abs(rama_z_whole)"
                )

            source_values = rmsd_lookup.get(key)
            if source_values is None:
                row_errors.append(f"row {row_number}: no public RMSD key for {key!r}")
            else:
                if not (
                    math.isclose(rmsd1, source_values[0], abs_tol=5e-6)
                    and math.isclose(rmsd2, source_values[1], abs_tol=5e-6)
                ):
                    row_errors.append(
                        f"row {row_number}: RMSDs disagree with public source for {key!r}"
                    )
                expected_pass1 = source_values[0] <= expected_cutoff
                expected_pass2 = source_values[1] <= expected_cutoff
                if passes1 != expected_pass1 or passes2 != expected_pass2:
                    row_errors.append(
                        f"row {row_number}: pass flags disagree with public RMSD/cutoff"
                    )

            parsed_rows[key] = {
                "case": case,
                "series": series,
                "passes_state1": passes1,
                "passes_state2": passes2,
                "rama_z_abs": rama_abs,
            }

        if duplicate_errors:
            self.error(
                "RECOVERY_DETAILS_DUPLICATE",
                path,
                _summarize_examples(len(duplicate_errors), duplicate_errors),
            )
        if row_errors:
            self.error(
                "RECOVERY_DETAILS_ROW",
                path,
                _summarize_examples(len(row_errors), row_errors),
            )

        observed_keys = set(parsed_rows)
        if observed_keys != expected_hit_keys:
            missing = sorted(expected_hit_keys.difference(observed_keys))[:5]
            extra = sorted(observed_keys.difference(expected_hit_keys))[:5]
            self.error(
                "RECOVERY_DETAILS_COVERAGE",
                path,
                f"expected {len(expected_hit_keys)} hit keys, found {len(observed_keys)}; "
                f"missing={missing!r}, extra={extra!r}",
            )

        aggregate_path = (
            self.root
            / "results"
            / "all_combined"
            / "recovery_benchmark_by_method.csv"
        )
        aggregate_required = {
            "case",
            "entry",
            "state1_pass_n",
            "state2_pass_n",
            "state1_mean_abs_rama_z",
            "state2_mean_abs_rama_z",
            "state1_rama_status",
            "state2_rama_status",
        }
        try:
            with aggregate_path.open(newline="", encoding="utf-8-sig") as handle:
                aggregate_reader = csv.DictReader(handle)
                aggregate_header = set(aggregate_reader.fieldnames or ())
                aggregate_rows = list(aggregate_reader)
        except (csv.Error, OSError, UnicodeError) as exc:
            self.error("RECOVERY_DETAILS_AGGREGATE_READ", aggregate_path, str(exc))
            return
        if not aggregate_required.issubset(aggregate_header):
            self.error(
                "RECOVERY_DETAILS_AGGREGATE_SCHEMA",
                aggregate_path,
                "aggregate table lacks recovery-count/Rama columns required for hit-level validation",
            )
            return

        aggregate_errors: list[str] = []
        parsed_values = list(parsed_rows.values())
        for row_number, aggregate in enumerate(aggregate_rows, 2):
            case = (aggregate.get("case") or "").strip()
            method = (aggregate.get("entry") or "").strip()
            if case not in cutoffs or method not in EXPECTED_METHODS:
                continue
            for state in (1, 2):
                if method == "af_claseq":
                    series = f"AF-ClaSeq Pure State {state}"
                else:
                    series = RECOVERY_METHOD_TO_SERIES[method]
                selected = [
                    detail
                    for detail in parsed_values
                    if detail["case"] == case
                    and detail["series"] == series
                    and detail[f"passes_state{state}"]
                ]
                observed_count = len(selected)
                try:
                    recorded_count = _parse_nonnegative_int(
                        aggregate[f"state{state}_pass_n"]
                    )
                except (KeyError, TypeError, ValueError):
                    aggregate_errors.append(
                        f"row {row_number} {case}/{method}: invalid state {state} count"
                    )
                    continue
                if recorded_count != observed_count:
                    aggregate_errors.append(
                        f"row {row_number} {case}/{method} state {state}: "
                        f"aggregate count {recorded_count}, details give {observed_count}"
                    )

                rama_values = [detail["rama_z_abs"] for detail in selected]
                if not selected:
                    expected_status = "no_hits"
                    expected_mean: float | None = 0.0
                elif any(value is None for value in rama_values):
                    expected_status = "unavailable_source"
                    expected_mean = None
                else:
                    expected_status = "complete"
                    expected_mean = sum(float(value) for value in rama_values) / len(
                        rama_values
                    )
                recorded_status = (
                    aggregate.get(f"state{state}_rama_status") or ""
                ).strip()
                try:
                    recorded_mean = _parse_optional_finite(
                        aggregate.get(f"state{state}_mean_abs_rama_z")
                    )
                except ValueError:
                    recorded_mean = None
                    aggregate_errors.append(
                        f"row {row_number} {case}/{method}: invalid state {state} Rama mean"
                    )
                if recorded_status != expected_status:
                    aggregate_errors.append(
                        f"row {row_number} {case}/{method} state {state}: "
                        f"status {recorded_status!r}, details imply {expected_status!r}"
                    )
                if expected_mean is None:
                    if recorded_mean is not None:
                        aggregate_errors.append(
                            f"row {row_number} {case}/{method} state {state}: "
                            "Rama mean must be blank when a passing source is unavailable"
                        )
                elif recorded_mean is None or not math.isclose(
                    recorded_mean, expected_mean, abs_tol=5e-6
                ):
                    aggregate_errors.append(
                        f"row {row_number} {case}/{method} state {state}: "
                        f"aggregate Rama mean {recorded_mean!r}, details give {expected_mean:.6f}"
                    )
        if aggregate_errors:
            self.error(
                "RECOVERY_DETAILS_AGGREGATE",
                aggregate_path,
                _summarize_examples(len(aggregate_errors), aggregate_errors),
            )

    def _validate_results_layout(self) -> None:
        results = self.root / "results"
        if not results.is_dir():
            return
        for path in results.rglob("*"):
            if not path.is_file():
                continue
            relative = path.relative_to(results)
            lower_parts = tuple(part.lower() for part in relative.parts)
            reasons: list[str] = []
            if path.suffix.lower() in FORBIDDEN_RESULT_SUFFIXES:
                reasons.append(f"forbidden suffix {path.suffix.lower()}")
            if "__pycache__" in lower_parts:
                reasons.append("Python cache")
            if any(
                part in {"candidate", "candidates"}
                or part.endswith("_candidate")
                or part.endswith("_candidates")
                for part in lower_parts
            ):
                reasons.append("candidate/intermediate directory")
            if any(part.startswith("pre_") and "snapshot" in part for part in lower_parts):
                reasons.append("pre-application snapshot")
            if reasons:
                self.error(
                    "RESULTS_NONCANONICAL",
                    path,
                    ", ".join(sorted(set(reasons)))
                    + "; preserve this under ignored run_records/ instead",
                )
            elif path.suffix.lower() == ".py":
                self.warning(
                    "RESULTS_SOURCE_CODE",
                    path,
                    "reusable source code should normally live under scripts/, src/, or tools/",
                )

    def _validate_public_text_paths(self) -> None:
        paths: set[Path] = set()

        # Public scientific configs only. Resolved configs/local is ignored and
        # intentionally contains machine-specific paths.
        config_dir = self.root / "configs" / "per_case"
        if config_dir.is_dir():
            paths.update(
                path for path in config_dir.rglob("*") if path.is_file() and _is_text_path(path)
            )

        # Canonical result tables and summaries, including untracked final products.
        for case in EXPECTED_CASES:
            case_dir = self.root / "results" / case
            for name in ("rmsd_scores.csv", "rama_scores.csv", "summary.md"):
                path = case_dir / name
                # The two canonical CSVs have already been parsed above, where
                # their identifier fields are explicitly required not to be
                # paths.  Avoid rereading the largest public files over a
                # network filesystem.
                if path.is_file() and name not in {"rmsd_scores.csv", "rama_scores.csv"}:
                    paths.add(path)
        combined = self.root / "results" / "all_combined"
        if combined.is_dir():
            paths.update(
                path
                for path in combined.iterdir()
                if path.is_file() and _is_text_path(path) and path.suffix.lower() != ".py"
            )

        # Every tracked text file is public, regardless of its directory.
        if self.check_git:
            try:
                completed = subprocess.run(
                    ["git", "-C", str(self.root), "ls-files", "-z"],
                    check=True,
                    stdout=subprocess.PIPE,
                    stderr=subprocess.PIPE,
                )
                for raw_path in completed.stdout.split(b"\0"):
                    if not raw_path:
                        continue
                    relative = os.fsdecode(raw_path)
                    candidate = self.root / relative
                    if candidate.name in {"rmsd_scores.csv", "rama_scores.csv"}:
                        continue
                    if Path(relative).parts[:1] == ("tests",):
                        # Validator tests intentionally contain private-path
                        # examples; they are not resolved release settings.
                        continue
                    if candidate.is_file() and _is_text_path(candidate):
                        paths.add(candidate)
            except (OSError, subprocess.CalledProcessError) as exc:
                self.warning(
                    "GIT_TRACKING_UNAVAILABLE",
                    self.root,
                    f"could not enumerate tracked files: {exc}",
                )

        for path in sorted(paths):
            count = 0
            first_lines: list[int] = []
            try:
                with path.open(encoding="utf-8", errors="replace") as handle:
                    for line_number, line in enumerate(handle, 1):
                        if PRIVATE_POSIX_PATH_RE.search(line) or PRIVATE_WINDOWS_PATH_RE.search(line):
                            count += 1
                            if len(first_lines) < 5:
                                first_lines.append(line_number)
            except OSError as exc:
                self.error("PUBLIC_TEXT_READ", path, str(exc))
                continue
            if count:
                self.error(
                    "PRIVATE_ABSOLUTE_PATH",
                    path,
                    f"found {count} private absolute-path occurrence(s); "
                    f"first line(s): {', '.join(map(str, first_lines))}",
                )

    def _validate_optional_artifacts(self) -> None:
        for case in EXPECTED_CASES:
            case_dir = self.root / "results" / case
            summary = case_dir / "summary.md"
            if not summary.is_file():
                self.artifact_issue("SUMMARY_MISSING", summary, "optional case summary is absent")

            plots = case_dir / "plots"
            expected_plots = (
                "landscape_overlay.png",
                "landscape_scatter_panels.png",
                "rmsd_violins.png",
            )
            for name in expected_plots:
                path = plots / name
                if not path.is_file():
                    self.artifact_issue("PLOT_MISSING", path, "optional canonical plot is absent")

        combined = self.root / "results" / "all_combined"
        for name in (
            "scatter_panels_grid.png",
            "scatter_panels_grid.pdf",
            "recovery_benchmark_table.csv",
            "recovery_benchmark_table.md",
        ):
            path = combined / name
            if not path.is_file():
                self.artifact_issue(
                    "COMBINED_ARTIFACT_MISSING",
                    path,
                    "optional combined publication artifact is absent",
                )

        if combined.is_dir():
            if not any(combined.glob("Supplementary_Table*.docx")):
                self.artifact_issue(
                    "TABLE_DOCX_MISSING",
                    combined,
                    "no optional supplementary-table DOCX was found",
                )
            if not any(combined.glob("Supplementary_Table*.pdf")):
                self.artifact_issue(
                    "TABLE_PDF_MISSING",
                    combined,
                    "no optional supplementary-table PDF was found",
                )


def _strip_yaml_comment(line: str) -> str:
    """Remove an unquoted YAML comment without requiring a YAML dependency."""

    quote: str | None = None
    escaped = False
    for index, char in enumerate(line):
        if escaped:
            escaped = False
            continue
        if char == "\\" and quote == '"':
            escaped = True
            continue
        if char in {"'", '"'}:
            if quote is None:
                quote = char
            elif quote == char:
                quote = None
            continue
        if char == "#" and quote is None:
            return line[:index]
    return line


def _unquote(value: str) -> str:
    value = value.strip()
    if len(value) >= 2 and value[0] == value[-1] and value[0] in {"'", '"'}:
        return value[1:-1].strip()
    return value


def _yaml_scalar_candidates(value: str) -> Iterable[str]:
    """Yield simple scalar values from the benchmark's human-authored YAML."""

    if not value or value in {"|", ">", "|-", ">-"}:
        return ()
    if value.startswith("{") or value.startswith("["):
        quoted = re.findall(r"['\"]([^'\"]+)['\"]", value)
        return tuple(quoted)
    return (_unquote(value),)


def _is_absolute_reference(value: str) -> bool:
    value = value.strip()
    if not value or value.startswith(("http://", "https://", "doi:")):
        return False
    return (
        value.startswith(("/", "~/", "~\\", "file://"))
        or bool(WINDOWS_ABSOLUTE_RE.match(value))
    )


def _is_public_identifier(value: str) -> bool:
    """Identifiers must be nonempty names, never filesystem paths."""

    if not value or value in {".", ".."}:
        return False
    if _is_absolute_reference(value):
        return False
    return "/" not in value and "\\" not in value and "\x00" not in value


def _is_finite_number(
    value: str | None,
    *,
    minimum: float | None = None,
    maximum: float | None = None,
) -> bool:
    try:
        number = float(value)  # type: ignore[arg-type]
    except (TypeError, ValueError):
        return False
    if not math.isfinite(number):
        return False
    if minimum is not None and number < minimum:
        return False
    if maximum is not None and number > maximum:
        return False
    return True


def _parse_nonnegative_int(value: str | None) -> int:
    if value is None:
        raise ValueError("missing integer")
    number = float(value)
    if not math.isfinite(number) or number < 0 or not number.is_integer():
        raise ValueError(f"not a nonnegative integer: {value!r}")
    return int(number)


def _parse_bool(value: str | None) -> bool:
    text = (value or "").strip().lower()
    if text == "true":
        return True
    if text == "false":
        return False
    raise ValueError(f"not a boolean: {value!r}")


def _parse_optional_finite(value: str | None) -> float | None:
    text = (value or "").strip()
    if not text or text.lower() in {"na", "nan", "null"}:
        return None
    number = float(text)
    if not math.isfinite(number):
        raise ValueError(f"not a finite number: {value!r}")
    return number


def _is_text_path(path: Path) -> bool:
    return path.suffix.lower() in TEXT_SUFFIXES or path.name in {
        ".gitignore",
        ".gitattributes",
    }


def _summarize_examples(count: int, examples: Sequence[str]) -> str:
    suffix = "" if count <= len(examples) else f"; plus {count - len(examples)} more"
    return f"{count} invalid record(s): " + "; ".join(examples) + suffix


def validate_repository(
    root: Path,
    *,
    check_git: bool = True,
    strict_artifacts: bool = False,
) -> list[Issue]:
    """Validate ``root`` without modifying it and return all findings."""

    return PublicReleaseValidator(
        root,
        check_git=check_git,
        strict_artifacts=strict_artifacts,
    ).run()


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--root",
        type=Path,
        default=Path(__file__).resolve().parents[1],
        help="repository root (default: parent of tools/)",
    )
    parser.add_argument(
        "--no-git",
        action="store_true",
        help="skip scanning Git-tracked text files for private absolute paths",
    )
    parser.add_argument(
        "--strict-artifacts",
        action="store_true",
        help="treat missing optional plots, summaries, DOCX, and PDF files as errors",
    )
    parser.add_argument(
        "--warnings-as-errors",
        action="store_true",
        help="return non-zero when warnings are present",
    )
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    args = _build_parser().parse_args(argv)
    issues = validate_repository(
        args.root,
        check_git=not args.no_git,
        strict_artifacts=args.strict_artifacts,
    )
    errors = [issue for issue in issues if issue.severity == "ERROR"]
    warnings = [issue for issue in issues if issue.severity == "WARNING"]
    for issue in sorted(issues, key=lambda item: (item.severity != "ERROR", item.path, item.code)):
        print(issue.render())
    print(
        f"Validation complete: {len(errors)} error(s), {len(warnings)} warning(s).",
        file=sys.stderr if errors else sys.stdout,
    )
    if errors or (args.warnings_as_errors and warnings):
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
