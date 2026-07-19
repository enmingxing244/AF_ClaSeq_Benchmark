"""Unit tests for the read-only public-release validator."""

from __future__ import annotations

import csv
import gzip
import tempfile
import unittest
from pathlib import Path

from tools.validate_public_release import (
    EXPECTED_CASES,
    EXPECTED_METHODS,
    RAMA_ACCEPTED_COLUMNS,
    RECOVERY_DETAIL_COLUMNS,
    RECOVERY_METHOD_TO_SERIES,
    RMSD_COLUMNS,
    validate_repository,
)


class PublicReleaseValidatorTests(unittest.TestCase):
    def setUp(self) -> None:
        self.temp_dir = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp_dir.cleanup)
        self.root = Path(self.temp_dir.name)
        self._make_minimal_release()

    def _make_minimal_release(self) -> None:
        (self.root / "configs" / "per_case").mkdir(parents=True)
        combined = self.root / "results" / "all_combined"
        combined.mkdir(parents=True)
        (self.root / "configs" / "recovery_cutoffs.yaml").write_text(
            "cutoffs:\n"
            + "".join(f"  {case}: 5.0\n" for case in EXPECTED_CASES),
            encoding="utf-8",
        )

        for case in EXPECTED_CASES:
            (self.root / "configs" / "per_case" / f"{case}.yaml").write_text(
                f'case_name: "{case}"\n'
                f'raw_data_dir: "raw_data/{case}"\n'
                f'results_dir: "results/{case}"\n',
                encoding="utf-8",
            )
            case_dir = self.root / "results" / case
            case_dir.mkdir(parents=True)
            rmsd_rows = []
            for method in EXPECTED_METHODS:
                if method == "af_claseq":
                    methods = ("af_claseq_pure_s1", "af_claseq_pure_s2")
                    counts = (1, 1)
                else:
                    methods = (method,)
                    counts = (50 if method == "alphafold3" else 1,)
                for source_method, count in zip(methods, counts):
                    for index in range(count):
                        rmsd_rows.append(
                            {
                                "method": source_method,
                                "structure_id": f"{source_method}_{index:06d}",
                                "rmsd_state1": "1.0",
                                "rmsd_state2": "2.0",
                            }
                        )
            self._write_csv(
                case_dir / "rmsd_scores.csv", RMSD_COLUMNS, rmsd_rows
            )
            rama_header = RAMA_ACCEPTED_COLUMNS[0]
            rama_row = {column: "0.0" for column in rama_header}
            rama_row.update(
                {
                    "rama_favored": "95.0",
                    "rama_allowed": "4.0",
                    "rama_outliers": "1.0",
                    "n_residues": "100",
                    "method": "bioemu",
                    "structure_id": "bioemu_000000",
                }
            )
            self._write_csv(case_dir / "rama_scores.csv", rama_header, [rama_row])

        self._write_recovery_table(combined / "recovery_benchmark_by_method.csv")
        self._write_recovery_details(
            combined / "recovery_passed_structures.csv.gz"
        )

    @staticmethod
    def _write_csv(path: Path, columns: tuple[str, ...], rows: list[dict[str, str]]) -> None:
        with path.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=columns)
            writer.writeheader()
            writer.writerows(rows)

    def _write_recovery_table(self, path: Path) -> None:
        columns = (
            "case",
            "entry",
            "n_generated",
            "state1_n_generated",
            "state2_n_generated",
            "state1_pass_n",
            "state1_success_rate_pct",
            "state2_pass_n",
            "state2_success_rate_pct",
            "best_rmsd_state1_A",
            "best_rmsd_state2_A",
            "cutoff_A",
            "state1_mean_abs_rama_z",
            "state2_mean_abs_rama_z",
            "state1_rama_status",
            "state2_rama_status",
        )
        rows = []
        for case in EXPECTED_CASES:
            for method in EXPECTED_METHODS:
                if method == "af_claseq":
                    total, state1_total, state2_total = 2, 1, 1
                elif method == "alphafold3":
                    total = state1_total = state2_total = 50
                else:
                    total = state1_total = state2_total = 1
                rows.append(
                    {
                        "case": case,
                        "entry": method,
                        "n_generated": str(total),
                        "state1_n_generated": str(state1_total),
                        "state2_n_generated": str(state2_total),
                        "state1_pass_n": str(state1_total),
                        "state1_success_rate_pct": "100.0",
                        "state2_pass_n": str(state2_total),
                        "state2_success_rate_pct": "100.0",
                        "best_rmsd_state1_A": "1.0",
                        "best_rmsd_state2_A": "2.0",
                        "cutoff_A": "5.0",
                        "state1_mean_abs_rama_z": "1.5",
                        "state2_mean_abs_rama_z": "1.5",
                        "state1_rama_status": "complete",
                        "state2_rama_status": "complete",
                    }
                )
        self._write_csv(path, columns, rows)

    def _write_recovery_details(self, path: Path) -> None:
        rows = []
        for case in EXPECTED_CASES:
            rmsd_path = self.root / "results" / case / "rmsd_scores.csv"
            with rmsd_path.open(newline="", encoding="utf-8") as handle:
                rmsd_rows = list(csv.DictReader(handle))
            for source in rmsd_rows:
                method = source["method"]
                if method not in RECOVERY_METHOD_TO_SERIES:
                    continue
                rows.append(
                    {
                        "case": case,
                        "series": RECOVERY_METHOD_TO_SERIES[method],
                        "structure_id": source["structure_id"],
                        "cutoff_A": "5.0",
                        "rmsd_state1": source["rmsd_state1"],
                        "rmsd_state2": source["rmsd_state2"],
                        "passes_state1": "True",
                        "passes_state2": "True",
                        "rama_z_whole": "-1.5",
                        "rama_z_abs": "1.5",
                        "rama_source": "existing",
                    }
                )
        self._write_gzip_csv(path, RECOVERY_DETAIL_COLUMNS, rows)

    @staticmethod
    def _write_gzip_csv(
        path: Path,
        columns: tuple[str, ...],
        rows: list[dict[str, str]],
    ) -> None:
        with gzip.open(path, "wt", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=columns)
            writer.writeheader()
            writer.writerows(rows)

    @staticmethod
    def _read_gzip_csv(path: Path) -> tuple[tuple[str, ...], list[dict[str, str]]]:
        with gzip.open(path, "rt", newline="", encoding="utf-8") as handle:
            reader = csv.DictReader(handle)
            return tuple(reader.fieldnames or ()), list(reader)

    def _errors(self) -> list:
        return [
            issue
            for issue in validate_repository(self.root, check_git=False)
            if issue.severity == "ERROR"
        ]

    def test_minimal_valid_release_has_no_errors(self) -> None:
        self.assertEqual([], self._errors())

    def test_private_path_and_intermediate_records_are_rejected(self) -> None:
        config = self.root / "configs" / "per_case" / "ABL1.yaml"
        config.write_text(
            'case_name: "ABL1"\npure_pred_state1: "/fs/private/user/run"\n',
            encoding="utf-8",
        )
        candidate = self.root / "results" / "all_combined" / "case_candidate"
        candidate.mkdir()
        (candidate / "pre_apply_snapshot.csv").write_text("x\n1\n", encoding="utf-8")

        codes = {issue.code for issue in self._errors()}
        self.assertIn("CONFIG_ABSOLUTE_PATH", codes)
        self.assertIn("PRIVATE_ABSOLUTE_PATH", codes)
        self.assertIn("RESULTS_NONCANONICAL", codes)

    def test_generic_tmp_path_is_allowed(self) -> None:
        note = self.root / "results" / "all_combined" / "runtime_note.md"
        note.write_text(
            "Temporary frames are created under `/tmp/bioemu_frames_XXXXXX`.\n",
            encoding="utf-8",
        )

        codes = {issue.code for issue in self._errors()}
        self.assertNotIn("PRIVATE_ABSOLUTE_PATH", codes)

    def test_af_claseq_rates_use_each_state_denominator(self) -> None:
        table = self.root / "results" / "all_combined" / "recovery_benchmark_by_method.csv"
        with table.open(newline="", encoding="utf-8") as handle:
            rows = list(csv.DictReader(handle))
            columns = tuple(rows[0])
        for row in rows:
            if row["case"] == "ABL1" and row["entry"] == "af_claseq":
                # Reproduce the historical error: 40 successful pure-state-1
                # structures divided by the combined total of 80.
                row["state1_success_rate_pct"] = "50.0"
                break
        self._write_csv(table, columns, rows)

        codes = {issue.code for issue in self._errors()}
        self.assertIn("RECOVERY_RATE", codes)

    def test_af_claseq_requires_two_separate_totals(self) -> None:
        table = self.root / "results" / "all_combined" / "recovery_benchmark_by_method.csv"
        with table.open(newline="", encoding="utf-8") as handle:
            rows = list(csv.DictReader(handle))
            columns = tuple(rows[0])
        for row in rows:
            if row["case"] == "ABL1" and row["entry"] == "af_claseq":
                row["state1_n_generated"] = row["n_generated"]
                row["state2_n_generated"] = row["n_generated"]
                row["state1_pass_n"] = row["n_generated"]
                row["state2_pass_n"] = row["n_generated"]
                break
        self._write_csv(table, columns, rows)

        codes = {issue.code for issue in self._errors()}
        self.assertIn("RECOVERY_DENOMINATOR", codes)

    def test_recovery_details_require_unique_stable_hit_keys(self) -> None:
        path = (
            self.root
            / "results"
            / "all_combined"
            / "recovery_passed_structures.csv.gz"
        )
        columns, rows = self._read_gzip_csv(path)
        rows.append(dict(rows[0]))
        rows[1]["structure_id"] = "/fs/private/user/model.pdb"
        self._write_gzip_csv(path, columns, rows)

        codes = {issue.code for issue in self._errors()}
        self.assertIn("RECOVERY_DETAILS_DUPLICATE", codes)
        self.assertIn("RECOVERY_DETAILS_ROW", codes)
        self.assertIn("RECOVERY_DETAILS_COVERAGE", codes)

    def test_recovery_details_check_pass_flags_against_rmsd_and_cutoff(self) -> None:
        path = (
            self.root
            / "results"
            / "all_combined"
            / "recovery_passed_structures.csv.gz"
        )
        columns, rows = self._read_gzip_csv(path)
        rows[0]["passes_state1"] = "False"
        rows[0]["passes_state2"] = "False"
        self._write_gzip_csv(path, columns, rows)

        codes = {issue.code for issue in self._errors()}
        self.assertIn("RECOVERY_DETAILS_ROW", codes)
        self.assertIn("RECOVERY_DETAILS_AGGREGATE", codes)

    def test_recovery_details_recompute_aggregate_rama_mean(self) -> None:
        path = (
            self.root
            / "results"
            / "all_combined"
            / "recovery_passed_structures.csv.gz"
        )
        columns, rows = self._read_gzip_csv(path)
        for row in rows:
            if row["case"] == "ABL1" and row["series"] == "BioEmu":
                row["rama_z_whole"] = "-9.0"
                row["rama_z_abs"] = "9.0"
                break
        self._write_gzip_csv(path, columns, rows)

        codes = {issue.code for issue in self._errors()}
        self.assertIn("RECOVERY_DETAILS_AGGREGATE", codes)

    def test_recovery_details_allow_documented_unavailable_rama_source(self) -> None:
        details = (
            self.root
            / "results"
            / "all_combined"
            / "recovery_passed_structures.csv.gz"
        )
        detail_columns, detail_rows = self._read_gzip_csv(details)
        for row in detail_rows:
            if row["case"] == "ABL1" and row["series"] == "BioEmu":
                row["rama_z_whole"] = ""
                row["rama_z_abs"] = ""
                row["rama_source"] = "unavailable_source"
                break
        self._write_gzip_csv(details, detail_columns, detail_rows)

        aggregate = (
            self.root
            / "results"
            / "all_combined"
            / "recovery_benchmark_by_method.csv"
        )
        with aggregate.open(newline="", encoding="utf-8") as handle:
            aggregate_rows = list(csv.DictReader(handle))
            aggregate_columns = tuple(aggregate_rows[0])
        for row in aggregate_rows:
            if row["case"] == "ABL1" and row["entry"] == "bioemu":
                for state in (1, 2):
                    row[f"state{state}_mean_abs_rama_z"] = ""
                    row[f"state{state}_rama_status"] = "unavailable_source"
                break
        self._write_csv(aggregate, aggregate_columns, aggregate_rows)

        codes = {issue.code for issue in self._errors()}
        self.assertNotIn("RECOVERY_DETAILS_ROW", codes)
        self.assertNotIn("RECOVERY_DETAILS_AGGREGATE", codes)


if __name__ == "__main__":
    unittest.main()
