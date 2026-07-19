"""Tests for deterministic public structure identifiers."""

from __future__ import annotations

from pathlib import Path
import sys
import unittest


SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"
sys.path.insert(0, str(SCRIPTS))
from structure_ids import (  # noqa: E402
    assign_structure_ids,
    is_alphafold3_protocol_sample,
    stable_structure_id,
)


class StructureIdentifierTests(unittest.TestCase):
    def test_relocated_tree_has_identical_identifier(self) -> None:
        first = stable_structure_id(
            "cfold", "/machine-a/cfold/groups/model_1.pdb", "/machine-a/cfold/groups"
        )
        second = stable_structure_id(
            "cfold", "/archive-b/cfold/groups/model_1.pdb", "/archive-b/cfold/groups"
        )
        self.assertEqual(first, second)

    def test_bioemu_identifier_uses_frame_index(self) -> None:
        self.assertEqual(
            "bioemu_frame_00007",
            stable_structure_id("bioemu", "/tmp/bioemu_frame_00007.pdb"),
        )
        self.assertEqual(
            "bioemu_frame_00007",
            stable_structure_id("bioemu", "samples.xtc#frame=7"),
        )
        self.assertEqual(
            "bioemu_frame_00007",
            stable_structure_id("bioemu", "/legacy/bioemu_sample_0007.pdb"),
        )

    def test_assignment_is_independent_of_input_order(self) -> None:
        root = "/archive/method"
        forward = [f"{root}/a.pdb", f"{root}/b.pdb"]
        reverse = list(reversed(forward))
        self.assertEqual(
            assign_structure_ids("alphaflow", forward, root),
            assign_structure_ids("alphaflow", reverse, root),
        )

    def test_alphafold3_convenience_copy_is_not_a_protocol_sample(self) -> None:
        self.assertTrue(
            is_alphafold3_protocol_sample(
                "/raw/abl1_seed-1425_sample-0_model.pdb"
            )
        )
        self.assertFalse(is_alphafold3_protocol_sample("/raw/abl1_model.pdb"))

    def test_duplicate_sources_are_rejected(self) -> None:
        with self.assertRaisesRegex(ValueError, "duplicate source"):
            assign_structure_ids(
                "cfold",
                ["/archive/cfold/a.pdb", "/archive/cfold/a.pdb"],
                "/archive/cfold",
            )


if __name__ == "__main__":
    unittest.main()
