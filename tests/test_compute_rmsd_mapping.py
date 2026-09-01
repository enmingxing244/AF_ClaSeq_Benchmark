"""Regression tests for independent reference IDs and target positions."""

from __future__ import annotations

from pathlib import Path
import sys

import pytest
import yaml


REPO = Path(__file__).resolve().parents[1]
SCRIPTS = REPO / "scripts"
sys.path.insert(0, str(SCRIPTS))

from compute_rmsd import (  # noqa: E402
    _get_ref_config,
    _select_ref_and_tgt,
    compute_ca_rmsd,
)


def _pdb_atom(serial: int, residue: int, xyz: tuple[float, float, float]) -> str:
    x, y, z = xyz
    return (
        f"ATOM  {serial:5d}  CA  ALA A{residue:4d}    "
        f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00 20.00           C  \n"
    )


def _write_ca_pdb(path: Path, residues: list[tuple[int, tuple[float, float, float]]]) -> None:
    path.write_text(
        "".join(_pdb_atom(serial, residue, xyz)
                for serial, (residue, xyz) in enumerate(residues, start=1))
        + "TER\nEND\n"
    )


def test_explicit_target_position_corrects_n_terminal_offset(tmp_path: Path) -> None:
    reference = tmp_path / "reference.pdb"
    target = tmp_path / "target.pdb"
    reference_xyz = [
        (0.0, 0.0, 0.0),
        (2.0, 0.0, 0.0),
        (0.0, 3.0, 0.0),
        (0.0, 0.0, 4.0),
    ]
    _write_ca_pdb(
        reference,
        [(residue, xyz) for residue, xyz in zip(range(5, 9), reference_xyz)],
    )
    target_xyz = [
        (8.0, 8.0, 8.0),
        (7.0, -3.0, 2.0),
        (-5.0, 6.0, 1.0),
        (9.0, 1.0, -4.0),
        (3.0, 7.0, 9.0),
        *reference_xyz,
    ]
    _write_ca_pdb(
        target,
        [(position, xyz) for position, xyz in enumerate(target_xyz, start=1)],
    )

    explicit = compute_ca_rmsd(
        str(target),
        str(reference),
        [5, 6, 7, 8],
        [5, 6, 7, 8],
        target_superposition_positions=[6, 7, 8, 9],
        target_rmsd_positions=[6, 7, 8, 9],
    )
    legacy = compute_ca_rmsd(
        str(target), str(reference), [5, 6, 7, 8], [5, 6, 7, 8]
    )

    assert explicit == pytest.approx(0.0, abs=1e-6)
    assert legacy > 0.5


def test_omitted_target_positions_preserve_same_index_behavior(tmp_path: Path) -> None:
    reference = tmp_path / "reference.pdb"
    target = tmp_path / "target.pdb"
    xyz = [(0.0, 0.0, 0.0), (2.0, 0.0, 0.0), (0.0, 3.0, 0.0)]
    residues = [(position, coord) for position, coord in enumerate(xyz, start=1)]
    _write_ca_pdb(reference, residues)
    _write_ca_pdb(target, residues)

    implicit = compute_ca_rmsd(str(target), str(reference), [1, 2, 3], [1, 2, 3])
    explicit = compute_ca_rmsd(
        str(target),
        str(reference),
        [1, 2, 3],
        [1, 2, 3],
        target_superposition_positions=[1, 2, 3],
        target_rmsd_positions=[1, 2, 3],
    )
    assert implicit == pytest.approx(explicit, abs=1e-12)


def test_mapping_length_mismatch_is_rejected() -> None:
    cfg = {
        "references": {
            "state1": {
                "pdb": "reference.pdb",
                "superposition_indices": {"start": 1, "end": 3},
                "rmsd_indices": {"start": 1, "end": 3},
                "target_superposition_positions": {"start": 2, "end": 3},
            }
        }
    }
    with pytest.raises(ValueError, match="mapping lengths differ"):
        _get_ref_config(cfg, "state1")


def test_calm_config_records_verified_offset_mapping() -> None:
    with (REPO / "configs/per_case/CALM_BOVIN.yaml").open() as handle:
        cfg = yaml.safe_load(handle)

    _, _, sup1, rmsd1, target_sup1, target_rmsd1 = _get_ref_config(cfg, "state1")
    _, _, sup2, rmsd2, target_sup2, target_rmsd2 = _get_ref_config(cfg, "state2")

    assert (sup1[0], target_sup1[0], sup1[-1], target_sup1[-1]) == (5, 6, 146, 147)
    assert (rmsd1[0], target_rmsd1[0], rmsd1[-1], target_rmsd1[-1]) == (5, 6, 146, 147)
    assert (sup2[0], target_sup2[0], sup2[-1], target_sup2[-1]) == (4, 5, 147, 148)
    assert (rmsd2[0], target_rmsd2[0], rmsd2[-1], target_rmsd2[-1]) == (4, 5, 147, 148)


def test_selector_rejects_unpaired_lists() -> None:
    with pytest.raises(ValueError, match="equal lengths"):
        _select_ref_and_tgt(None, "A", [], [1, 2], [1])
