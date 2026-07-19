"""Deterministic, path-safe identifiers for scored structures.

Public identifiers are derived from a method-specific logical source locator,
never from an absolute path or multiprocessing completion order.  Coordinate
paths are made relative to the directory representing that method's released
ensemble before hashing.  BioEmu trajectory frames use their explicit frame
index because no persistent per-frame PDB is required.
"""

from __future__ import annotations

import hashlib
import os
from pathlib import Path
import re
from typing import Iterable


_BIOEMU_FRAME = re.compile(
    r"(?:#frame=|(?:bioemu_)?(?:frame|sample)_)(\d+)(?:\.pdb)?$"
)
_ALPHAFOLD3_PROTOCOL_SAMPLE = re.compile(
    r"_seed-\d+_sample-\d+_model\.pdb$", re.IGNORECASE
)


def bioemu_frame_index(source: str | Path) -> int | None:
    """Return a BioEmu frame index encoded in a trajectory or PDB locator."""

    match = _BIOEMU_FRAME.search(str(source))
    return int(match.group(1)) if match else None


def is_alphafold3_protocol_sample(source: str | Path) -> bool:
    """Return whether a PDB is one configured seed/sample AF3 output.

    AlphaFold3 output directories can also contain a convenience ``*_model.pdb``
    copy of one sample. It remains in ``raw_data`` but is not scored as a 51st
    prediction for the configured 10-seed x 5-sample protocol.
    """

    return bool(_ALPHAFOLD3_PROTOCOL_SAMPLE.search(Path(source).name))


def logical_source_locator(
    method: str,
    source: str | Path,
    source_root: str | Path | None = None,
) -> str:
    """Build a machine-independent logical locator for one source structure."""

    if method == "bioemu":
        frame = bioemu_frame_index(source)
        if frame is None:
            raise ValueError(f"BioEmu source has no frame index: {source}")
        return f"bioemu/samples.xtc#frame={frame:05d}"

    path = Path(os.path.abspath(source))
    if source_root is None:
        raise ValueError(f"source_root is required for {method}: {source}")
    root = Path(os.path.abspath(source_root))
    try:
        # Lexical normalization is intentional: resolving thousands of paths on
        # an HPC filesystem is slow, and a symlink target is machine-specific.
        # The logical archive path is the path beneath the configured root.
        relative = path.relative_to(root)
    except ValueError as exc:
        raise ValueError(f"{source} is outside source root {source_root}") from exc
    return f"{method}/{relative.as_posix()}"


def stable_structure_id(
    method: str,
    source: str | Path,
    source_root: str | Path | None = None,
) -> str:
    """Return a deterministic public identifier for one structure."""

    if method == "bioemu":
        frame = bioemu_frame_index(source)
        if frame is None:
            raise ValueError(f"BioEmu source has no frame index: {source}")
        return f"bioemu_frame_{frame:05d}"

    locator = logical_source_locator(method, source, source_root)
    digest = hashlib.sha256(locator.encode("utf-8")).hexdigest()[:20]
    return f"{method}__{digest}"


def assign_structure_ids(
    method: str,
    sources: Iterable[str | Path],
    source_root: str | Path | None = None,
) -> dict[str, str]:
    """Assign unique deterministic IDs to a collection of source locators."""

    source_list = [str(source) for source in sources]
    if len(source_list) != len(set(source_list)):
        raise ValueError(f"duplicate source locator for method {method}")
    mapping = {
        str(source): stable_structure_id(method, source, source_root)
        for source in source_list
    }
    if len(mapping) != len(set(mapping.values())):
        raise ValueError(f"structure-ID collision for method {method}")
    return mapping
