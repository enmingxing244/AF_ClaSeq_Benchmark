#!/usr/bin/env python3
"""
Compute Ca-atom RMSD for all methods' structures against reference states.

Supports configurable superposition and RMSD residue indices per reference,
and streaming directly from BioEmu XTC trajectories without extracting PDBs.

Output CSV columns: method, structure_id, rmsd_state1, rmsd_state2
"""

import os
import sys
import argparse
import yaml
import tempfile
import shutil
import logging
import numpy as np
import pandas as pd
from concurrent.futures import ProcessPoolExecutor, as_completed
from Bio.PDB import PDBParser, Superimposer

from structure_ids import assign_structure_ids, is_alphafold3_protocol_sample


logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
    datefmt="%H:%M:%S",
)
log = logging.getLogger(__name__)

DEFAULT_METHODS = [
    "af_claseq", "bioemu", "alphaflow", "cfold", "speach_af",
    "alphafold3", "af_cluster",
]


def _write_csv_atomic(frame, path):
    """Replace a CSV only after its complete candidate has been written."""

    directory = os.path.dirname(os.path.abspath(path))
    os.makedirs(directory, exist_ok=True)
    with tempfile.NamedTemporaryFile(
        mode="w", suffix=".tmp", prefix=os.path.basename(path) + ".",
        dir=directory, delete=False,
    ) as handle:
        temporary = handle.name
    # If writing fails, retain the .tmp candidate in the ignored run/output
    # area for diagnosis; only a complete candidate replaces the destination.
    frame.to_csv(temporary, index=False)
    os.replace(temporary, path)

_pdb_parser = PDBParser(QUIET=True)


def _extract_indices(spec):
    """Convert index spec (single range or list of ranges) to a sorted list of ints."""
    if spec is None:
        return None
    if isinstance(spec, list):
        indices = []
        for r in spec:
            indices.extend(range(r["start"], r["end"] + 1))
        return sorted(indices)
    return list(range(spec["start"], spec["end"] + 1))


def _get_all_ca_atoms(structure, chain_id="A"):
    """Extract all CA atoms in residue order from a chain, regardless of PDB numbering."""
    from Bio.PDB.Polypeptide import is_aa
    model = structure[0]
    if chain_id not in model:
        chains = list(model.get_chains())
        if len(chains) == 1:
            chain_id = chains[0].id
        else:
            return []
    ca_atoms = []
    for res in model[chain_id].get_residues():
        if is_aa(res, standard=True) and res.has_id("CA"):
            ca_atoms.append(res["CA"])
    return ca_atoms


def _select_by_position(ca_atoms, indices):
    """Select CA atoms by 1-based positional index (not PDB residue number)."""
    selected = []
    for idx in indices:
        pos = idx - 1
        if 0 <= pos < len(ca_atoms):
            selected.append(ca_atoms[pos])
    return selected


def _resolve_chain(structure, chain_id):
    """Resolve chain_id, falling back to the only chain if specified one doesn't exist."""
    model = structure[0]
    if chain_id in model:
        return model[chain_id]
    chains = list(model.get_chains())
    if len(chains) == 1:
        return chains[0]
    return None


def _select_ref_and_tgt(
    ref_struct,
    ref_chain_id,
    tgt_ca_atoms,
    reference_indices,
    target_positions=None,
):
    """Select paired reference residue IDs and 1-based target positions.

    ``target_positions`` defaults to ``reference_indices`` for backward
    compatibility.  Explicit target positions are needed when an experimental
    reference omits N-terminal residues or otherwise uses numbering that does
    not match the predicted full-length chain.
    """
    if target_positions is None:
        target_positions = reference_indices
    if len(reference_indices) != len(target_positions):
        raise ValueError(
            "reference indices and target positions must have equal lengths "
            f"({len(reference_indices)} != {len(target_positions)})"
        )
    from Bio.PDB.Polypeptide import is_aa
    chain = _resolve_chain(ref_struct, ref_chain_id)
    if chain is None:
        return [], []
    ref_selected = []
    tgt_selected = []
    for reference_index, target_position in zip(reference_indices, target_positions):
        try:
            res = chain[(' ', reference_index, ' ')]
        except KeyError:
            continue
        if not (is_aa(res, standard=True) and res.has_id('CA')):
            continue
        pos = target_position - 1
        if 0 <= pos < len(tgt_ca_atoms):
            ref_selected.append(res['CA'])
            tgt_selected.append(tgt_ca_atoms[pos])
    return ref_selected, tgt_selected


def compute_ca_rmsd(target_pdb, reference_pdb, superposition_indices, rmsd_indices,
                    ref_chain_id="A", tgt_chain_id="A",
                    target_superposition_positions=None,
                    target_rmsd_positions=None):
    """Compute Ca-RMSD: superimpose on superposition_indices, measure RMSD on rmsd_indices.

    Uses PDB residue numbers for experimental references and independent 1-based
    positional indexing for predicted targets.  Target positions default to the
    reference indices for backward compatibility.
    """
    try:
        ref_struct = _pdb_parser.get_structure("ref", reference_pdb)
        tgt_struct = _pdb_parser.get_structure("tgt", target_pdb)

        tgt_all_ca = _get_all_ca_atoms(tgt_struct, tgt_chain_id)

        ref_sup, tgt_sup = _select_ref_and_tgt(
            ref_struct,
            ref_chain_id,
            tgt_all_ca,
            superposition_indices,
            target_superposition_positions,
        )

        if len(ref_sup) < 3 or len(tgt_sup) < 3:
            return np.nan

        sup = Superimposer()
        sup.set_atoms(ref_sup, tgt_sup)
        sup.apply(tgt_struct.get_atoms())

        ref_rmsd, tgt_rmsd = _select_ref_and_tgt(
            ref_struct,
            ref_chain_id,
            tgt_all_ca,
            rmsd_indices,
            target_rmsd_positions,
        )

        if not ref_rmsd or not tgt_rmsd or len(ref_rmsd) != len(tgt_rmsd):
            return np.nan

        coords_ref = np.array([a.get_coord() for a in ref_rmsd])
        coords_tgt = np.array([a.get_coord() for a in tgt_rmsd])
        diff = coords_ref - coords_tgt
        return float(np.sqrt(np.mean(np.sum(diff * diff, axis=1))))
    except Exception as e:
        log.debug(f"RMSD error on {target_pdb}: {e}")
        return np.nan


def _compute_single_pdb(args):
    """Worker: compute RMSD to both reference states for one PDB file."""
    if len(args) == 16:
        (pdb_path, ref1, ref2, sup_idx1, rmsd_idx1, sup_idx2, rmsd_idx2,
         ref_chain1, ref_chain2, tgt_chain, tgt_sup1, tgt_rmsd1, tgt_sup2,
         tgt_rmsd2, method, structure_id) = args
    elif len(args) == 12:
        (pdb_path, ref1, ref2, sup_idx1, rmsd_idx1, sup_idx2, rmsd_idx2,
         ref_chain1, ref_chain2, tgt_chain, method, structure_id) = args
        tgt_sup1, tgt_rmsd1 = sup_idx1, rmsd_idx1
        tgt_sup2, tgt_rmsd2 = sup_idx2, rmsd_idx2
    elif len(args) == 11:
        # Backward compatibility for private recovery utilities that use this
        # worker to retain an internal path-level provenance join.
        (pdb_path, ref1, ref2, sup_idx1, rmsd_idx1, sup_idx2, rmsd_idx2,
         ref_chain1, ref_chain2, tgt_chain, method) = args
        structure_id = None
        tgt_sup1, tgt_rmsd1 = sup_idx1, rmsd_idx1
        tgt_sup2, tgt_rmsd2 = sup_idx2, rmsd_idx2
    else:
        raise ValueError(f"unsupported RMSD worker task length: {len(args)}")
    rmsd1 = compute_ca_rmsd(
        pdb_path, ref1, sup_idx1, rmsd_idx1, ref_chain1, tgt_chain,
        tgt_sup1, tgt_rmsd1,
    )
    rmsd2 = compute_ca_rmsd(
        pdb_path, ref2, sup_idx2, rmsd_idx2, ref_chain2, tgt_chain,
        tgt_sup2, tgt_rmsd2,
    )
    return {
        "method": method,
        "structure_id": structure_id,
        "pdb": pdb_path,
        "rmsd_state1": rmsd1,
        "rmsd_state2": rmsd2,
    }


def _parallel_compute(tasks, workers):
    if workers == 1:
        results = []
        for i, task in enumerate(tasks):
            results.append(_compute_single_pdb(task))
            if (i + 1) % 100 == 0:
                log.info(f"  Processed {i + 1}/{len(tasks)}")
        return results

    results = []
    errors = []
    with ProcessPoolExecutor(max_workers=workers) as pool:
        futures = {pool.submit(_compute_single_pdb, t): t for t in tasks}
        for i, future in enumerate(as_completed(futures)):
            try:
                results.append(future.result())
            except Exception as e:
                task = futures[future]
                errors.append(f"{task[0]}: {e}")
            if (i + 1) % 100 == 0:
                log.info(f"  Processed {i + 1}/{len(tasks)}")
    if errors:
        raise RuntimeError(
            f"{len(errors)} RMSD worker(s) failed; first errors: {errors[:5]}"
        )
    return results


def find_pdbs(directory):
    pdbs = []
    for root, _, files in os.walk(directory):
        for f in files:
            if f.endswith(".pdb"):
                pdbs.append(os.path.join(root, f))
    return sorted(pdbs)


def stream_bioemu_xtc(xtc_path, topology_path, tmp_dir, chunk_size=500):
    """Stream BioEmu XTC trajectory in chunks and write each frame as a temp PDB.

    Uses md.iterload() to avoid loading the full trajectory into memory.
    Returns list of temp PDB paths. Caller is responsible for cleanup.
    """
    try:
        import mdtraj as md
    except ImportError:
        log.error("mdtraj is required for BioEmu XTC streaming. Install with: pip install mdtraj")
        sys.exit(1)

    pdb_paths = []
    frame_idx = 0
    for chunk in md.iterload(xtc_path, top=topology_path, chunk=chunk_size):
        for i in range(chunk.n_frames):
            out_path = os.path.join(tmp_dir, f"bioemu_frame_{frame_idx:05d}.pdb")
            chunk[i].save_pdb(out_path)
            pdb_paths.append(out_path)
            frame_idx += 1
        if frame_idx % 1000 == 0:
            log.info(f"  Extracted {frame_idx} frames to temp PDBs so far...")

    log.info(f"Extracted all {frame_idx} frames to {tmp_dir}")
    return pdb_paths


def _get_ref_config(cfg, state_key):
    """Get reference IDs and independently configurable target positions."""
    ref = cfg["references"][state_key]
    sup = _extract_indices(ref.get("superposition_indices"))
    rmsd = _extract_indices(ref.get("rmsd_indices"))
    target_sup = _extract_indices(
        ref.get("target_superposition_positions", ref.get("superposition_indices"))
    )
    target_rmsd = _extract_indices(
        ref.get("target_rmsd_positions", ref.get("rmsd_indices"))
    )
    for label, reference_values, target_values in (
        ("superposition", sup, target_sup),
        ("RMSD", rmsd, target_rmsd),
    ):
        if not reference_values or not target_values:
            raise ValueError(f"{state_key}: {label} mapping must be non-empty")
        if len(reference_values) != len(target_values):
            raise ValueError(
                f"{state_key}: {label} reference/target mapping lengths differ "
                f"({len(reference_values)} != {len(target_values)})"
            )
    chain_id = ref.get("chain_id", "A")
    return ref["pdb"], chain_id, sup, rmsd, target_sup, target_rmsd


def main():
    parser = argparse.ArgumentParser(description="Compute Ca-RMSD for benchmark")
    parser.add_argument("config", help="Path to benchmark config YAML")
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--bioemu-pdbs", help="Path to pre-extracted BioEmu PDB directory (skips XTC streaming)")
    parser.add_argument(
        "--run-record-dir",
        help="Ignored directory for extraction logs (default: run_records/<case>)",
    )
    parser.add_argument(
        "--output-csv",
        help="optional output path (required when computing a method subset)",
    )
    parser.add_argument("--methods", nargs="+",
                        default=DEFAULT_METHODS)
    args = parser.parse_args()

    with open(args.config) as f:
        cfg = yaml.safe_load(f)

    raw_dir = cfg["raw_data_dir"]
    results_dir = cfg["results_dir"]
    run_record_dir = args.run_record_dir or os.path.join(
        "run_records", cfg.get("case_name", "unknown_case")
    )
    if set(args.methods) != set(DEFAULT_METHODS) and not args.output_csv:
        raise ValueError("--output-csv is required when --methods selects a subset")

    (ref1_pdb, ref_chain1, sup_idx1, rmsd_idx1,
     tgt_sup1, tgt_rmsd1) = _get_ref_config(cfg, "state1")
    (ref2_pdb, ref_chain2, sup_idx2, rmsd_idx2,
     tgt_sup2, tgt_rmsd2) = _get_ref_config(cfg, "state2")

    # AF_ClaSeq sampled structures may use a different chain than the reference
    af_claseq_chain = cfg.get("af_claseq", {}).get("chain_id", "A")

    all_results = []
    submitted_tasks = []

    def _make_task(pdb, method, structure_id, tgt_chain="A"):
        return (pdb, ref1_pdb, ref2_pdb, sup_idx1, rmsd_idx1, sup_idx2, rmsd_idx2,
                ref_chain1, ref_chain2, tgt_chain, tgt_sup1, tgt_rmsd1,
                tgt_sup2, tgt_rmsd2, method, structure_id)

    def _make_tasks(pdbs, method, source_root, tgt_chain="A"):
        identifiers = assign_structure_ids(method, pdbs, source_root)
        return [_make_task(p, method, identifiers[p], tgt_chain) for p in pdbs]

    def _compute_tasks(tasks):
        submitted_tasks.extend(tasks)
        all_results.extend(_parallel_compute(tasks, args.workers))

    # --- AF_ClaSeq ---
    if "af_claseq" in args.methods:
        landscape_dir = cfg["af_claseq"].get("landscape_dir")
        if landscape_dir and os.path.isdir(landscape_dir):
            pdbs = find_pdbs(landscape_dir)
            log.info(f"Computing RMSD for {len(pdbs)} AF_ClaSeq landscape structures...")
            tasks = _make_tasks(pdbs, "af_claseq", landscape_dir, af_claseq_chain)
            _compute_tasks(tasks)

        for state_key, label in [("pure_pred_state1", "af_claseq_pure_s1"),
                                 ("pure_pred_state2", "af_claseq_pure_s2")]:
            pred_dir = cfg["af_claseq"].get(state_key)
            if pred_dir and os.path.isdir(pred_dir):
                pdbs = find_pdbs(pred_dir)
                log.info(f"Computing RMSD for {len(pdbs)} {label} structures...")
                tasks = _make_tasks(pdbs, label, pred_dir, af_claseq_chain)
                _compute_tasks(tasks)

    # --- BioEmu: use pre-extracted PDBs if provided, otherwise stream from XTC ---
    if "bioemu" in args.methods:
        if args.bioemu_pdbs and os.path.isdir(args.bioemu_pdbs):
            pdb_paths = find_pdbs(args.bioemu_pdbs)
            if pdb_paths:
                log.info(f"Using {len(pdb_paths)} pre-extracted BioEmu PDBs from {args.bioemu_pdbs}")
                tasks = _make_tasks(pdb_paths, "bioemu", None)
                _compute_tasks(tasks)
            else:
                log.warning(f"--bioemu-pdbs directory '{args.bioemu_pdbs}' exists but contains no PDB files")
        else:
            bioemu_dir = os.path.join(raw_dir, "bioemu")
            xtc_path = os.path.join(bioemu_dir, "samples.xtc")
            top_path = os.path.join(bioemu_dir, "topology.pdb")

            if os.path.exists(xtc_path) and os.path.exists(top_path):
                os.makedirs(run_record_dir, exist_ok=True)
                tmp_dir = tempfile.mkdtemp(
                    prefix="bioemu_rmsd_frames_", dir=run_record_dir
                )
                log_path = os.path.join(tmp_dir, "extraction.log")
                file_handler = logging.FileHandler(log_path)
                file_handler.setFormatter(logging.Formatter("%(asctime)s [%(levelname)s] %(message)s"))
                log.addHandler(file_handler)
                log.info(f"BioEmu temp dir: {tmp_dir}")

                try:
                    pdb_paths = stream_bioemu_xtc(xtc_path, top_path, tmp_dir)
                    log.info(f"Running RMSD on {len(pdb_paths)} BioEmu frames with {args.workers} workers...")
                    tasks = _make_tasks(pdb_paths, "bioemu", None)
                    _compute_tasks(tasks)
                finally:
                    log.removeHandler(file_handler)
                    file_handler.close()
                    os.makedirs(run_record_dir, exist_ok=True)
                    if os.path.exists(log_path):
                        shutil.copy2(
                            log_path,
                            os.path.join(run_record_dir, "bioemu_rmsd.log"),
                        )
                    log.info(f"Preserved extracted BioEmu frames in {tmp_dir}")
            else:
                log.warning(f"BioEmu XTC not found at {xtc_path}")

    # --- Other methods: find PDBs on disk ---
    for method in ["alphaflow", "cfold", "speach_af", "alphafold3", "af_cluster"]:
        if method not in args.methods:
            continue
        method_base = os.path.join(raw_dir, method)
        pdbs = []
        source_root = None
        for subdir in ["pdbs", "groups", "raw", ""]:
            candidate = os.path.join(method_base, subdir) if subdir else method_base
            if os.path.isdir(candidate):
                pdbs = find_pdbs(candidate)
                if pdbs:
                    source_root = candidate
                    break
        if not pdbs:
            log.warning(f"No PDB files found for {method} in {method_base}")
            continue
        if method == "alphafold3":
            protocol_pdbs = [p for p in pdbs if is_alphafold3_protocol_sample(p)]
            skipped = len(pdbs) - len(protocol_pdbs)
            if skipped:
                log.info(
                    "Retaining %d AlphaFold3 convenience file(s) in raw_data "
                    "but excluding them from the 10-seed x 5-sample benchmark",
                    skipped,
                )
            pdbs = protocol_pdbs
            if not pdbs:
                log.warning("No protocol AlphaFold3 seed/sample PDBs found")
                continue
        log.info(f"Computing RMSD for {len(pdbs)} {method} structures...")
        tasks = _make_tasks(pdbs, method, source_root)
        _compute_tasks(tasks)

    if not all_results:
        log.error("No results to write.")
        return

    df = pd.DataFrame(all_results)
    if df["structure_id"].isna().any():
        raise RuntimeError("missing deterministic structure IDs")
    if df.duplicated(["method", "structure_id"]).any():
        raise RuntimeError("duplicate deterministic structure IDs")
    expected_keys = {(task[-2], task[-1]) for task in submitted_tasks}
    observed_keys = set(zip(df["method"], df["structure_id"]))
    if len(df) != len(submitted_tasks) or observed_keys != expected_keys:
        raise RuntimeError(
            "incomplete RMSD result set: "
            f"submitted={len(submitted_tasks)}, returned={len(df)}, "
            f"missing_keys={len(expected_keys - observed_keys)}"
        )
    required_methods = set(args.methods)
    if "af_claseq" in required_methods:
        required_methods.remove("af_claseq")
        required_methods.update(
            {"af_claseq", "af_claseq_pure_s1", "af_claseq_pure_s2"}
        )
    missing_methods = required_methods.difference(df["method"].unique())
    if missing_methods:
        raise RuntimeError(
            f"requested methods produced no RMSD rows: {sorted(missing_methods)}"
        )
    if not np.isfinite(df[["rmsd_state1", "rmsd_state2"]].to_numpy(dtype=float)).all():
        raise RuntimeError("non-finite RMSD values; canonical output was not replaced")
    os.makedirs(run_record_dir, exist_ok=True)
    provenance_path = os.path.join(
        run_record_dir, "rmsd_structure_manifest.csv"
    )
    (
        df[["method", "structure_id", "pdb"]]
        .sort_values(["method", "structure_id"])
        .pipe(_write_csv_atomic, provenance_path)
    )
    log.info(f"Wrote private structure manifest to {provenance_path}")
    df = (
        df[["method", "structure_id", "rmsd_state1", "rmsd_state2"]]
        .sort_values(["method", "structure_id"])
        .reset_index(drop=True)
    )
    out_csv = args.output_csv or os.path.join(results_dir, "rmsd_scores.csv")
    _write_csv_atomic(df, out_csv)
    log.info(f"Wrote {len(df)} rows to {out_csv}")

    print("\n=== RMSD Summary ===")
    state1_name = cfg["references"]["state1"]["name"]
    state2_name = cfg["references"]["state2"]["name"]
    summary = df.groupby("method").agg(
        n=("structure_id", "count"),
        best_rmsd_s1=("rmsd_state1", "min"),
        best_rmsd_s2=("rmsd_state2", "min"),
        mean_rmsd_s1=("rmsd_state1", "mean"),
        mean_rmsd_s2=("rmsd_state2", "mean"),
    ).round(4)
    summary.columns = ["N", f"Best->{state1_name}", f"Best->{state2_name}",
                        f"Mean->{state1_name}", f"Mean->{state2_name}"]
    print(summary.to_string())


if __name__ == "__main__":
    main()
