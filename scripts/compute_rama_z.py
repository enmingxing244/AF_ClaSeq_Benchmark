#!/usr/bin/env python3
"""
Compute Ramachandran analysis and Rama-Z scores for all methods' structures.

Uses CCTBX's mmtbx.validation.ramalyze and mmtbx.validation.rama_z.
CCTBX is required — no fallback. If CCTBX is not available, the script fails.

Supports streaming directly from BioEmu XTC trajectories.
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
    frame.to_csv(temporary, index=False)
    os.replace(temporary, path)


def compute_rama_cctbx(pdb_path):
    """Compute Ramachandran stats + Rama-Z using CCTBX."""
    import iotbx.pdb
    import mmtbx.model
    from mmtbx.validation import ramalyze
    from mmtbx.validation.rama_z import rama_z

    try:
        pdb_inp = iotbx.pdb.input(file_name=pdb_path)
        model = mmtbx.model.manager(model_input=pdb_inp, log=None)

        rama = ramalyze.ramalyze(pdb_hierarchy=model.get_hierarchy(), outliers_only=False)

        result = {
            "rama_favored": rama.percent_favored,
            "rama_allowed": rama.percent_allowed,
            "rama_outliers": rama.percent_outliers,
            "n_residues": rama.n_total,
            "rama_z_whole": np.nan, "rama_z_whole_sigma": np.nan,
            "rama_z_helix": np.nan, "rama_z_helix_sigma": np.nan,
            "rama_z_sheet": np.nan, "rama_z_sheet_sigma": np.nan,
            "rama_z_loop": np.nan, "rama_z_loop_sigma": np.nan,
        }

        try:
            rz = rama_z(models=[model], log=None)
            scores = rz.get_z_scores()
            if scores:
                for key, field in [("W", "whole"), ("H", "helix"), ("S", "sheet"), ("L", "loop")]:
                    if scores.get(key) and scores[key][0] is not None:
                        result[f"rama_z_{field}"] = scores[key][0]
                        result[f"rama_z_{field}_sigma"] = scores[key][1]
        except Exception:
            pass

        return result
    except Exception as e:
        log.warning(f"CCTBX error on {os.path.basename(pdb_path)}: {e}")
        return None


def _process_single(args):
    """Worker: compute Rama stats for one PDB."""
    pdb_path, method, structure_id = args
    stats = compute_rama_cctbx(pdb_path)
    if stats is None:
        return None
    stats["method"] = method
    stats["structure_id"] = structure_id
    return stats


def find_pdbs(directory):
    pdbs = []
    for root, _, files in os.walk(directory):
        for f in files:
            if f.endswith(".pdb"):
                pdbs.append(os.path.join(root, f))
    return sorted(pdbs)


def stream_bioemu_xtc(xtc_path, topology_path, tmp_dir, chunk_size=500):
    """Stream BioEmu XTC in chunks and write each frame as a temp PDB.

    Uses md.iterload() to avoid loading the full trajectory into memory.
    """
    try:
        import mdtraj as md
    except ImportError:
        log.warning("mdtraj not available — skipping BioEmu XTC streaming for Rama analysis")
        return []

    pdb_paths = []
    frame_idx = 0
    for chunk in md.iterload(xtc_path, top=topology_path, chunk=chunk_size):
        for i in range(chunk.n_frames):
            out_path = os.path.join(tmp_dir, f"bioemu_frame_{frame_idx:05d}.pdb")
            chunk[i].save_pdb(out_path)
            pdb_paths.append(out_path)
            frame_idx += 1
        if frame_idx % 1000 == 0 or frame_idx == chunk.n_frames:
            log.info(f"  Extracted {frame_idx} frames so far...")

    log.info(f"Extracted all {frame_idx} frames to {tmp_dir}")
    return pdb_paths


def main():
    parser = argparse.ArgumentParser(description="Compute Ramachandran / Rama-Z scores (CCTBX required)")
    parser.add_argument("config", help="Path to benchmark config YAML")
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--bioemu-pdbs", help="Path to pre-extracted BioEmu PDB directory (skips XTC streaming)")
    parser.add_argument(
        "--run-record-dir",
        help="Ignored directory for extraction logs (default: run_records/<case>)",
    )
    parser.add_argument(
        "--output-csv",
        help="optional output path (default: <results_dir>/rama_scores.csv)",
    )
    parser.add_argument("--methods", nargs="+",
                        default=DEFAULT_METHODS)
    args = parser.parse_args()

    # Verify CCTBX is available — fail immediately if not
    try:
        import iotbx.pdb
        import mmtbx.model
        from mmtbx.validation import ramalyze
        from mmtbx.validation.rama_z import rama_z
    except ImportError:
        log.error("CCTBX is required for Ramachandran analysis. "
                  "Run this script under the cctbx_validate conda environment: "
                  "conda run -n cctbx_validate python compute_rama_z.py ...")
        sys.exit(1)

    log.info("CCTBX available — using mmtbx.validation.ramalyze + rama_z")

    with open(args.config) as f:
        cfg = yaml.safe_load(f)

    raw_dir = cfg["raw_data_dir"]
    results_dir = cfg["results_dir"]
    run_record_dir = args.run_record_dir or os.path.join(
        "run_records", cfg.get("case_name", "unknown_case")
    )
    if set(args.methods) != set(DEFAULT_METHODS) and not args.output_csv:
        raise ValueError("--output-csv is required when --methods selects a subset")

    method_sources = {}

    def register(method, pdbs, source_root):
        identifiers = assign_structure_ids(method, pdbs, source_root)
        method_sources[method] = [(p, identifiers[p]) for p in pdbs]

    # AF_ClaSeq
    if "af_claseq" in args.methods:
        for label, key in [("af_claseq_pure_s1", "pure_pred_state1"),
                           ("af_claseq_pure_s2", "pure_pred_state2")]:
            d = cfg["af_claseq"].get(key)
            if d and os.path.isdir(d):
                pure_pdbs = find_pdbs(d)
                if pure_pdbs:
                    register(label, pure_pdbs, d)
        landscape_dir = cfg["af_claseq"].get("landscape_dir")
        if landscape_dir and os.path.isdir(landscape_dir):
            all_landscape_pdbs = find_pdbs(landscape_dir)
            identifiers = assign_structure_ids(
                "af_claseq", all_landscape_pdbs, landscape_dir
            )
            landscape_pdbs = all_landscape_pdbs
            if len(all_landscape_pdbs) > 400:
                rng = np.random.default_rng(42)
                landscape_pdbs = sorted(
                    map(str, rng.choice(all_landscape_pdbs, 400, replace=False))
                )
            if landscape_pdbs:
                method_sources["af_claseq"] = [
                    (p, identifiers[p]) for p in landscape_pdbs
                ]

    # BioEmu: use pre-extracted PDBs if provided, otherwise stream from XTC
    bioemu_tmp_dir = None
    if "bioemu" in args.methods:
        if args.bioemu_pdbs and os.path.isdir(args.bioemu_pdbs):
            pdb_paths = find_pdbs(args.bioemu_pdbs)
            if pdb_paths:
                log.info(f"Using {len(pdb_paths)} pre-extracted BioEmu PDBs from {args.bioemu_pdbs}")
                register("bioemu", pdb_paths, None)
        else:
            bioemu_dir = os.path.join(raw_dir, "bioemu")
            xtc_path = os.path.join(bioemu_dir, "samples.xtc")
            top_path = os.path.join(bioemu_dir, "topology.pdb")

            if os.path.exists(xtc_path) and os.path.exists(top_path):
                os.makedirs(run_record_dir, exist_ok=True)
                bioemu_tmp_dir = tempfile.mkdtemp(
                    prefix="bioemu_rama_frames_", dir=run_record_dir
                )
                log_path = os.path.join(bioemu_tmp_dir, "extraction.log")
                file_handler = logging.FileHandler(log_path)
                file_handler.setFormatter(logging.Formatter("%(asctime)s [%(levelname)s] %(message)s"))
                log.addHandler(file_handler)
                log.info(f"BioEmu temp dir: {bioemu_tmp_dir}")

                pdb_paths = stream_bioemu_xtc(xtc_path, top_path, bioemu_tmp_dir)
                register("bioemu", pdb_paths, None)
            else:
                log.warning(f"BioEmu XTC not found at {xtc_path}")

    # Other methods
    for method in ["alphaflow", "cfold", "speach_af", "alphafold3", "af_cluster"]:
        if method not in args.methods:
            continue
        method_base = os.path.join(raw_dir, method)
        for subdir in ["pdbs", "groups", "raw", ""]:
            pdb_dir = os.path.join(method_base, subdir) if subdir else method_base
            if os.path.isdir(pdb_dir):
                pdbs = find_pdbs(pdb_dir)
                if pdbs:
                    if method == "alphafold3":
                        protocol_pdbs = [
                            p for p in pdbs if is_alphafold3_protocol_sample(p)
                        ]
                        skipped = len(pdbs) - len(protocol_pdbs)
                        if skipped:
                            log.info(
                                "Retaining %d AlphaFold3 convenience file(s) in "
                                "raw_data but excluding them from the 10-seed x "
                                "5-sample benchmark",
                                skipped,
                            )
                        pdbs = protocol_pdbs
                    if not pdbs:
                        continue
                    register(method, pdbs, pdb_dir)
                    break

    all_tasks = []
    for method, sources in method_sources.items():
        log.info(f"{method}: {len(sources)} PDB files")
        for p, structure_id in sources:
            all_tasks.append((p, method, structure_id))

    if not all_tasks:
        log.error("No PDB files found.")
        sys.exit(1)

    log.info(f"Processing {len(all_tasks)} structures with {args.workers} workers...")
    all_results = []
    errors = []
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        futures = {pool.submit(_process_single, t): t for t in all_tasks}
        for i, future in enumerate(as_completed(futures)):
            try:
                res = future.result()
            except Exception as e:
                task = futures[future]
                errors.append(f"{task[0]}: {e}")
                continue
            if res is not None:
                all_results.append(res)
            else:
                task = futures[future]
                errors.append(f"{task[0]}: CCTBX returned no result")
            if (i + 1) % 100 == 0:
                log.info(f"  Processed {i + 1}/{len(all_tasks)}")

    # Cleanup BioEmu temp dir — close file handler first
    if bioemu_tmp_dir:
        log.removeHandler(file_handler)
        file_handler.close()
        os.makedirs(run_record_dir, exist_ok=True)
        extraction_log = os.path.join(bioemu_tmp_dir, "extraction.log")
        if os.path.exists(extraction_log):
            shutil.copy2(
                extraction_log,
                os.path.join(run_record_dir, "bioemu_rama.log"),
            )
        log.info(f"Preserved extracted BioEmu frames in {bioemu_tmp_dir}")

    if errors:
        raise RuntimeError(
            f"{len(errors)} Rama worker(s) failed; first errors: {errors[:5]}"
        )

    df = pd.DataFrame(all_results)
    if df.empty:
        raise RuntimeError("no Rama results; canonical output was not replaced")
    if df.duplicated(["method", "structure_id"]).any():
        raise RuntimeError("duplicate deterministic structure IDs")
    df = df.sort_values(["method", "structure_id"]).reset_index(drop=True)
    expected_keys = {(method, structure_id) for _, method, structure_id in all_tasks}
    observed_keys = set(zip(df["method"], df["structure_id"]))
    if len(df) != len(all_tasks) or observed_keys != expected_keys:
        raise RuntimeError(
            "incomplete Rama result set: "
            f"submitted={len(all_tasks)}, returned={len(df)}, "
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
            f"requested methods produced no Rama rows: {sorted(missing_methods)}"
        )
    required_numeric = [
        "rama_favored", "rama_allowed", "rama_outliers", "n_residues",
        "rama_z_whole", "rama_z_whole_sigma",
    ]
    if not np.isfinite(df[required_numeric].to_numpy(dtype=float)).all():
        raise RuntimeError("non-finite required Rama metrics; canonical output was not replaced")
    os.makedirs(run_record_dir, exist_ok=True)
    task_paths = {
        (method, structure_id): pdb
        for pdb, method, structure_id in all_tasks
    }
    provenance = df[["method", "structure_id"]].copy()
    provenance["pdb"] = [
        task_paths[(method, structure_id)]
        for method, structure_id in zip(
            provenance["method"], provenance["structure_id"]
        )
    ]
    _write_csv_atomic(
        provenance,
        os.path.join(run_record_dir, "rama_structure_manifest.csv"),
    )
    out_csv = args.output_csv or os.path.join(results_dir, "rama_scores.csv")
    os.makedirs(os.path.dirname(os.path.abspath(out_csv)), exist_ok=True)
    _write_csv_atomic(df, out_csv)
    log.info(f"Wrote {len(df)} rows to {out_csv}")

    if df.empty or "method" not in df.columns:
        print("\n=== Ramachandran Summary ===")
        print("No valid results produced.")
        return

    print("\n=== Ramachandran Summary ===")
    agg_dict = {
        "n": ("structure_id", "count"),
        "mean_favored%": ("rama_favored", "mean"),
        "mean_outliers%": ("rama_outliers", "mean"),
        "mean_rama_z_whole": ("rama_z_whole", "mean"),
        "mean_rama_z_helix": ("rama_z_helix", "mean"),
        "mean_rama_z_sheet": ("rama_z_sheet", "mean"),
        "mean_rama_z_loop": ("rama_z_loop", "mean"),
    }
    summary = df.groupby("method").agg(**agg_dict).round(2)
    print(summary.to_string())


if __name__ == "__main__":
    main()
