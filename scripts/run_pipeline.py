#!/usr/bin/env python3
"""
AF_ClaSeq Benchmark Pipeline

Main orchestrator:
  1. generate   — Generate sbatch scripts for all 6 methods (GPU jobs)
  2. submit     — Submit method sbatch jobs to SLURM
  3. extract    — Post-process outputs (AlphaFlow multi-model PDB split)
  4. analyze    — Submit a CPU-only Slurm job that runs RMSD + Rama + plot

Generated scheduler files and logs are retained under the Git-ignored
``run_records/<case>/scheduler`` tree rather than beside public results.

Usage:
  python run_pipeline.py configs/per_case/KaiB.yaml --steps generate submit
  python run_pipeline.py configs/per_case/KaiB.yaml --steps analyze
"""

import os
import sys
import subprocess
import argparse
import yaml


SCRIPTS_DIR = os.path.dirname(os.path.abspath(__file__))
BENCHMARK_ROOT = os.path.dirname(SCRIPTS_DIR)

ANALYSIS_CPUS = 32
ANALYSIS_TIME = "02:00:00"
ANALYSIS_WORKERS = 32

ALL_STEPS = ["generate", "submit", "extract", "analyze"]


def run_step(step_name, cmd, env=None):
    """Run a pipeline step, print output, check return code."""
    print(f"\n{'='*60}")
    print(f"  STEP: {step_name}")
    print(f"{'='*60}\n")

    result = subprocess.run(cmd, env=env)
    if result.returncode != 0:
        print(f"\nERROR: Step '{step_name}' failed with code {result.returncode}")
        sys.exit(1)
    print(f"\n  Step '{step_name}' completed successfully.\n")


def _scheduler_dir(cfg):
    configured = cfg.get(
        "scheduler_dir",
        os.path.join("run_records", cfg["case_name"], "scheduler"),
    )
    if not os.path.isabs(configured):
        configured = os.path.join(BENCHMARK_ROOT, configured)
    return os.path.abspath(configured)


def step_generate(config_path):
    with open(config_path) as f:
        cfg = yaml.safe_load(f)
    scheduler_dir = _scheduler_dir(cfg)
    run_step("generate", [
        sys.executable, os.path.join(SCRIPTS_DIR, "generate_sbatch.py"),
        config_path, "--scheduler-dir", scheduler_dir,
    ])


def step_submit(config_path):
    """Submit previously generated sbatch scripts without regenerating them."""
    with open(config_path) as f:
        cfg = yaml.safe_load(f)

    scheduler_dir = _scheduler_dir(cfg)

    import glob
    sbatch_files = sorted(
        glob.glob(os.path.join(scheduler_dir, "**", "run_*.sbatch"), recursive=True)
    )
    sbatch_files = [f for f in sbatch_files if "_group_" not in os.path.basename(f)]
    if not sbatch_files:
        print("ERROR: No sbatch scripts found. Run 'generate' step first.")
        sys.exit(1)

    print(f"Found {len(sbatch_files)} sbatch scripts to submit:")
    for path in sbatch_files:
        method = os.path.basename(os.path.dirname(path))
        result = subprocess.run(["sbatch", path], capture_output=True, text=True)
        if result.returncode == 0:
            print(f"  Submitted {method}: {result.stdout.strip()}")
        else:
            print(f"  FAILED {method}: {result.stderr.strip()}")


def _fix_pdb_element_column(pdb_path):
    """Right-justify element symbol in PDB columns 77-78 for CCTBX compatibility.

    BioPython's PDBIO writes elements left-justified, but CCTBX's rama_z
    requires strict PDB format with right-justified elements in cols 77-78.
    """
    fixed_lines = []
    with open(pdb_path) as f:
        for line in f:
            if line.startswith(("ATOM", "HETATM")) and len(line.rstrip()) >= 77:
                elem = line[76:78].strip()
                if elem:
                    line = line[:76] + elem.rjust(2) + line[78:]
            fixed_lines.append(line)
    with open(pdb_path, "w") as f:
        f.writelines(fixed_lines)


def step_extract(config_path):
    """Extract/split method outputs. BioEmu XTC is streamed during analyze, not extracted here."""
    with open(config_path) as f:
        cfg = yaml.safe_load(f)

    raw_dir = cfg["raw_data_dir"]

    af_dir = os.path.join(raw_dir, "alphaflow")
    af_pdbs = os.path.join(af_dir, "pdbs")
    if os.path.isdir(af_dir):
        raw_pdbs = [f for f in os.listdir(af_dir) if f.endswith(".pdb")]
        if raw_pdbs and not os.path.isdir(af_pdbs):
            pdb_path = os.path.join(af_dir, raw_pdbs[0])
            n_models = _count_models_in_pdb(pdb_path)
            if n_models > 1:
                os.makedirs(af_pdbs, exist_ok=True)
                print(f"Splitting AlphaFlow multi-model PDB ({n_models} models) into pdbs/...")
                _split_multimodel_pdb(pdb_path, af_pdbs)
            else:
                import shutil
                os.makedirs(af_pdbs, exist_ok=True)
                for p in raw_pdbs:
                    shutil.copy2(os.path.join(af_dir, p), af_pdbs)
                print(f"AlphaFlow: copied {len(raw_pdbs)} single-model PDB(s) to pdbs/")
        elif os.path.isdir(af_pdbs):
            print("AlphaFlow: pdbs/ already exists, skipping split")

    # --- AlphaFold3: CIF → PDB conversion ---
    af3_dir = os.path.join(raw_dir, "alphafold3")
    af3_pdbs = os.path.join(af3_dir, "pdbs")
    if os.path.isdir(af3_dir) and not (os.path.isdir(af3_pdbs) and os.listdir(af3_pdbs)):
        cif_files = []
        for root, _, files in os.walk(af3_dir):
            if os.path.normpath(root) == os.path.normpath(af3_dir):
                continue  # skip root-level CIFs (top-ranked copies)
            for f in files:
                if f.endswith(".cif"):
                    cif_files.append(os.path.join(root, f))
        if cif_files:
            try:
                from Bio.PDB import MMCIFParser, PDBIO
                parser = MMCIFParser(QUIET=True)
                io = PDBIO()
                os.makedirs(af3_pdbs, exist_ok=True)
                for i, cif_path in enumerate(sorted(cif_files)):
                    struct = parser.get_structure(f"af3_{i}", cif_path)
                    io.set_structure(struct)
                    pdb_name = os.path.splitext(os.path.basename(cif_path))[0] + ".pdb"
                    out_path = os.path.join(af3_pdbs, pdb_name)
                    io.save(out_path)
                    _fix_pdb_element_column(out_path)
                print(f"AlphaFold3: converted {len(cif_files)} CIF files to PDB in pdbs/")
            except ImportError:
                print("ERROR: BioPython is required for CIF→PDB conversion but is not installed. "
                      "Install it with: pip install biopython")
                sys.exit(1)
    elif os.path.isdir(af3_pdbs) and os.listdir(af3_pdbs):
        print("AlphaFold3: pdbs/ already exists, skipping CIF conversion")

    print("Extraction complete.")


def _count_models_in_pdb(pdb_path):
    count = 0
    with open(pdb_path) as f:
        for line in f:
            if line.startswith("MODEL"):
                count += 1
    return max(count, 1)


def _split_multimodel_pdb(pdb_path, output_dir):
    """Split a multi-MODEL PDB into individual files."""
    current_model = []
    model_idx = 0
    in_model = False
    basename = os.path.splitext(os.path.basename(pdb_path))[0]

    with open(pdb_path) as f:
        for line in f:
            if line.startswith("MODEL"):
                in_model = True
                current_model = []
                continue
            if line.startswith("ENDMDL"):
                out_path = os.path.join(output_dir, f"{basename}_model_{model_idx:04d}.pdb")
                with open(out_path, "w") as out:
                    out.writelines(current_model)
                model_idx += 1
                in_model = False
                continue
            if in_model:
                current_model.append(line)

    if model_idx > 0:
        print(f"  Split into {model_idx} individual PDB files")
    else:
        print("  No MODEL records found; PDB is already single-model")


def step_analyze(config_path, workers=ANALYSIS_WORKERS, submit=True):
    """Generate and submit a CPU-only SLURM job that runs RMSD + Rama + plot."""
    config_path = os.path.abspath(config_path)

    with open(config_path) as f:
        cfg = yaml.safe_load(f)

    try:
        case = cfg["case_name"]
        results_dir = cfg["results_dir"]
        raw_data_dir = cfg["raw_data_dir"]
        slurm_account = cfg["slurm"]["account"]
        colabfold_env = cfg["packages"]["speach_af"]["colabfold_env"]
        cctbx_env = cfg["analysis"]["cctbx_env"]
    except KeyError as e:
        print(f"ERROR: Missing required config key: {e}")
        sys.exit(1)

    for env_path, label in [(colabfold_env, "colabfold"), (cctbx_env, "cctbx")]:
        if not os.path.isdir(env_path):
            print(f"ERROR: {label} env not found at '{env_path}'")
            sys.exit(1)

    os.makedirs(results_dir, exist_ok=True)

    run_record_dir = os.path.join(BENCHMARK_ROOT, "run_records", case)
    scheduler_dir = os.path.join(run_record_dir, "scheduler")
    os.makedirs(scheduler_dir, exist_ok=True)
    sbatch_path = os.path.join(scheduler_dir, "run_analysis.sbatch")

    script = f"""#!/bin/bash
#SBATCH --job-name=bench_analysis_{case}
#SBATCH --account={slurm_account}
#SBATCH --time={ANALYSIS_TIME}
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task={ANALYSIS_CPUS}
#SBATCH --output={scheduler_dir}/slurm_analysis_%j.out
#SBATCH --error={scheduler_dir}/slurm_analysis_%j.err

echo "=== Analysis job for {case} ==="
echo "Node: $(hostname)"
echo "CPUs: {ANALYSIS_CPUS}"
echo "Config: {config_path}"
echo "Start: $(date)"
echo ""

SCRIPTS_DIR="{SCRIPTS_DIR}"
CONFIG="{config_path}"
WORKERS={workers}

eval "$(conda shell.bash hook)"

# --- Step 0: Extract BioEmu XTC once into the ignored raw-data archive ---
BIOEMU_XTC="{raw_data_dir}/bioemu/samples.xtc"
BIOEMU_TOP="{raw_data_dir}/bioemu/topology.pdb"
BIOEMU_FRAMES="{raw_data_dir}/bioemu/extracted_frames"
if [ -f "$BIOEMU_XTC" ] && [ -f "$BIOEMU_TOP" ]; then
    echo "========================================"
    echo "  STEP 0: Preserve/reuse extracted BioEmu frames"
    echo "========================================"
    mkdir -p "$BIOEMU_FRAMES"
    if compgen -G "$BIOEMU_FRAMES/bioemu_frame_*.pdb" > /dev/null; then
        echo "Reusing existing frames in $BIOEMU_FRAMES"
    else
        "{colabfold_env}/bin/python" -c "
import mdtraj as md, os, sys
xtc, top, out = '$BIOEMU_XTC', '$BIOEMU_TOP', '$BIOEMU_FRAMES'
idx = 0
for chunk in md.iterload(xtc, top=top, chunk=500):
    for i in range(chunk.n_frames):
        chunk[i].save_pdb(os.path.join(out, f'bioemu_frame_{{idx:05d}}.pdb'))
        idx += 1
print(f'Extracted {{idx}} frames to {{out}}')
"
        if [ $? -ne 0 ]; then
            echo "ERROR: BioEmu extraction failed"
            exit 1
        fi
    fi
    echo "BioEmu extraction complete: $(date)"
    echo ""
fi

# --- Step 1: RMSD (needs mdtraj + BioPython from colabfold env) ---
echo "========================================"
echo "  STEP 1: Ca-RMSD computation"
echo "========================================"
RMSD_CMD="\\"{colabfold_env}/bin/python\\" \\"$SCRIPTS_DIR/compute_rmsd.py\\" \\"$CONFIG\\" --workers \\"$WORKERS\\" --run-record-dir \\"{run_record_dir}\\""
if [ -d "$BIOEMU_FRAMES" ]; then
    RMSD_CMD="$RMSD_CMD --bioemu-pdbs \\"$BIOEMU_FRAMES\\""
fi
eval $RMSD_CMD
if [ $? -ne 0 ]; then
    echo "ERROR: RMSD step failed"
    exit 1
fi
echo "RMSD step complete: $(date)"
echo ""

# --- Step 2: Rama-Z (needs CCTBX — activate env for reliable exit codes) ---
echo "========================================"
echo "  STEP 2: Ramachandran / Rama-Z analysis"
echo "========================================"
conda activate {cctbx_env}
RAMA_CMD="python \\"$SCRIPTS_DIR/compute_rama_z.py\\" \\"$CONFIG\\" --workers \\"$WORKERS\\" --run-record-dir \\"{run_record_dir}\\""
if [ -d "$BIOEMU_FRAMES" ]; then
    RAMA_CMD="$RAMA_CMD --bioemu-pdbs \\"$BIOEMU_FRAMES\\""
fi
eval $RAMA_CMD
RC=$?
conda deactivate
if [ $RC -ne 0 ]; then
    echo "ERROR: Rama step failed"
    exit 1
fi
echo "Rama step complete: $(date)"
echo ""

# --- Step 3: Plot ---
echo "========================================"
echo "  STEP 3: Generate plots and summary"
echo "========================================"
"{colabfold_env}/bin/python" "$SCRIPTS_DIR/plot_landscape.py" "$CONFIG"
if [ $? -ne 0 ]; then
    echo "ERROR: Plot step failed"
    exit 1
fi
echo "Plot step complete: $(date)"
echo ""

echo "========================================"
echo "  Analysis complete for {case}"
echo "  Results: {results_dir}/"
echo "  End: $(date)"
echo "========================================"
"""

    with open(sbatch_path, "w") as f:
        f.write(script)
    os.chmod(sbatch_path, 0o755)
    print(f"Generated analysis sbatch: {sbatch_path}")

    if submit:
        result = subprocess.run(["sbatch", sbatch_path], capture_output=True, text=True)
        if result.returncode == 0:
            print(f"Submitted analysis job for {case}: {result.stdout.strip()}")
        else:
            print(f"FAILED to submit: {result.stderr.strip()}")
            sys.exit(1)


def main():
    parser = argparse.ArgumentParser(
        description="AF_ClaSeq Benchmark Pipeline",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=f"""
Steps:
  generate  — Generate sbatch scripts for all 6 methods (GPU jobs)
  submit    — Submit method sbatch jobs to SLURM
  extract   — Post-process outputs (AlphaFlow split, AF3 CIF→PDB)
  analyze   — Submit CPU-only SLURM job: RMSD + Rama + plot
              ({ANALYSIS_CPUS} cores, {ANALYSIS_TIME}, {ANALYSIS_WORKERS} workers)

Examples:
  python run_pipeline.py configs/per_case/KaiB.yaml --steps generate submit
  python run_pipeline.py configs/per_case/KaiB.yaml --steps analyze
  python run_pipeline.py configs/per_case/KaiB.yaml  # all steps
        """
    )
    parser.add_argument("config", help="Path to benchmark config YAML")
    parser.add_argument("--steps", nargs="+", choices=ALL_STEPS, default=ALL_STEPS,
                        help="Which steps to run (default: all)")
    parser.add_argument("--workers", type=int, default=ANALYSIS_WORKERS,
                        help=f"Parallel workers for RMSD/Rama (default: {ANALYSIS_WORKERS})")
    parser.add_argument("--no-submit", action="store_true",
                        help="Generate analysis sbatch but don't submit it")
    args = parser.parse_args()

    if not os.path.exists(args.config):
        print(f"ERROR: Config file not found: {args.config}")
        sys.exit(1)

    print(f"Config: {args.config}")
    print(f"Steps:  {', '.join(args.steps)}")

    step_funcs = {
        "generate": lambda: step_generate(args.config),
        "submit": lambda: step_submit(args.config),
        "extract": lambda: step_extract(args.config),
        "analyze": lambda: step_analyze(args.config, args.workers, submit=not args.no_submit),
    }

    for step in args.steps:
        step_funcs[step]()

    print("\n" + "=" * 60)
    print("  Pipeline complete!")
    print("=" * 60)


if __name__ == "__main__":
    main()
