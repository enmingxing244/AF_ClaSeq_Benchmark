#!/usr/bin/env python3
"""Generate Slurm jobs while keeping predictions separate from run records.

Scientific method outputs are written below ``raw_data/<case>/``. Generated
``.sbatch`` files and scheduler stdout/stderr are written below the ignored
``run_records/<case>/scheduler/`` tree (or an explicitly selected equivalent).
"""

import argparse
import json
import os

import yaml


REPOSITORY_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def _absolute_config_path(value, base_dir=REPOSITORY_ROOT):
    """Resolve a logical repository-relative config path for a private job."""
    path = os.path.expanduser(value)
    if not os.path.isabs(path):
        path = os.path.join(base_dir, path)
    return os.path.abspath(path)


def _resolve_job_config_paths(cfg):
    """Resolve path-bearing public config fields before rendering Slurm jobs.

    Generated jobs are private run records, so embedding resolved paths is
    intentional. It also keeps nested SPEACH_AF and AF_Cluster submissions
    correct after their setup jobs change working directory.
    """
    cfg["raw_data_dir"] = _absolute_config_path(cfg["raw_data_dir"])
    for key in ("fasta", "msa"):
        if cfg.get("input", {}).get(key):
            cfg["input"][key] = _absolute_config_path(cfg["input"][key])

    path_keys = {
        "conda_env",
        "repo_dir",
        "colabfold_env",
        "source_dir",
        "model_dir",
        "db_dir",
    }
    for package in cfg.get("packages", {}).values():
        if not isinstance(package, dict):
            continue
        for key in path_keys:
            if package.get(key):
                package[key] = _absolute_config_path(package[key])
    return cfg


def _method_directories(raw_dir, scheduler_dir, method):
    """Create and return the scientific-output and scheduler directories."""
    output_dir = os.path.abspath(os.path.expanduser(os.path.join(raw_dir, method)))
    run_dir = os.path.abspath(os.path.expanduser(os.path.join(scheduler_dir, method)))
    os.makedirs(output_dir, exist_ok=True)
    os.makedirs(run_dir, exist_ok=True)
    return output_dir, run_dir


def read_sequence_from_fasta(fasta_path):
    seq_lines = []
    with open(fasta_path) as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                continue
            seq_lines.append(line)
    return "".join(seq_lines)


def get_protein_name_from_fasta(fasta_path):
    with open(fasta_path) as f:
        header = f.readline().strip()
    return header.lstrip(">").split()[0]


def _estimate_bioemu_time(seq_len, num_samples):
    """Estimate wall time for BioEmu based on sequence length and sample count."""
    rate = max(1, 60 * (56 / max(seq_len, 56)) ** 1.5)
    minutes = num_samples / rate + 10
    hours = int(minutes // 60) + 1
    return f"{min(hours, 12):02d}:00:00"


def generate_bioemu_sbatch(cfg, raw_dir, scheduler_dir):
    pkg = cfg["packages"]["bioemu"]
    slurm = cfg["slurm"]
    seq = cfg["input"].get("sequence") or read_sequence_from_fasta(cfg["input"]["fasta"])
    case = cfg["case_name"]
    bioemu_dir, bioemu_run_dir = _method_directories(
        raw_dir, scheduler_dir, "bioemu"
    )
    bioemu_time = _estimate_bioemu_time(len(seq), pkg["num_samples"])

    script = f"""#!/bin/bash
#SBATCH --job-name=bench_bioemu_{case}
#SBATCH --account={slurm['account']}
#SBATCH --gpus-per-node={slurm['gpus_per_node']}
#SBATCH --time={bioemu_time}
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task={slurm['cpus_per_task']}
#SBATCH --output={bioemu_run_dir}/slurm_%j.out
#SBATCH --error={bioemu_run_dir}/slurm_%j.err

module load cuda/12.4.1
eval "$(conda shell.bash hook)"
conda activate {pkg['conda_env']}

cd {pkg['repo_dir']}
export PYTHONPATH={pkg['repo_dir']}/src:$PYTHONPATH

echo "=== BioEmu: {pkg['num_samples']} samples, checkpoint {pkg['ckpt_version']} ==="
python -m bioemu.sample \\
  --sequence {seq} \\
  --num_samples {pkg['num_samples']} \\
  --ckpt_version {pkg['ckpt_version']} \\
  --output_dir {bioemu_dir}/

echo "=== BioEmu complete ==="
ls -lh {bioemu_dir}/
"""
    out_path = os.path.join(bioemu_run_dir, "run_bioemu.sbatch")
    with open(out_path, "w") as f:
        f.write(script)
    os.chmod(out_path, 0o755)
    return out_path


def generate_alphaflow_sbatch(cfg, raw_dir, scheduler_dir):
    pkg = cfg["packages"]["alphaflow"]
    slurm = cfg["slurm"]
    case = cfg["case_name"]
    msa_path = cfg["input"]["msa"]
    fasta_path = cfg["input"]["fasta"]
    seq = cfg["input"].get("sequence") or read_sequence_from_fasta(fasta_path)

    protein_name = get_protein_name_from_fasta(fasta_path)
    if protein_name.isdigit():
        protein_name = f"prot_{protein_name}"

    model_type = pkg.get("model_type", "distilled")
    if model_type == "base":
        flags = []
        if pkg.get("self_cond"):
            flags.append("--self_cond")
        if pkg.get("resample"):
            flags.append("--resample")
        tmax = pkg.get("tmax", 1.0)
        steps = pkg.get("steps", 10)
        flags.extend([f"--tmax {tmax}", f"--steps {steps}"])
        af_extra_flags = " ".join(flags)
    else:
        af_extra_flags = "--noisy_first --no_diffusion"

    af_dir, af_run_dir = _method_directories(
        raw_dir, scheduler_dir, "alphaflow"
    )
    af_msa_dir = os.path.join(af_dir, "msa_dir", protein_name, "a3m")
    input_csv = os.path.join(af_dir, "input.csv")
    af_time = max(pkg['time'], f"{min(max(2, len(seq) // 40), 12):02d}:00:00")

    script = f"""#!/bin/bash
#SBATCH --job-name=bench_af_{case}
#SBATCH --account={slurm['account']}
#SBATCH --gpus-per-node={slurm['gpus_per_node']}
#SBATCH --time={af_time}
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task={slurm['cpus_per_task']}
#SBATCH --output={af_run_dir}/slurm_%j.out
#SBATCH --error={af_run_dir}/slurm_%j.err

module load cuda/12.4.1
eval "$(conda shell.bash hook)"
conda activate {pkg['conda_env']}

export CC=/usr/bin/gcc
export CXX=/usr/bin/g++
export CUDAHOSTCXX=/usr/bin/g++

# Prepare MSA directory structure expected by AlphaFlow
mkdir -p {af_msa_dir}
cp {msa_path} {af_msa_dir}/{protein_name}.a3m

# Prepare input CSV
echo "name,seqres" > {input_csv}
echo "{protein_name},{seq}" >> {input_csv}

cd {pkg['repo_dir']}

echo "=== AlphaFlow: {pkg['samples']} samples, {pkg.get('model_type', 'distilled')} PDB model ==="
python predict.py \\
  --mode alphafold \\
  --input_csv {input_csv} \\
  --msa_dir {af_dir}/msa_dir \\
  --weights {pkg['repo_dir']}/{pkg['weights']} \\
  --samples {pkg['samples']} \\
  {af_extra_flags}\\
  --outpdb {af_dir}/

echo "=== AlphaFlow complete ==="
ls -lh {af_dir}/
"""
    out_path = os.path.join(af_run_dir, "run_alphaflow.sbatch")
    with open(out_path, "w") as f:
        f.write(script)
    os.chmod(out_path, 0o755)
    return out_path


def generate_cfold_sbatch(cfg, raw_dir, scheduler_dir):
    pkg = cfg["packages"]["cfold"]
    slurm = cfg["slurm"]
    case = cfg["case_name"]
    fasta = cfg["input"]["fasta"]
    msa = cfg["input"]["msa"]

    protein_name = get_protein_name_from_fasta(fasta)
    cfold_dir, cfold_run_dir = _method_directories(
        raw_dir, scheduler_dir, "cfold"
    )
    seq = cfg["input"].get("sequence") or read_sequence_from_fasta(fasta)
    cfold_time = f"{min(max(4, len(seq) // 30), 12):02d}:00:00"

    mem_line = f"\n#SBATCH --mem={pkg['mem']}" if pkg.get('mem') else ""

    script = f"""#!/bin/bash
#SBATCH --job-name=bench_cfold_{case}
#SBATCH --account={slurm['account']}
#SBATCH --gpus-per-node={slurm['gpus_per_node']}
#SBATCH --time={cfold_time}
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task={slurm['cpus_per_task']}{mem_line}
#SBATCH --output={cfold_run_dir}/slurm_%j.out
#SBATCH --error={cfold_run_dir}/slurm_%j.err

module load cuda/12.4.1
eval "$(conda shell.bash hook)"
conda activate {pkg['conda_env']}

cd {pkg['repo_dir']}

mkdir -p {cfold_dir}/features

echo "=== Cfold Step 1: Generate MSA/sequence features ==="
python3 ./src/make_msa_seq_feats.py \\
  --input_fasta_path {fasta} \\
  --input_msas {msa} \\
  --outdir {cfold_dir}/features/

echo "=== Cfold Step 2: Predict ({pkg['num_samples_per_cluster']} samples/cluster, {pkg['num_recycles']} recycles) ==="
python3 ./src/predict_with_clusters.py \\
  --feature_dir {cfold_dir}/features/ \\
  --predict_id {protein_name} \\
  --ckpt_params {pkg['repo_dir']}/{pkg['params']} \\
  --num_recycles {pkg['num_recycles']} \\
  --num_samples_per_cluster {pkg['num_samples_per_cluster']} \\
  --outdir {cfold_dir}/

echo "=== Cfold complete ==="
ls -lh {cfold_dir}/
"""
    out_path = os.path.join(cfold_run_dir, "run_cfold.sbatch")
    with open(out_path, "w") as f:
        f.write(script)
    os.chmod(out_path, 0o755)
    return out_path


def generate_speach_af_sbatch(cfg, raw_dir, scheduler_dir):
    pkg = cfg["packages"]["speach_af"]
    slurm = cfg["slurm"]
    case = cfg["case_name"]
    msa = cfg["input"]["msa"]
    fasta = cfg["input"]["fasta"]
    scripts_dir = os.path.dirname(os.path.abspath(__file__))

    protein_name = get_protein_name_from_fasta(fasta)
    colabfold_batch = os.path.join(pkg["colabfold_env"], "bin", "colabfold_batch")
    msas_per_group = pkg.get("msas_per_group", 5)
    group_time = pkg.get("group_time", "01:00:00")
    spaf_dir, spaf_run_dir = _method_directories(
        raw_dir, scheduler_dir, "speach_af"
    )

    setup_script = f"""#!/bin/bash
#SBATCH --job-name=bench_spaf_setup_{case}
#SBATCH --account={slurm['account']}
#SBATCH --gpus-per-node={slurm['gpus_per_node']}
#SBATCH --time=04:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task={slurm['cpus_per_task']}
#SBATCH --output={spaf_run_dir}/slurm_setup_%j.out
#SBATCH --error={spaf_run_dir}/slurm_setup_%j.err

module load cuda/12.4.1
eval "$(conda shell.bash hook)"

COLABFOLD_BATCH={colabfold_batch}
SPAF_DIR={spaf_dir}
SPAF_RUN_DIR={spaf_run_dir}

mkdir -p $SPAF_DIR/initial_colabfold $SPAF_DIR/mutated_msas $SPAF_DIR/raw $SPAF_RUN_DIR

echo "=== SPEACH_AF Step 1: Initial ColabFold run ==="
$COLABFOLD_BATCH {msa} $SPAF_DIR/initial_colabfold --num-seeds 1

INITIAL_PDB=$(find $SPAF_DIR/initial_colabfold -name "*rank_001*.pdb" | head -1)
if [ -z "$INITIAL_PDB" ]; then
    INITIAL_PDB=$(find $SPAF_DIR/initial_colabfold -name "*.pdb" | head -1)
fi
echo "Using PDB: $INITIAL_PDB"

if [ -z "$INITIAL_PDB" ]; then
    echo "ERROR: No PDB file from initial ColabFold run"
    exit 1
fi

echo "=== SPEACH_AF Step 2: Generate mutated MSAs ==="
conda activate {pkg['conda_env']}
python {scripts_dir}/speach_af_scan.py \\
    {msa} \\
    $INITIAL_PDB \\
    $SPAF_DIR/mutated_msas/ \\
    {protein_name} \\
    {pkg['window']} {pkg['proximity']}

echo "Mutated MSAs generated:"
ls $SPAF_DIR/mutated_msas/*.a3m

echo "=== SPEACH_AF Step 3: Split MSAs into groups of {msas_per_group} ==="
cd $SPAF_DIR/mutated_msas
A3M_FILES=($(ls *.a3m | sort))
TOTAL=${{#A3M_FILES[@]}}
GROUP_NUM=1

for (( i=0; i<TOTAL; i+={msas_per_group} )); do
    GROUP_DIR=$SPAF_DIR/mutated_msas/group_$GROUP_NUM
    mkdir -p $GROUP_DIR
    for (( j=i; j<i+{msas_per_group} && j<TOTAL; j++ )); do
        cp "${{A3M_FILES[$j]}}" $GROUP_DIR/
    done
    N_FILES=$(ls $GROUP_DIR/*.a3m | wc -l)
    echo "  group_$GROUP_NUM: $N_FILES A3M files"
    GROUP_NUM=$((GROUP_NUM + 1))
done

TOTAL_GROUPS=$((GROUP_NUM - 1))
echo "Created $TOTAL_GROUPS groups from $TOTAL A3M files"

echo "=== SPEACH_AF Step 4: Submit group prediction jobs ==="
for G in $(seq 1 $TOTAL_GROUPS); do
    GROUP_DIR=$SPAF_DIR/mutated_msas/group_$G
    GROUP_OUT=$SPAF_DIR/raw

    SBATCH_FILE=$SPAF_RUN_DIR/run_speach_af_group_$G.sbatch
    cat > $SBATCH_FILE << 'SBATCH_EOF'
#!/bin/bash
#SBATCH --job-name=bench_spaf_g__GROUP_NUM___{case}
#SBATCH --account={slurm['account']}
#SBATCH --gpus-per-node={slurm['gpus_per_node']}
#SBATCH --time={group_time}
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task={slurm['cpus_per_task']}
#SBATCH --output=__SPAF_RUN_DIR__/slurm_group___GROUP_NUM___%j.out
#SBATCH --error=__SPAF_RUN_DIR__/slurm_group___GROUP_NUM___%j.err

module load cuda/12.4.1
eval "$(conda shell.bash hook)"

echo "=== SPEACH_AF group __GROUP_NUM__: ColabFold (num-seeds={pkg['num_seeds']}) ==="
__COLABFOLD__ __GROUP_DIR__ __GROUP_OUT__ --num-seeds {pkg['num_seeds']}

echo "=== SPEACH_AF group __GROUP_NUM__ complete ==="
SBATCH_EOF

    # Replace placeholders
    sed -i "s|__GROUP_NUM__|$G|g" $SBATCH_FILE
    sed -i "s|__SPAF_RUN_DIR__|$SPAF_RUN_DIR|g" $SBATCH_FILE
    sed -i "s|__COLABFOLD__|$COLABFOLD_BATCH|g" $SBATCH_FILE
    sed -i "s|__GROUP_DIR__|$GROUP_DIR|g" $SBATCH_FILE
    sed -i "s|__GROUP_OUT__|$GROUP_OUT|g" $SBATCH_FILE

    JOB_ID=$(sbatch $SBATCH_FILE 2>&1)
    echo "  Submitted group_$G: $JOB_ID"
done

echo "=== SPEACH_AF setup complete: $TOTAL_GROUPS group jobs submitted ==="
"""
    setup_path = os.path.join(spaf_run_dir, "run_speach_af_setup.sbatch")
    with open(setup_path, "w") as f:
        f.write(setup_script)
    os.chmod(setup_path, 0o755)
    print(f"Generated: {setup_path}")
    return setup_path


def generate_af3_sbatch(cfg, raw_dir, scheduler_dir):
    pkg = cfg["packages"]["alphafold3"]
    slurm = cfg["slurm"]
    case = cfg["case_name"]
    seq = cfg["input"].get("sequence") or read_sequence_from_fasta(cfg["input"]["fasta"])
    msa_path = os.path.abspath(cfg["input"]["msa"])

    af3_dir, af3_run_dir = _method_directories(
        raw_dir, scheduler_dir, "alphafold3"
    )

    import random
    num_seeds = pkg.get("num_seeds", 10)
    num_diffusion_samples = pkg.get("num_diffusion_samples", 5)
    rng = random.Random(42)
    model_seeds = [rng.randint(1, 10000) for _ in range(num_seeds)]

    input_json = {
        "name": case,
        "modelSeeds": model_seeds,
        "sequences": [
            {
                "protein": {
                    "id": "A",
                    "sequence": seq,
                    "unpairedMsaPath": msa_path,
                    "pairedMsa": "",
                    "templates": []
                }
            }
        ],
        "dialect": "alphafold3",
        "version": 2
    }

    json_path = os.path.join(af3_dir, "input.json")
    with open(json_path, "w") as f:
        json.dump(input_json, f, indent=2)

    script = f"""#!/bin/bash
#SBATCH --job-name=bench_af3_{case}
#SBATCH --account={slurm['account']}
#SBATCH --gpus-per-node={slurm['gpus_per_node']}
#SBATCH --time={pkg['time']}
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task={slurm['cpus_per_task']}
#SBATCH --output={af3_run_dir}/slurm_%j.out
#SBATCH --error={af3_run_dir}/slurm_%j.err

module load cuda/12.4.1
module load miniconda3/24.1.2-py310
eval "$(conda shell.bash hook)"
conda activate {pkg['conda_env']}

cd {af3_dir}

echo "=== AlphaFold3: {num_seeds} seeds x {num_diffusion_samples} diffusion samples = {num_seeds * num_diffusion_samples} structures ==="
python {pkg['source_dir']}/run_alphafold.py \\
  --json_path={json_path} \\
  --model_dir={pkg['model_dir']} \\
  --db_dir={pkg['db_dir']} \\
  --output_dir=./ \\
  --num_diffusion_samples={num_diffusion_samples} \\
  --run_data_pipeline=false \\
  --run_inference=true

echo "=== AlphaFold3 complete ==="
ls -lh {af3_dir}/
"""
    out_path = os.path.join(af3_run_dir, "run_alphafold3.sbatch")
    with open(out_path, "w") as f:
        f.write(script)
    os.chmod(out_path, 0o755)
    return out_path


def generate_af_cluster_sbatch(cfg, raw_dir, scheduler_dir):
    pkg = cfg["packages"]["af_cluster"]
    slurm = cfg["slurm"]
    case = cfg["case_name"]
    msa = cfg["input"]["msa"]
    fasta = cfg["input"]["fasta"]

    protein_name = get_protein_name_from_fasta(fasta)
    colabfold_batch = os.path.join(pkg["colabfold_env"], "bin", "colabfold_batch")
    scripts_dir = os.path.join(pkg["repo_dir"], "scripts")
    afc_dir, afc_run_dir = _method_directories(
        raw_dir, scheduler_dir, "af_cluster"
    )
    num_groups = pkg.get("num_groups", 10)
    group_time = pkg.get("group_time", "01:00:00")

    setup_script = f"""#!/bin/bash
#SBATCH --job-name=bench_afc_setup_{case}
#SBATCH --account={slurm['account']}
#SBATCH --time=01:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --output={afc_run_dir}/slurm_setup_%j.out
#SBATCH --error={afc_run_dir}/slurm_setup_%j.err

eval "$(conda shell.bash hook)"

AFC_DIR={afc_dir}
AFC_RUN_DIR={afc_run_dir}
CLUSTERED_DIR=$AFC_DIR/clustered_msas

mkdir -p $AFC_RUN_DIR

# --- Step 1: Cluster MSA (skip if already done) ---
if [ -f "$CLUSTERED_DIR/{protein_name}_cluster_metadata.tsv" ]; then
    echo "Clustering already done, skipping Step 1"
else
    echo "=== AF_Cluster Step 1: Cluster MSA (DBSCAN) ==="
    mkdir -p $CLUSTERED_DIR
    conda activate {pkg['conda_env']}
    cd {scripts_dir}
    python ClusterMSA.py {protein_name} \\
        -i {msa} \\
        -o $CLUSTERED_DIR
    conda deactivate

    if [ ! -f "$CLUSTERED_DIR/{protein_name}_cluster_metadata.tsv" ]; then
        echo "ERROR: Clustering did not complete"
        exit 1
    fi
fi

# --- Step 2: Split cluster MSAs into {num_groups} groups ---
echo "=== AF_Cluster Step 2: Split clusters into {num_groups} groups ==="
A3M_FILES=($(ls $CLUSTERED_DIR/{protein_name}_[0-9][0-9][0-9].a3m 2>/dev/null | sort))
TOTAL=${{#A3M_FILES[@]}}

if [ "$TOTAL" -eq 0 ]; then
    echo "ERROR: No cluster MSAs found"
    exit 1
fi

echo "Found $TOTAL cluster MSAs (excluding controls)"

NUM_GROUPS={num_groups}
if [ "$TOTAL" -lt "$NUM_GROUPS" ]; then
    NUM_GROUPS=$TOTAL
fi
PER_GROUP=$(( (TOTAL + NUM_GROUPS - 1) / NUM_GROUPS ))

IDX=0
for G in $(seq 1 $NUM_GROUPS); do
    GROUP_DIR=$AFC_DIR/groups/group_$G
    mkdir -p $GROUP_DIR
    COUNT=0
    while [ $COUNT -lt $PER_GROUP ] && [ $IDX -lt $TOTAL ]; do
        cp "${{A3M_FILES[$IDX]}}" $GROUP_DIR/
        IDX=$((IDX + 1))
        COUNT=$((COUNT + 1))
    done
    echo "  group_$G: $COUNT MSAs"
done

echo "Created $NUM_GROUPS groups from $TOTAL cluster MSAs"

# --- Step 3: Submit group prediction jobs ---
echo "=== AF_Cluster Step 3: Submit group prediction jobs ==="
for G in $(seq 1 $NUM_GROUPS); do
    GROUP_DIR=$AFC_DIR/groups/group_$G

    SBATCH_FILE=$AFC_RUN_DIR/run_af_cluster_group_$G.sbatch
    cat > $SBATCH_FILE << 'SBATCH_EOF'
#!/bin/bash
#SBATCH --job-name=bench_afc_g__GROUP_NUM___{case}
#SBATCH --account={slurm['account']}
#SBATCH --gpus-per-node={slurm['gpus_per_node']}
#SBATCH --time={group_time}
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task={slurm['cpus_per_task']}
#SBATCH --output=__AFC_RUN_DIR__/slurm_group___GROUP_NUM___%j.out
#SBATCH --error=__AFC_RUN_DIR__/slurm_group___GROUP_NUM___%j.err

module load cuda/12.4.1
eval "$(conda shell.bash hook)"

echo "=== AF_Cluster group __GROUP_NUM__: ColabFold batch prediction ==="
__COLABFOLD__ __GROUP_DIR__ __GROUP_DIR__ --num-models 1

echo "=== AF_Cluster group __GROUP_NUM__ complete ==="
SBATCH_EOF

    sed -i "s|__GROUP_NUM__|$G|g" $SBATCH_FILE
    sed -i "s|__AFC_RUN_DIR__|$AFC_RUN_DIR|g" $SBATCH_FILE
    sed -i "s|__COLABFOLD__|{colabfold_batch}|g" $SBATCH_FILE
    sed -i "s|__GROUP_DIR__|$GROUP_DIR|g" $SBATCH_FILE

    JOB_ID=$(sbatch $SBATCH_FILE 2>&1)
    echo "  Submitted group_$G: $JOB_ID"
done

echo "=== AF_Cluster setup complete: $NUM_GROUPS group jobs submitted ==="
"""
    setup_path = os.path.join(afc_run_dir, "run_af_cluster_setup.sbatch")
    with open(setup_path, "w") as f:
        f.write(setup_script)
    os.chmod(setup_path, 0o755)
    print(f"Generated: {setup_path}")
    return setup_path


def main():
    parser = argparse.ArgumentParser(description="Generate sbatch scripts for benchmark methods")
    parser.add_argument("config", help="Path to benchmark config YAML")
    parser.add_argument("--methods", nargs="+",
                        choices=["bioemu", "alphaflow", "cfold", "speach_af", "alphafold3", "af_cluster", "all"],
                        default=["all"],
                        help="Which methods to generate scripts for")
    parser.add_argument("--submit", action="store_true",
                        help="Submit sbatch jobs after generating scripts")
    parser.add_argument(
        "--scheduler-dir",
        help=(
            "Directory for generated sbatch files and scheduler logs "
            "(default: config scheduler_dir or "
            "run_records/<case>/scheduler)"
        ),
    )
    args = parser.parse_args()

    with open(args.config) as f:
        cfg = _resolve_job_config_paths(yaml.safe_load(f))

    raw_dir = cfg["raw_data_dir"]
    scheduler_dir = _absolute_config_path(
        args.scheduler_dir
        or cfg.get("scheduler_dir")
        or os.path.join("run_records", cfg["case_name"], "scheduler")
    )
    os.makedirs(scheduler_dir, exist_ok=True)

    methods = ["bioemu", "alphaflow", "cfold", "speach_af", "alphafold3", "af_cluster"] if "all" in args.methods else args.methods

    generators = {
        "bioemu": generate_bioemu_sbatch,
        "alphaflow": generate_alphaflow_sbatch,
        "cfold": generate_cfold_sbatch,
        "speach_af": generate_speach_af_sbatch,
        "alphafold3": generate_af3_sbatch,
        "af_cluster": generate_af_cluster_sbatch,
    }

    generated = {}
    for method in methods:
        sbatch_path = generators[method](cfg, raw_dir, scheduler_dir)
        generated[method] = sbatch_path
        print(f"Generated: {sbatch_path}")

    if args.submit:
        import subprocess
        for method, path in generated.items():
            result = subprocess.run(["sbatch", path], capture_output=True, text=True)
            if result.returncode == 0:
                print(f"Submitted {method}: {result.stdout.strip()}")
            else:
                print(f"FAILED {method}: {result.stderr.strip()}")


if __name__ == "__main__":
    main()
