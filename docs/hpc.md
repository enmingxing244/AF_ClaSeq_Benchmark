# HPC and Slurm execution guide

Prediction generation is designed for a Slurm-like GPU cluster, while plotting
and most table rendering can run locally. Cluster configuration is necessarily
site-specific and must remain separate from the public scientific settings.

## Local configuration

Each case configuration contains resource and package fields used by the
scheduler generator. Before running on a cluster, provide local values for:

- scheduler account, partition/QoS if required, CPUs, memory, GPUs, and time;
- Conda environment prefixes;
- method source directories, model weights, and databases;
- reference, input, and raw-data roots; and
- any site module or container initialization.

Do not commit the resolved local configuration. Public examples should contain
placeholders or logical relative paths only. Preserve the exact resolved copy in
the private run record described in `provenance.md`.

The public layout uses repository-local prefixes such as `envs/bioemu`,
`envs/colabfold`, `envs/af3`, and `envs/cctbx_validate`. The setup scripts create
the automated method environments with `conda --prefix`; ColabFold, CCTBX, and
AlphaFold3 require the separate instructions in `setup/README.md`.

## Generate, inspect, then submit

Generate scheduler scripts without submission:

```bash
python scripts/generate_sbatch.py configs/per_case/<case>.yaml --methods all
```

Inspect each generated file for the resolved environment, data root, command,
random seed, resource request, stdout/stderr destination, and expected outputs.
Only then submit explicitly or rerun with `--submit`.

Generated `.sbatch` files and their `.out`/`.err` destinations default to
`run_records/<case>/scheduler/<method>/`. Scientific structures and other method
products continue to use `raw_data/<case>/<method>/`. Select another ignored or
external scheduler record with `--scheduler-dir <private-path>`. These files are
valuable provenance: retain the exact submitted scripts and logs under an
immutable run ID, and do not overwrite the only copy of a failed attempt.

## Dependencies between jobs

Prediction submission is asynchronous. A successful `sbatch` command means that
Slurm accepted the job, not that prediction outputs are complete or valid. The
current orchestration code does not provide a general end-to-end dependency
graph for every method. Do not launch extraction, RMSD, Rama-Z, plots, or tables
until their required prediction jobs have completed successfully.

For automated operation, use `sbatch --dependency=afterok:<jobid>` or an
equivalent workflow engine, and fail the downstream stage if any expected output
is absent, empty, or has the wrong count. Record the dependency graph and final
job states in the private run manifest.

## Analysis jobs

RMSD computation can run in the analysis environment:

```bash
conda activate af-claseq-benchmark-analysis
python scripts/compute_rmsd.py configs/per_case/<case>.yaml --workers "$SLURM_CPUS_PER_TASK"
```

Rama-Z computation must use the CCTBX environment:

```bash
conda activate envs/cctbx_validate
python scripts/compute_rama_z.py configs/per_case/<case>.yaml --workers "$SLURM_CPUS_PER_TASK"
```

Use a site-appropriate worker count and memory request. Large BioEmu trajectories
are streamed, but temporary frame extraction and multiprocessing still require
local scratch space and file descriptors. Point temporary storage at a
run-specific scratch directory and preserve only the required provenance after
successful validation.

## Failure and retry policy

Every scheduler script should eventually use strict shell behavior such as
`set -euo pipefail`, print resolved software versions, and exit nonzero on missing
or incomplete outputs. A retry must receive a new run ID or an explicit attempt
number. Do not overwrite the only copy of a failed log or candidate output.

Before accepting a retried result, compare:

- configuration, input, reference, and checkpoint hashes;
- seed and sample count;
- expected versus observed structures;
- duplicate and zero-byte files;
- finite RMSD/Rama counts; and
- downstream table/figure checksums.

## Information safe for publication

Public run summaries may include scheduler type, generic resource classes,
software/module versions, elapsed time ranges, and logical run IDs. Exact account
names, job IDs, hostnames, node lists, absolute filesystem paths, and environment
prefixes belong in private provenance unless there is a specific reason and
approval to publish them.
