# Reproducing the benchmark

The repository separates small, publication-ready derived results from large
coordinate ensembles. This separation supports three useful reproduction
levels. Choose the least expensive level that answers the scientific question.

## Repository conventions

- `results/` contains public derived data: RMSD and Ramachandran CSV files,
  aggregate metrics, Markdown summaries, plots, and publication tables.
- `raw_data/` contains generated or downloaded structures and method work
  products, including PDB, CIF, XTC, confidence, feature, and checkpoint-derived
  scientific files. It is intentionally excluded from Git.
- `run_records/` contains the preserved operational record: generated jobs,
  stdout/stderr, verbose logs, candidates, intermediate calculations, snapshots,
  resolved paths, and migration ledgers. It is also intentionally excluded from Git.
- `configs/per_case/` contains benchmark definitions and logical data locations.
- `raw_data/references/` contains the two processed reference states for each
  system after the external archive is restored. The committed manifest records
  the expected logical path, size, and checksum of each processed coordinate.
- Run commands from the repository root. Several current scripts interpret
  relative paths against the current working directory.

The external raw-data archive URL has not yet been assigned. Until a stable URL
and checksum manifest are published, a clean clone can reproduce public-result
plots and tables but cannot recompute every structure-level score from source
coordinates.

## Level 1: inspect and replot public results

This level requires no GPU and no raw structures.

```bash
git clone https://github.com/enmingxing244/AF_ClaSeq_Benchmark.git
cd AF_ClaSeq_Benchmark
conda env create -f environments/analysis.yml
conda activate af-claseq-benchmark-analysis
```

Inspect a case and regenerate its plots:

```bash
python scripts/plot_landscape.py configs/per_case/KaiB.yaml
```

Regenerate the combined conformational-landscape figure:

```bash
python scripts/plot_scatter_grid.py
```

The combined figure always includes the reviewed case-specific recovery cutoff
lines so its canonical PNG/PDF cannot silently diverge from the figure legend.

Validate and rerender the existing combined recovery tables from the public
aggregate CSV files:

```bash
python scripts/build_recovery_benchmark.py render-existing
```

Create the portrait-Letter Word and PDF versions after installing Pandoc and
Poppler as described in `environments/README.md`:

```bash
python scripts/build_recovery_benchmark_docx.py
```

These commands write into `results/`. For a release audit, compare regenerated
files with a clean checkout by table values and figure-generation metadata;
binary document and image bytes can differ across font, renderer, and platform
versions.

## Level 2: recompute RMSD and Rama-Z from archived structures

Download the future raw-data release and verify every archive checksum before
extraction. The expected top-level layout is:

```text
raw_data/
├── references/<case>/
├── shared/                       # optional databases/model assets
└── <case>/
    ├── inputs/
    ├── af_claseq/
    ├── bioemu/
    ├── alphaflow/
    ├── cfold/
    ├── speach_af/
    ├── alphafold3/
    └── af_cluster/
```

Do not add these files to Git. Keep the archive version and checksum manifest
with the run record.

RMSD analysis uses the state-specific alignment and evaluation residue ranges in
the case YAML:

```bash
conda activate af-claseq-benchmark-analysis
python scripts/compute_rmsd.py configs/per_case/<case>.yaml --workers 32
```

BioEmu is read directly from `samples.xtc` and `topology.pdb` unless a directory
of extracted PDB frames is supplied with `--bioemu-pdbs`.

Ramachandran and Rama-Z analysis requires CCTBX:

```bash
conda env create --prefix envs/cctbx_validate -f environments/cctbx.yml
conda activate envs/cctbx_validate
python scripts/compute_rama_z.py configs/per_case/<case>.yaml --workers 32
```

After both CSV files have been reviewed, regenerate the case plots and combined
figure. The released `rama_scores.csv` files are protocol/sample tables and need
not cover every RMSD row; the gzip-compressed recovery-hit ledger contains every
Rama-Z value used in aggregate recovery means. A full raw-data recomputation may
therefore expand the canonical Rama table. Never replace a public result solely
because a command completed: first validate row counts, method labels, structure
identifiers, finite-score counts, reference hashes, and summary metrics against
the release manifest.

## Level 3: regenerate prediction ensembles

Full prediction regeneration requires method-specific packages, checkpoints,
databases, licenses or terms, CUDA-capable hardware, and a scheduler or equivalent
local orchestration. The setup scripts pin upstream source commits where known,
but they are not complete environment locks. Follow the original method
documentation and `setup/README.md`, then record all resolved package and model
versions. By default, setup scripts create ignored source checkouts under
`packages/` and prefix environments under `envs/`, matching the logical public
configuration. ColabFold, CCTBX, AlphaFold3, licensed model parameters, and large
databases require the separate documented steps and are not installed by
`setup/install_all.sh`.

For a case, first generate scheduler files without submitting them:

```bash
python scripts/generate_sbatch.py configs/local/per_case/<case>.yaml --methods all
```

Review the generated scripts, resource requests, output locations, seeds, model
versions, and local account information before submission. Prediction jobs are
asynchronous; extraction and analysis must wait for all required jobs to finish
successfully. Use scheduler dependencies or submit analysis only after checking
exit codes and expected output counts. Scientific method products remain in
`raw_data/<case>/<method>/`; generated jobs and scheduler stdout/stderr are kept
in the ignored `run_records/<case>/scheduler/<method>/` tree. Use
`--scheduler-dir <private-path>` to select a different run-record location.

## Required validation

A reproducible release should pass all of the following checks:

1. no tracked file contains a user home, HPC project path, scheduler account,
   access token, or private source directory;
2. raw input and reference hashes match the release manifest;
3. every public structure ID is deterministic and resolves through a sanitized
   manifest, without exposing an absolute path;
4. every released Rama row joins to exactly one RMSD row by case, method, and
   structure ID, with no duplicate keys;
5. expected per-method counts and finite-value counts match the release record;
6. state-specific recovery rates equal `100 * recovered / state denominator`;
7. AF-ClaSeq Pure State 1 and Pure State 2 use their separate ensemble
   denominators rather than a combined denominator;
8. `both_states_recovered` agrees with the two state hit counts; and
9. all figures, Markdown summaries, and publication tables are regenerated from
   the reviewed public CSV files.

See `output-schemas.md` for field definitions and `provenance.md` for the run
records that should accompany these checks.
