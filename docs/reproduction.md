# Reproducing the benchmark

The repository separates small, publication-ready derived results from large
coordinate ensembles. This separation supports three useful reproduction
levels. Choose the least expensive level that answers the scientific question.

## Repository conventions

- `results/` contains public derived data: RMSD and Ramachandran CSV files,
  Markdown summaries, per-case plots, and the canonical combined figure package.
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

The versioned [`AF_ClaSeq_Benchmark_raw_v1` deposit is available from OSU
OneDrive](https://buckeyemailosu-my.sharepoint.com/:f:/g/personal/xing_244_osu_edu/IgBlY7zViT3TRpNOvF4_v6BAAThg4OStQIr9NnHD8iZYhU4?e=PcWGqK).
It is an owner-controlled deposit and may require Microsoft/OSU authentication
or owner approval. Its `SHA256SUMS`, `MANIFEST.tsv`, `SOURCE_INVENTORY.tsv.gz`,
and `PLOTTED_SOURCE_MAP.tsv.gz` provide package and source-object verification.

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

Regenerate the canonical combined conformational-landscape package:

```bash
python results/all_combined/build_final_8seed_figure.py \
  --output-dir results/all_combined
```

The builder reads the tracked per-case RMSD tables and the sanitized frozen GB98
selection ledger. It writes the canonical PNG/PDF, exact plotted-point freeze,
panel counts, and machine-readable audit together.

These commands write into `results/`. For a release audit, compare regenerated
files with a clean checkout by table values and figure-generation metadata;
binary document and image bytes can differ across font, renderer, and platform
versions.

## Level 2: recompute RMSD and Rama-Z from archived structures

Download `AF_ClaSeq_Benchmark_raw_v1` from the link above and verify every
archive checksum before extraction:

```bash
cd AF_ClaSeq_Benchmark_raw_v1
sha256sum -c SHA256SUMS
```

The 15 compressed parts contain the following restored top-level layout:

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
not cover every RMSD row. A full raw-data recomputation may therefore expand the
canonical Rama table. Never replace a public result solely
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
6. the GB98 selection ledger contains exactly five models for each seed 0–7 and
   each targeted state;
7. the plotted-point freeze and panel-count ledger agree exactly;
8. canonical package checksums verify; and
9. the combined builder succeeds from a clean clone using only tracked files.

See `output-schemas.md` for field definitions and `provenance.md` for the run
records that should accompany these checks.
