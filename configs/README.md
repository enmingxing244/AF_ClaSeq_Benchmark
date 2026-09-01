# Benchmark configuration

`per_case/` contains the public, machine-neutral scientific configuration for
all 14 systems. It records reference labels, state-specific alignment and RMSD
residue definitions, method settings, and logical archive paths. The recovery
cutoffs used by the combined figure and tables are in
`recovery_cutoffs.yaml`.

Do not put resolved home directories, cluster accounts, environment prefixes,
or private source paths in these files. For an HPC run, copy the relevant YAML
to `configs/local/per_case/` and resolve site-specific settings there. That
directory is ignored by Git, but the exact resolved copy should be retained in
the private run record.

Logical package and environment paths match the default setup layout:
`packages/<method>` and `envs/<method>`. See `setup/README.md` before resolving a
local copy, especially for the separate ColabFold, CCTBX, and AlphaFold3 steps.
The scheduler generator stores job scripts and logs in `run_records/` rather
than alongside scientific method outputs in `raw_data/`.

All coordinate and sequence inputs are inside the ignored `raw_data/` boundary:

```text
raw_data/
├── references/<case>/
├── shared/                  # optional model/database assets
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

Run repository-relative public configs from the repository root. Prediction-job
generation should use the ignored local copy after its paths, scheduler account,
and site modules have been resolved.

Reference residue IDs and predicted-chain positions normally use the same
numbers.  When an experimental structure omits residues or uses an offset
numbering scheme, keep `superposition_indices` and `rmsd_indices` as reference
PDB residue IDs and provide the corresponding 1-based predicted-chain positions
with `target_superposition_positions` and `target_rmsd_positions`.  The two
expanded lists must have equal lengths.  If the target fields are omitted, the
scorer retains the legacy same-index behavior.
