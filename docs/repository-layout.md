# Repository organization

The repository separates public scientific products from private operational
provenance. No log, candidate, or intermediate result needs to be discarded to
keep the GitHub view concise.

```text
AF_ClaSeq_Benchmark/
├── configs/           public benchmark definitions and cutoffs
├── docs/              reproduction and policy documentation
├── environments/      lightweight analysis environment specifications
├── manifests/         checksums and external-data inventories
├── scripts/           reusable scientific analysis and rendering code
├── setup/             pinned upstream installers and prerequisite guidance
├── tools/             release checks and administrative utilities
├── tests/             fast validation tests
├── results/           public CSVs, metrics, plots, tables, and documents
├── raw_data/          ignored coordinates, trajectories, inputs, and models
└── run_records/       ignored logs, jobs, candidates, snapshots, and ledgers
```

## Placement rules

- Commit source, scientific configuration, compact derived measurements,
  canonical figures/tables, documentation, tests, and sanitized manifests.
- Keep PDB/CIF/XTC files, method work directories, model assets, and input
  alignments under `raw_data/` for external distribution.
- Keep exact submitted jobs, stdout/stderr, path-bearing ledgers, correction
  candidates, intermediate calculations, verbose logs, pre-application
  snapshots, and caches under `run_records/`.
- Keep generated prediction jobs and scheduler logs under
  `run_records/<case>/scheduler/<method>/`, while their scientific products stay
  under `raw_data/<case>/<method>/`.
- Keep reusable Python programs out of `results/`; result directories contain
  products, not producers.
- Never replace or retire a private artifact until its archive checksum has
  been independently verified.

The dated organization record on the originating analysis system preserves the
pre-migration files, historical scheduler jobs, correction trees, superseded
figures/tables, and private source-path audits. It is ignored by Git and can be
included later in the external provenance archive. This relocation policy is a
preservation policy: no historical artifact should be deleted as part of the
repository cleanup.
