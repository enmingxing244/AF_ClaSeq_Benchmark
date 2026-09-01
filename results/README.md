# Public benchmark results

This directory contains the compact, reviewed outputs intended for the public
repository. It deliberately contains no coordinate files, scheduler output,
candidate corrections, cache files, or absolute source paths.

## Per-case outputs

Each of the 14 case directories contains:

- `rmsd_scores.csv`: per-structure Cα RMSD to both reference states;
- `rama_scores.csv`: released protocol/sample Ramachandran and Rama-Z metrics;
- `summary.md`: a human-readable method summary; and
- `plots/`: the canonical per-case PNG figures.

The two CSV files use the same deterministic `structure_id` when the same
structure was scored by both analyses. Rama tables do not necessarily contain
every RMSD row. Resolved file paths are retained only in the ignored private
provenance manifest.

## Combined outputs

`all_combined/` contains the canonical 8-seed combined PNG/PDF, its exact
145,172-point input freeze, selection ledger, panel counts, checksums, figure
audit, caption, and the final CALM-corrected clean supplementary table. The
figure builder and label-only revision script remain beside the products so the
reviewed package is self-contained; general-purpose analysis utilities remain
under `scripts/`.

The per-case RMSD files retain the complete reviewed ensembles. For the final
combined figure, GB98 AF-ClaSeq is restricted by the frozen ledger to seeds 0–7:
five models per seed, or 40 unique structures for each targeted state. The
other cases already use that same eight-seed basis.

Regenerate and verify the canonical combined package with:

```bash
python results/all_combined/build_final_8seed_figure.py \
  --output-dir results/all_combined
(cd results/all_combined && sha256sum -c SHA256SUMS)
```

Validate the release boundary and table invariants with:

```bash
python3 -B tools/validate_public_release.py --strict-artifacts
```
