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

`all_combined/` contains publication-ready aggregate CSV/Markdown tables, the
portrait-Letter supplementary table in Word/PDF form, the Figure 10 legend, the
sanitized AF-ClaSeq pure-ensemble audit, and the canonical combined PNG/PDF.
Reusable code lives in `scripts/`, not beside these outputs.

`recovery_passed_structures.csv.gz` is the path-safe, hit-level audit table for
the recovery statistics. It includes every structure passing at least one state
cutoff and every Rama-Z value used to compute the reported mean `|Rama-Z|` values.
Together with the per-case RMSD CSVs, it makes the aggregate recovery counts and
quality means independently recalculable without publishing coordinates.

For AF-ClaSeq, State 1 and State 2 recovery rates use the sizes of their
separately generated pure-state ensembles. A result such as 40 recovered of 40
generated is therefore 100%, never 40 divided by a combined total of 80.

Regenerate the public summaries with:

```bash
python scripts/build_rama_tables.py
python scripts/plot_scatter_grid.py
python scripts/build_recovery_benchmark.py render-existing
python scripts/build_recovery_benchmark_docx.py
```

Validate the release boundary and table invariants with:

```bash
python3 -B tools/validate_public_release.py --strict-artifacts
```
