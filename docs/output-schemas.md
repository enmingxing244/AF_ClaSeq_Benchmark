# Public output schemas

Public tables use UTF-8 CSV with one header row. Numeric missing values are empty
or `NaN` as produced by pandas unless a table-specific display value is defined.
Distances are in ångströms and percentages are on a 0–100 scale.

## Identifiers and path sanitation

Every per-structure public table should contain the same deterministic
`structure_id` for the same case/method structure. An identifier must not depend
on multiprocessing completion order, a temporary extraction name, or an
absolute path. Recommended inputs to the identifier are a stable archive-relative
logical key and a coordinate or trajectory-frame checksum.

The per-case files in `manifests/structures/` map every public
`(case, method, structure_id)` to the exact case-relative logical source locator
used to derive the identifier. Exact local paths belong only in the private
provenance ledger. Their `source_sha256` values are intentionally empty until
the external raw-data archive is packaged; archive-object checksums must be
added before claiming coordinate-level reproducibility.

Legacy Rama tables used a basename/path field that was neither consistently
private nor unique. The release schema uses the same deterministic
`structure_id` as the RMSD table. The ignored private provenance manifest maps
that identifier to the resolved local path; no absolute path is published.

Canonical method values are:

```text
af_claseq
af_claseq_pure_s1
af_claseq_pure_s2
bioemu
alphaflow
cfold
speach_af
alphafold3
af_cluster
```

## `manifests/structures/<case>.csv`

| Column | Type | Meaning |
|---|---|---|
| `case` | string | Canonical benchmark case. |
| `method` | string | Canonical method or AF-ClaSeq series key. |
| `structure_id` | string | Identifier used by the public per-structure result tables. |
| `logical_source_locator` | string | Path-safe, case-relative archive key used to derive the identifier. |
| `source_sha256` | string | SHA-256 of the released coordinate or trajectory source object; blank pending external archive packaging. |

`tools/build_structure_manifests.py --check` verifies one-to-one coverage of the
public RMSD keys, rejects absolute or parent-traversing locators, and regenerates
every identifier from its logical locator. It never publishes the absolute paths
from the ignored private provenance ledgers.

## `results/<case>/rmsd_scores.csv`

| Column | Type | Meaning |
|---|---|---|
| `method` | string | Canonical method or AF-ClaSeq series key. |
| `structure_id` | string | Public structure identifier within case and method. |
| `rmsd_state1` | float | Cα RMSD to the state 1 reference after the configured state 1 superposition. |
| `rmsd_state2` | float | Cα RMSD to the state 2 reference after the configured state 2 superposition. |

The alignment and evaluation residues can differ by state and are defined in
`configs/per_case/<case>.yaml`. Consumers must not infer them from the CSV alone.

## `results/<case>/rama_scores.csv`

| Column | Type | Meaning |
|---|---|---|
| `method` | string | Canonical method or series key. |
| `structure_id` | string | Deterministic identifier shared with the RMSD table. |
| `rama_favored` | float | Percentage of evaluated residues in favored regions. |
| `rama_allowed` | float | Percentage in allowed regions. |
| `rama_outliers` | float | Percentage classified as outliers. |
| `n_residues` | integer | Number of residues evaluated by `ramalyze`. |
| `rama_z_whole` | float | Whole-structure Rama-Z score. |
| `rama_z_whole_sigma` | float | Reported uncertainty for whole-structure Rama-Z. |
| `rama_z_helix`, `rama_z_sheet`, `rama_z_loop` | float | Secondary-structure-class Rama-Z scores when available. |
| corresponding `*_sigma` columns | float | Reported score uncertainties when available. |

Rama values are produced by CCTBX `mmtbx.validation.ramalyze` and `rama_z`.
Unavailable class-specific scores remain missing rather than being replaced with
zero.

## `results/<case>/summary.md`

This is a derived human-readable table. For every method/series it reports the
row count, best and mean RMSD to both references, and available average Rama
metrics. It is not the primary machine-readable source.

## Combined recovery tables

`results/all_combined/recovery_benchmark_by_series.csv` retains separate
AF-ClaSeq pure-state series. `recovery_benchmark_by_method.csv` presents one row
per displayed method and case. Important columns are:

| Column | Meaning |
|---|---|
| `case`, `entry`, `display_name` | Stable case/method keys and publication label. |
| `state1`, `state2` | Reference-state labels. |
| `cutoff_A` | Case-specific recovery cutoff in ångströms. |
| `n_generated` | General ensemble count; retained for compatibility. |
| `state1_n_generated`, `state2_n_generated` | Denominators used for each state's recovery rate. |
| `best_rmsd_state1_A`, `best_rmsd_state2_A` | Best observed Cα RMSD to each reference. |
| `state1_pass_n`, `state2_pass_n` | Structures at or below the cutoff. |
| `state1_success_rate_pct`, `state2_success_rate_pct` | `100 * pass_n / state_n_generated`. |
| `state1_mean_abs_rama_z`, `state2_mean_abs_rama_z` | Mean whole-structure `abs(Rama-Z)` among recovered structures. |
| `state1_rama_status`, `state2_rama_status` | `complete`, `no_hits`, or `unavailable_source`. |
| `both_states_recovered` | `Yes` only when both state hit counts are positive. |

For AF-ClaSeq, State 1 recovery uses the size of the Pure State 1 ensemble and
State 2 recovery uses the size of the Pure State 2 ensemble. The two independently
generated ensembles must never be summed into one denominator.

The recovery cutoff is defined by `tau_case = min(5.0 Å, D12 / 2)`. If directional
reference-to-reference RMSDs differ because state-specific alignment or
evaluation definitions differ, the smaller directional value is used for `D12`.
Exact stored cutoffs are in `configs/recovery_cutoffs.yaml`.

`recovery_benchmark_table.csv` is the formatted publication view. Its `n/N (%)`
cells are display strings derived from the numeric method table and should not be
used as the primary calculation source.

## `results/all_combined/recovery_passed_structures.csv.gz`

This gzip-compressed CSV is the public hit-level audit ledger. It contains one
row for every recovery-series structure that passes at least one case-specific
state cutoff.

| Column | Meaning |
|---|---|
| `case` | Canonical benchmark case. |
| `series` | Display series (`BioEmu`, `AlphaFlow`, `Cfold`, `SPEACH_AF`, `AlphaFold3`, `AF_Cluster`, or one of the two AF-ClaSeq pure-state series). |
| `structure_id` | Path-safe identifier shared with the case RMSD table. |
| `cutoff_A` | Case-specific cutoff in ångströms. |
| `rmsd_state1`, `rmsd_state2` | Cα RMSDs copied from the public case RMSD table. |
| `passes_state1`, `passes_state2` | Boolean results of `RMSD <= cutoff_A`; at least one is true. |
| `rama_z_whole`, `rama_z_abs` | Whole-structure Rama-Z and its absolute value. Blank only when the source coordinate was unavailable. |
| `rama_source` | `existing`, `recomputed`, or `unavailable_source`. |

Keys are unique by `(case, series, structure_id)`. Conventional-method recovery
rows roll up directly by state. For the displayed AF-ClaSeq method, State 1 rolls
up only the Pure State 1 series and State 2 only the Pure State 2 series, matching
the state-specific denominator policy above. The public-release validator checks
exact RMSD-hit coverage and independently recomputes the aggregate recovery
counts, Rama statuses, and mean `|Rama-Z|` values from this ledger.

## Plot and document products

- `results/<case>/plots/*.png`: per-case visualizations derived from the two
  per-structure CSV files;
- `results/all_combined/scatter_panels_grid.{png,pdf}`: combined landscape;
- `results/all_combined/*.md`: human-readable tables, legends, and audits; and
- selected `*.docx` and `*.pdf`: manuscript-ready supplementary tables.

Every released binary product should be accompanied by the producing script,
input-table hashes, command, software environment, and output checksum in the
release provenance manifest.
