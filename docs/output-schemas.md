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
provenance ledger. Their `source_sha256` values are intentionally empty in the
Git-side logical-ID schema. The external v1 deposit provides those hashes in
`SOURCE_INVENTORY.tsv.gz`, while `PLOTTED_SOURCE_MAP.tsv.gz` joins each final
plotted key to its archive-relative object and SHA-256.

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
| `source_sha256` | string | Intentionally blank in this logical-ID manifest; released-object SHA-256 values are provided by the external v1 inventory and plotted-source map. |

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

## Canonical combined landscape inputs

`results/all_combined/conformational_landscape_plotted_points.csv.gz` freezes
every finite point in the accepted 7-method × 14-case figure. Its columns record
the case, source method/series, stable `structure_id`, and the two plotted RMSDs.
`panel_point_counts.tsv` records the corresponding panel totals.

GB98 AF-ClaSeq uses the predefined seed IDs 0–7 for each targeted state.
`gb98_seed_0_7_selection_ledger.tsv` records all 170 reviewed candidates and the
80 selected structures without publishing local source paths. The builder
validates this ledger against the public per-case RMSD table before plotting.

## Plot and document products

- `results/<case>/plots/*.png`: per-case visualizations derived from the two
  per-structure CSV files;
- `results/all_combined/conformational_landscape_final_8seed_600dpi.png` and
  `conformational_landscape_final_8seed.pdf`: canonical combined landscape;
- `results/all_combined/conformational_landscape_plotted_points.csv.gz` and
  `figure_audit.{json,md}`: exact plotted-point freeze and figure audits;
- `results/all_combined/figure_caption.md`: accepted figure caption; and
- `results/all_combined/Supplementary_Table_1_CALM_corrected_clean.docx`:
  manuscript-ready final supplementary table.

Every released binary product should be accompanied by the producing script,
input-table hashes, command, software environment, and output checksum in the
release provenance manifest.
