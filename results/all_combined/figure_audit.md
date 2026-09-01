# Final combined-figure audit

**Status: PASS.** The figure contains 145,172 finite plotted structures and zero points are outside the axes.

- GB98 uses seeds **0–7** for both AF-ClaSeq targeted ensembles.
- Each GB98 target has a complete **5 models × 8 seeds = 40 unique structures** grid.
- Seeds 0–7 are the same predefined eight-seed set used by every other benchmark case.
- AlphaFold3 contributes exactly **50 structures per case**.
- Source/config state strings remain unchanged; the displayed MurJ and pfMATE labels omit only their parenthetical PDB accession codes, as requested.
- Visible case labels use **Adenylate kinase** and **Calmodulin**; internal identifiers remain `KAD_ECOLI` and `CALM_BOVIN`.
- Method ordering and colors exactly match the originally supplied figure.
- Exact cutoffs position the dashed lines; labels and visible RMSD ticks are formatted to two decimals.

## Per-panel counts

| Case | BioEmu | AlphaFlow | Cfold | SPEACH_AF | AlphaFold3 | AF_Cluster | AF-ClaSeq State 1 | AF-ClaSeq State 2 | Total | Axis max (Å) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| KAD_ECOLI | 9,557 | 250 | 104 | 315 | 50 | 458 | 40 | 40 | 10,814 | 40.00 |
| ABL1 | 9,151 | 250 | 104 | 375 | 50 | 291 | 40 | 40 | 10,301 | 40.00 |
| GLP1R | 9,389 | 250 | 104 | 540 | 50 | 219 | 40 | 40 | 10,632 | 35.00 |
| KaiB | 9,837 | 250 | 104 | 135 | 50 | 255 | 40 | 40 | 10,711 | 25.00 |
| GB98 | 7,977 | 250 | 104 | 90 | 50 | 7 | 40 | 40 | 8,558 | 40.00 |
| AtaR | 9,469 | 250 | 104 | 120 | 50 | 296 | 40 | 40 | 10,369 | 25.00 |
| HRAS | 9,784 | 250 | 104 | 240 | 50 | 1,000 | 40 | 40 | 11,508 | 35.00 |
| PPAC | 9,808 | 250 | 104 | 420 | 50 | 331 | 40 | 40 | 11,043 | 35.00 |
| CALM_BOVIN | 9,770 | 250 | 104 | 210 | 50 | 1,000 | 40 | 40 | 11,464 | 30.00 |
| RfaH | 6,130 | 250 | 104 | 225 | 50 | 185 | 40 | 40 | 7,024 | 35.00 |
| XCL1 | 9,141 | 250 | 104 | 90 | 50 | 993 | 40 | 40 | 10,708 | 30.00 |
| T1214 | 7,335 | 250 | 92 | 682 | 50 | 215 | 40 | 40 | 8,704 | 50.00 |
| MurJ | 9,744 | 250 | 104 | 615 | 50 | 567 | 40 | 40 | 11,410 | 40.00 |
| pfMATE | 9,812 | 250 | 104 | 630 | 50 | 1,000 | 40 | 40 | 11,926 | 30.00 |

## Reproducibility files

- `conformational_landscape_plotted_points.csv.gz`: exact point-data freeze.
- `gb98_seed_0_7_selection_ledger.tsv`: every GB98 candidate and its selection decision.
- `release_input_freeze.tsv`: hashes and counts for all 14 source RMSD tables.
- `panel_point_counts.tsv`: panel counts, exact cutoffs, full-range axes, and clipping checks.
- `figure_audit.json`: machine-readable audit and artifact hashes.
- `build_final_8seed_figure.py`: executable builder for the complete package.
