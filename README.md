# AF_ClaSeq Benchmark

Benchmark comparison of **AF_ClaSeq** against six conformational-ensemble prediction methods,
evaluated across **14 protein systems** that adopt two distinct functional states.
Every competing method is run with its **paper-default settings** for a fair comparison that
reflects each method's best-documented performance.

For each method, every released prediction is scored by **Cα-RMSD** to two reference states.
**Ramachandran quality** (CCTBX `ramalyze` + Rama-Z) is reported for the released protocol
sample. The headline result is a conformational-landscape scatter (RMSD→state 1 vs
RMSD→state 2) per method per case.

## Methods

| Method | Input | Key settings | Reference |
|--------|-------|--------------|-----------|
| **AF_ClaSeq** | MSA | Landscape sampling + voting | Xing et al. (2025) |
| **BioEmu** | Sequence | 10,000 samples, v1.1 checkpoint | Lewis et al., *Science* (2025) |
| **AlphaFlow** | MSA | PDB base model, 250 samples, `--self_cond --resample --tmax 1.0 --steps 10` | Jing et al., *ICML* (2024) |
| **Cfold** | MSA + FASTA | `params10000.npy`, 13 samples/cluster, 3 recycles | Bryant & Noé, *Nat. Commun.* (2024) |
| **SPEACH_AF** | MSA | Window = 11, proximity = 4 Å, 3 seeds, all 5 AF2 models | Stein & Mchaourab, *PLoS Comput. Biol.* (2022) |
| **AlphaFold3** | Sequence | 10 seeds × 5 diffusion samples | Abramson et al., *Nature* (2024) |
| **AF-Cluster** | MSA | Sequence clustering + AlphaFold2 | Wayment-Steele et al., *Nature* (2024) |

> See [References](#references) and [`CITATION.cff`](CITATION.cff) for citation metadata.

## Benchmark cases

All 14 systems, with the two reference states (PDB code in parentheses) and the residue
range used for RMSD evaluation:

| Case | State 1 (PDB) | State 2 (PDB) | RMSD residues |
|------|----------------|----------------|----------------|
| **ABL1** | Inactive (6XRG) | Active (6XR6) | 142–166 |
| **AtaR** | Neutralizing (6AJM) | Non-neutralizing (6GTO) | S1: 15–86; S2: 15–70 |
| **CALM_BOVIN** | Bound (1CDL) | Apo (1CLL) | 5–146 |
| **GB98** | 3α conformation (2LHC) | 4β+α conformation (2LHD) | S1: 9–52; S2: 1–56 |
| **GLP1R** | Inactive (6LN2) | Active (6X18) | 317–345 |
| **HRAS** | Active (5P21) | Inactive (4Q21) | 57–75 |
| **KAD_ECOLI** | Ligand-bound / closed (1AKE) | Apo / open (4AKE) | 1–214 |
| **KaiB** | Ground state (2QKE) | Fold-switch state (5JYT) | 1–91 |
| **MurJ** | Inward-open (6NC7) | Outward-facing (6NC9) | 3–471 |
| **PPAC** | Closed (2HAW) | Open (1K23) | 2–308 |
| **RfaH** | α-helical hairpin (5OND) | β-barrel (2LCL) | S1: 1–97 and 118–155; S2: 118–155 |
| **T1214** | PQQ-bound state (9C4O) | Apo state (6V81) | mobile loops 450–472 and 504–519 |
| **XCL1** | Dimeric (2JP1) | Monomeric (2HDM) | 8–52 |
| **pfMATE** | Inward-facing (6FHZ) | Outward-facing (6HFB) | 17–456 |

(T1214 is a CASP16 ensemble target. The benchmark scores the exact processed coordinates
archived as `T1214v1.pdb` and `T1214v2.pdb`; their processing lineage and redistribution
status remain documented release-review items.)

## What is in this repository

```
AF_ClaSeq_Benchmark/
├── configs/                       # public scientific settings and cutoffs
├── docs/                          # reproduction, data, schema, HPC, and provenance guides
├── environments/                  # analysis and CCTBX Conda specifications
├── manifests/                     # checksums and release inventories
├── scripts/                       # reusable analysis and rendering programs
├── setup/                         # pinned per-method installation scripts
├── tools/                         # release validation and migration utilities
├── tests/                         # lightweight validation tests
├── results/                       # tracked, publication-ready derived outputs
│   ├── <case>/
│   │   ├── rmsd_scores.csv         # Cα-RMSD of every released structure to both states
│   │   ├── rama_scores.csv         # released protocol-sample Rama metrics
│   │   ├── summary.md              # per-case summary table
│   │   └── plots/*.png             # per-case figures (scatter, overlay, violins, Rama)
│   └── all_combined/
│       ├── Supplementary_Table_1_CALM_corrected_clean.docx
│       ├── conformational_landscape_final_8seed.pdf
│       ├── conformational_landscape_final_8seed_600dpi.png
│       ├── conformational_landscape_plotted_points.csv.gz
│       ├── figure_audit.{json,md}
│       └── builder, input freeze, selection ledger, and checksums
├── raw_data/                      # ignored coordinates/inputs; external archive
├── run_records/                   # ignored full logs, jobs, candidates, and snapshots
└── legacy/                        # ignored superseded artifacts, preserved locally
```

The reviewed per-structure **CSV spreadsheets**, final figure package, and corrected
supplementary table are tracked in this repository and can be inspected directly. The
large raw structure ensembles are **not** tracked (see
[Data availability](#data-availability)). Superseded trial artifacts are preserved only in
the ignored local `legacy/` tree and are not part of the public release.

### Figures

- **Canonical combined landscape** —
  `results/all_combined/conformational_landscape_final_8seed_600dpi.png` (and `.pdf`):
  7 methods × 14 cases, with GB98 using the predefined AF-ClaSeq seed set 0–7.
- **Per-case figures** — `results/<case>/plots/`:
  `landscape_scatter_panels.png` (per-method panels), `landscape_overlay.png`
  (all methods overlaid), `rmsd_violins.png`, and `rama_comparison.png`.

## Usage

### Option A — view / replot existing results (no GPU, no method installs)

```bash
pip install pandas matplotlib pyyaml tabulate

# Inspect a per-case summary
cat results/KaiB/summary.md

# Regenerate per-case figures from the tracked CSVs
python scripts/plot_landscape.py configs/per_case/KaiB.yaml

# Regenerate the reviewed combined 7×14 landscape package
python results/all_combined/build_final_8seed_figure.py \
  --output-dir results/all_combined
```

### Option B — reproduce from scratch (requires CUDA GPUs)

**1. Install the prediction methods.** A driver script installs the automated
open-source method checkouts and their repository-local prefix environments:

```bash
bash setup/install_all.sh
```

The defaults are the ignored `packages/<method>/` and `envs/<method>/` paths
used by the public configs. ColabFold, CCTBX, and AlphaFold3 require separate
installation and data/license steps; see `setup/README.md` before submitting
prediction jobs.

The methods are cloned at the following pinned commits:

| Method | Repository | Pinned commit |
|--------|-----------|---------------|
| BioEmu | https://github.com/microsoft/bioemu | `945ac453170f5d69057753d528fe5e58f104c29d` |
| AlphaFlow | https://github.com/bjing2016/alphaflow | `0408d7c89dac444a43a9089d7427ce470b0a5e67` |
| Cfold | https://github.com/patrickbryant1/Cfold | `a66406e981ce434b985120f8c40712d17290408c` |
| SPEACH_AF | https://github.com/RSvan/SPEACH_AF | `1287757bd7b67b4225071844ecb2e37e0b1c5cf7` |
| AF-Cluster | https://github.com/HWaymentSteele/AF_Cluster | `6b22451c5a9def576f43824bb5573a9c1faf6c55` |

**AlphaFold3** is set up separately from the official release
(https://github.com/google-deepmind/alphafold3); model weights must be requested from
Google DeepMind. **AF_ClaSeq** is available at
https://github.com/enmingxing244/AF_ClaSeq.

**2. Configure paths.** The configs ship with relative paths and placeholders. For each
`configs/per_case/<case>.yaml`, provide:
- `raw_data/<case>/inputs/` — input FASTA and MSA (`.a3m`)
- `raw_data/references/<case>/` — the two processed reference-state PDBs
- `raw_data/<case>/<method>/` — the per-method predicted ensembles
- copy a case YAML into `configs/local/per_case/` and resolve local environment,
  package, data, and scheduler values there; that directory is ignored by Git

**3. Run the analysis** (paths are resolved relative to the repository root):

```bash
# Cα-RMSD for all methods → results/<case>/rmsd_scores.csv
python scripts/compute_rmsd.py configs/per_case/<case>.yaml --workers 32

# Ramachandran / Rama-Z (requires a CCTBX environment) → results/<case>/rama_scores.csv
python scripts/compute_rama_z.py configs/per_case/<case>.yaml --workers 32

# Per-case figures + summary, then the canonical combined landscape
python scripts/plot_landscape.py configs/per_case/<case>.yaml
python results/all_combined/build_final_8seed_figure.py \
  --output-dir results/all_combined
```

| Step | Script | Output |
|------|--------|--------|
| RMSD | `scripts/compute_rmsd.py` | `results/<case>/rmsd_scores.csv` |
| Rama-Z | `scripts/compute_rama_z.py` | `results/<case>/rama_scores.csv` |
| Per-case plots | `scripts/plot_landscape.py` | `results/<case>/plots/*.png`, `summary.md` |
| Combined landscape | `results/all_combined/build_final_8seed_figure.py` | `results/all_combined/conformational_landscape_final_8seed*` plus point freeze and audits |

## Data availability

- **Analysis results** — per-structure CSV spreadsheets and all figures are included in this
  repository under `results/`.
- **Raw structure ensembles** — download the versioned
  [`AF_ClaSeq_Benchmark_raw_v1` archive from OSU OneDrive](https://buckeyemailosu-my.sharepoint.com/:f:/g/personal/xing_244_osu_edu/IgBlY7zViT3TRpNOvF4_v6BAAThg4OStQIr9NnHD8iZYhU4?e=PcWGqK).
  The archive contains the predicted PDB/CIF/XTC ensembles for every method. After
  downloading it, run `sha256sum -c SHA256SUMS` from the archive root before extraction.
- **Reference structures and input alignments** — included in the same versioned archive.
  Processed references are also listed by checksum in `manifests/reference_structures.csv`;
  the archive-level `SOURCE_INVENTORY.tsv.gz` and `PLOTTED_SOURCE_MAP.tsv.gz` provide the
  source-object inventory and the mapping from final plotted points to raw objects.
  Deposited source identifiers are shown in the [Benchmark cases](#benchmark-cases) table.

This is an owner-controlled deposit rather than a DOI-backed archival record. The OneDrive
sharing link may require Microsoft or OSU authentication or owner approval, depending on
the sharing settings. Availability does not relicense third-party content; review
[THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md) before redistribution.

See [docs/data-availability.md](docs/data-availability.md) for the public/private
boundary and [docs/reproduction.md](docs/reproduction.md) for staged reproduction
instructions. Run `python3 -B tools/validate_public_release.py` before publishing
an updated result set.

## References

Please cite the original publication for each method you use:

- **AF_ClaSeq** — Xing et al. (2025). *AF_ClaSeq.* https://github.com/enmingxing244/AF_ClaSeq
- **BioEmu** — Lewis, S. et al. "Scalable emulation of protein equilibrium ensembles with
  generative deep learning." *Science* (2025).
- **AlphaFlow** — Jing, B., Berger, B. & Jaakkola, T. "AlphaFold meets flow matching for
  generating protein ensembles." *ICML* (2024).
- **Cfold** — Bryant, P. & Noé, F. "Structure prediction of alternative protein conformations."
  *Nature Communications* (2024).
- **SPEACH_AF** — Stein, R. A. & Mchaourab, H. S. "SPEACH_AF: Sampling protein ensembles and
  conformational heterogeneity with AlphaFold2." *PLoS Computational Biology* (2022).
- **AlphaFold3** — Abramson, J. et al. "Accurate structure prediction of biomolecular
  interactions with AlphaFold3." *Nature* (2024).
- **AF-Cluster** — Wayment-Steele, H. K. et al. "Predicting multiple conformations via sequence
  clustering and AlphaFold2." *Nature* (2024).

## License

MIT — see [LICENSE](LICENSE).
