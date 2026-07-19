# Data availability and repository boundary

## Public Git repository

All compact derived benchmark results are intended to be public under
`results/`, including:

- per-structure Cα RMSD tables;
- per-structure Ramachandran and Rama-Z tables;
- aggregate recovery and quality metrics;
- per-case summaries and plots;
- combined figures and their legends;
- publication tables in CSV, Markdown, DOCX, and PDF form; and
- sanitized validation and provenance summaries.

These files should be sufficient to inspect the reported measurements and
regenerate plots and tables without downloading the coordinate ensembles.
Public result tables must use stable structure identifiers and must not contain
absolute machine paths.

## External raw-data archive

Large source and generated artifacts belong under the locally available,
Git-ignored `raw_data/` tree. This includes:

- PDB and CIF coordinates produced by prediction methods;
- BioEmu XTC trajectories and topology files;
- AlphaFold/ColabFold confidence JSON, ranking, feature, and other method-native
  scientific data products;
- generated alignments, clustered MSAs, and method work directories;
- prediction checkpoints or database-derived artifacts where redistribution is
  permitted; and
- other method-native scientific products needed to reconstruct or validate a
  prediction ensemble.

Processed reference coordinates are also stored at
`raw_data/references/<case>/`, and benchmark FASTA/MSA inputs at
`raw_data/<case>/inputs/`. Processed references are represented publicly by
`manifests/reference_structures.csv`; an input/archive manifest remains a
requirement for the future external release. None of these files is duplicated
in Git.

The project plans to distribute the reproducibility archive separately, for
example through Google Drive. A durable public release should preferably use a
versioned, citable repository and expose:

1. a stable URL or DOI;
2. archive version and publication date;
3. compressed and uncompressed sizes;
4. SHA-256 checksums for every archive part;
5. a manifest mapping logical case/method identifiers to archive-relative paths;
6. expected structure or trajectory-frame counts; and
7. relevant licensing and terms-of-use notices.

No external download URL is claimed in the current repository until that archive
has been uploaded and independently verified.

## Reference structures and inputs

For every reference state, the release manifest should record the source PDB
identifier or model provenance, chain, source version/download date, processing
steps, residue selection, released filename, and SHA-256 checksum. T1214 model
coordinates require an explicit provenance and redistribution decision because
they are not ordinary deposited PDB entries.

Input FASTA and MSA files should either be included when redistribution is
permitted or listed in a download manifest with source, generation method,
database versions, parameters, and checksums. Reference or input files must not
be silently reconstructed from an investigator's local directory.

## Private operational records

Exact path ledgers, resolved HPC configuration, scheduler account names, job
identifiers, hostnames, and full development transcripts can be important
provenance while still being inappropriate for a public repository. Preserve
them in the ignored `run_records/` tree and an access-controlled run archive.
Generated scheduler scripts, stdout/stderr, verbose method logs, intermediate
tables, correction candidates, and pre-application snapshots belong here as
well. Publish only a sanitized manifest containing logical IDs, versions,
checksums, commands, seeds, and outcomes.

## Third-party terms

The repository's software license does not automatically apply to raw input,
model parameters, databases, prediction outputs, or reference coordinates. In
particular, AlphaFold3 outputs can carry a terms notice supplied with the output.
Keep that notice with the external archive and follow the applicable AlphaFold3
terms before redistribution. See `../THIRD_PARTY_NOTICES.md` for the repository's
non-exhaustive third-party notice.
