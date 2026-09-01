# Provenance policy

Reproducibility requires preserving detailed operational records without
publishing machine-specific paths or burying the reviewed results among job
logs. This project therefore uses paired public and private provenance records.

## Public release record

A sanitized release manifest should be committed with every public result set.
JSON, YAML, or TSV is acceptable if the schema is documented and validated. At
minimum, record:

- release name, date, repository commit, and dirty-tree status;
- case and method identifiers;
- benchmark configuration and recovery-cutoff file hashes;
- reference and input logical names, source versions, and SHA-256 checksums;
- external raw-data archive version, URL/DOI, and archive checksums;
- upstream source commits, environment identifiers, model/checkpoint hashes,
  database versions, and random seeds;
- producing command and script commit for every derived artifact;
- expected and observed structure/frame counts and excluded-item counts;
- output path, byte size, SHA-256 checksum, and validation status; and
- a link between each public `structure_id` and a sanitized archive-relative
  source key.

Fields that remain unresolved after deposit must be marked explicitly as pending;
they must not be guessed or silently omitted.

The current `manifests/structures/<case>.csv` files provide the final item for
every public RMSD row and can be checked with
`python3 -B tools/build_structure_manifests.py --check`. Their `source_sha256`
cells remain deliberately blank because these Git-side files define logical IDs,
not archive storage objects. Authoritative object hashes are available in the
external v1 deposit's `SOURCE_INVENTORY.tsv.gz`, and
`PLOTTED_SOURCE_MAP.tsv.gz` joins every plotted `(case, method, structure_id)`
key to its archive-relative object and SHA-256. Blank Git cells therefore do not
mean that released-object hashes are unavailable.

The public manifest must not contain home directories, HPC project paths,
hostnames, scheduler accounts, credentials, private repository locations, or
access-controlled download URLs.

## Private run record

The complete run record should be retained in access-controlled storage. No log,
intermediate table, candidate calculation, or submitted job file should be
discarded merely because it is too verbose for Git. Organize it by immutable run
ID under the ignored project boundary, for example:

```text
run_records/<UTC-date>-<case>-<method>-<short-config-hash>/
├── manifest.json
├── resolved-config/
├── scheduler/
│   ├── submitted.sbatch
│   ├── job.out
│   └── job.err
├── logs/
├── candidates/
├── intermediate/
├── environment/
└── checksums.sha256
```

The private record can contain exact resolved paths, scheduler job IDs, host and
node information, local module state, complete stdout/stderr, pre-apply
snapshots, candidate CSV files, and the absolute-path structure ledger. Preserve
it in the external data archive or another backed-up location; keep only its
sanitized summary in Git. Reorganizing the repository does not authorize deletion
of any private record.

## Stable structure identity

Multiprocessing completion order is not a provenance identity. A structure ID
must be deterministic across reruns and machines. The recommended process is:

1. identify the source by case, method, and archive-relative logical key;
2. normalize the identity convention for trajectory frames and multi-model
   coordinate files;
3. compute a SHA-256 checksum of the released source object or a documented
   canonical-coordinate representation;
4. derive or assign a stable, collision-checked public `structure_id`; and
5. use that same ID in RMSD, Rama, recovery-hit, exclusion, and audit tables.

If a raw file is regenerated and its scientific content changes, assign a new
identity or record a new source version. Never silently reuse an ID for different
coordinates.

## Candidate and correction workflow

Corrections should retain both the proposed candidate and the prior public
state. Before applying a change:

1. write candidates into a run-specific private directory;
2. record source counts, source hashes, commands, and environment;
3. validate keys, counts, finite metrics, and unaffected rows;
4. capture checksums of the pre-apply public files;
5. apply the change atomically; and
6. record post-apply checksums and regenerated downstream products.

The public repository should contain the final reviewed results and a concise
sanitized correction/audit note. Full candidates and snapshots remain in the
private run record.

## Release validation

Before committing a release, scan all proposed public files for absolute paths,
credentials, account names, and job identifiers. Validate table schemas and
one-to-one structure joins, then regenerate all dependent summaries, figures,
and documents. Finally, test from a clean clone that has no access to the
original HPC filesystem.

Archive manifests and checksums should be verified independently before any
local historical copy is retired. Repository organization alone is not a reason
to delete provenance.
