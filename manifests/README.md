# Release manifests

Manifests provide a public, path-safe description of files that live outside
Git. `reference_structures.csv` records the expected logical archive path, byte
size, and SHA-256 checksum of the 28 processed reference coordinates.
`public_results.csv` records the same integrity information for every committed
artifact under `results/`. `structures/<case>.csv` maps every public RMSD
`(case, method, structure_id)` key to the exact case-relative logical source
locator used to derive its deterministic identifier, without exposing a local
path.

Verify the tracked result inventory at any time with:

```bash
python3 -B tools/build_results_manifest.py --check
```

After restoring `raw_data/references/`, verify or rebuild the reference manifest
with:

```bash
python3 -B tools/build_reference_manifest.py --check
python3 -B tools/build_reference_manifest.py --write
```

Rebuilding or checking the per-structure manifests additionally requires the
ignored absolute-path provenance ledgers retained in `run_records/`:

```bash
python3 -B tools/build_structure_manifests.py --check
```

The `source_sha256` field in the structure manifests is intentionally empty in
this repository version. Coordinate and trajectory-object checksums will be
filled from the immutable released objects when the external raw-data archive
is packaged. Until then, the manifests provide complete key and logical-locator
coverage but do not attest to coordinate-byte identity.

The future external raw-data release should add a versioned archive manifest
covering inputs and every method ensemble, with archive URLs/DOIs and checksums.
Do not place absolute local paths, access tokens, or private download links in a
public manifest.
