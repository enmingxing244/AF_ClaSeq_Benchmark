# Prediction-method setup

The public case configurations use repository-relative, Git-ignored locations:

```text
packages/<method>/   upstream source checkout
envs/<method>/       Conda environment prefix
raw_data/shared/     checkpoints and databases that cannot be committed
```

Run setup commands from the repository root. The installer defaults match these
paths; an optional first argument changes `packages/` and an optional second
argument changes `envs/`:

```bash
bash setup/install_all.sh
# or, for one method:
bash setup/install_bioemu.sh packages envs
```

The scripts clone pinned upstream revisions where a pin is documented, create
prefix environments such as `envs/bioemu`, and install the corresponding Python
package. They perform network downloads when invoked. They are convenience
bootstrap scripts rather than complete lockfiles, so preserve `conda list
--explicit`, `python -m pip freeze`, source commits, model hashes, CUDA versions,
and the resolved case YAML in the private run record.

## ColabFold prerequisite

SPEACH_AF and AF_Cluster call `envs/colabfold/bin/colabfold_batch`. Install a
ColabFold version compatible with the target CUDA stack into that exact prefix,
following the upstream ColabFold installation documentation. For example, the
prefix should be created explicitly rather than as a named global environment:

```bash
# Confirm the Python/CUDA combination against the selected ColabFold release.
conda create --prefix envs/colabfold python=3.10
conda activate envs/colabfold
# Follow the upstream ColabFold installation and database/model instructions.
envs/colabfold/bin/colabfold_batch --help
```

The SPEACH_AF and AF_Cluster installers intentionally do not install ColabFold,
download its model parameters, or select a cluster-specific CUDA build.

## CCTBX prerequisite

Rama-Z analysis uses CCTBX but prediction environments do not. Create the prefix
named by the public configurations from the supplied solver specification:

```bash
conda env create --prefix envs/cctbx_validate -f environments/cctbx.yml
conda activate envs/cctbx_validate
python -c "import iotbx.pdb, mmtbx.model; from mmtbx.validation import ramalyze"
```

## AlphaFold3 prerequisite

AlphaFold3 installation, model parameters, and databases are not automated by
`install_all.sh`. Review and accept the applicable upstream terms, then follow
the official installation instructions while retaining this logical layout:

```text
packages/alphafold3/                 source checkout
envs/af3/                            runtime environment prefix
raw_data/shared/alphafold3_models/   licensed model parameters
raw_data/shared/alphafold3_database/ sequence databases
```

Never commit model parameters, databases, credentials, license-gated assets, or
machine-resolved configuration. Verify the AlphaFold3 command manually before
submitting generated jobs.

## What remains site-specific

CUDA modules, compilers, Slurm account/partition settings, database paths, and
filesystem performance choices vary by cluster. Copy a case YAML to
`configs/local/per_case/`, resolve those values there, and preserve the exact
private configuration with its scheduler record. Do not replace the sanitized
public configuration with machine-specific values.
