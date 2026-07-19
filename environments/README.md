# Reproducible environments

This directory defines practical environments for the public analysis workflow.
The files are solver specifications, not exact lockfiles: package builds can
change as Conda channels evolve. A release should record the solved environment
with `conda list --explicit` (or generate platform-specific locks with
`conda-lock`) and archive that record alongside the release manifest.

## Analysis and plotting

Create the general analysis environment with:

```bash
conda env create -f environments/analysis.yml
conda activate af-claseq-benchmark-analysis
```

This environment is sufficient to inspect public CSV files, regenerate plots
and Markdown summaries, and render the publication tables. BioEmu trajectory
handling is included for convenience, but it requires the separately supplied
contents of `raw_data/`.

The same Python-only dependencies can be installed with:

```bash
python -m pip install .
python -m pip install '.[trajectory,documents]'
```

## Ramachandran and Rama-Z analysis

CCTBX is distributed most reliably through Conda and is deliberately not
declared as a PyPI dependency in `pyproject.toml`:

```bash
conda env create --prefix envs/cctbx_validate -f environments/cctbx.yml
conda activate envs/cctbx_validate
python -c "import iotbx.pdb, mmtbx.model; from mmtbx.validation import ramalyze"
```

`compute_rama_z.py` must be launched from this environment. The prefix matches
the logical path in `configs/per_case/*.yaml` and is ignored by Git. The CCTBX
solver can be sensitive to platform and Python-version combinations; retain the
explicit package export from the environment that produced a public release.

## External programs

The Word/PDF table builder also invokes programs that are not installed by the
Python metadata:

- Pandoc, discovered from `PATH` by the document scripts;
- `pdfinfo` from Poppler;
- a TrueType font available to ReportLab (Liberation Sans is preferred by the
  current renderer).

Prediction methods have separate and substantially larger environments,
checkpoints, databases, and accelerator requirements. Their installer scripts
under `setup/`, the guidance in `setup/README.md`, and the original method
documentation describe the required layout. The public configs expect method
prefixes below the ignored `envs/` directory, including `envs/colabfold` and
`envs/af3`. Those environments should not be combined with the lightweight
public analysis environment.

## Release capture checklist

For each environment used to create a release, preserve:

1. the YAML specification in this directory;
2. `conda list --explicit` and `python -m pip freeze` output;
3. operating-system, CPU/GPU, CUDA, driver, and scheduler versions;
4. Git commits and checkpoint hashes for every prediction method; and
5. the command, configuration hash, and random seed for every run.

Environment exports can contain local prefixes. Sanitize machine-specific paths
before adding an export to the public repository; retain the exact original in
the private run archive.
