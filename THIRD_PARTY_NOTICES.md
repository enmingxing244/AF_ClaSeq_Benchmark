# Third-party notices

The repository's MIT license applies to original code and documentation in this
repository. It does not relicense third-party software, model parameters,
databases, reference structures, input data, or prediction outputs. Users are
responsible for reviewing and following the terms that apply to each component.

This notice is a practical index, not a substitute for the licenses and terms
distributed by the original providers.

## Prediction methods and models

The benchmark uses or evaluates the following independently distributed
projects. Consult their primary repositories and publications for current
licenses, terms, required citations, model-weight access, and redistribution
conditions:

- **AF-ClaSeq** — <https://github.com/enmingxing244/AF_ClaSeq>
- **BioEmu** — <https://github.com/microsoft/bioemu>
- **AlphaFlow** — <https://github.com/bjing2016/alphaflow>
- **Cfold** — <https://github.com/patrickbryant1/Cfold>; its checkpoint is
  distributed separately through the source identified by the project.
- **SPEACH_AF** — <https://github.com/RSvan/SPEACH_AF>
- **AF-Cluster** — <https://github.com/HWaymentSteele/AF_Cluster>
- **ColabFold/AlphaFold2**, used by relevant methods — consult the ColabFold and
  AlphaFold providers for code, parameter, database, and output conditions.
- **AlphaFold3** — <https://github.com/google-deepmind/alphafold3>

AlphaFold3 source code, model parameters, databases, and prediction outputs can
be governed by different terms. AlphaFold3 output directories may include a
provider-supplied output terms notice. Preserve that notice with the raw output
archive and comply with the applicable terms before distributing outputs. This
repository does not grant rights to AlphaFold3 model parameters or outputs.

## Structures, sequences, and benchmark inputs

Reference coordinates derived from Protein Data Bank entries retain their source
attribution and should be accompanied by PDB identifiers, download dates,
processing details, and checksums. Consult the RCSB PDB and wwPDB policies for
current data-use and attribution guidance.

CASP target coordinates, including T1214 reference models, and any externally
generated MSAs or sequence databases can have separate access or redistribution
conditions. They should not be included in a public release until provenance and
redistribution rights have been verified.

## Analysis and document software

The workflow also depends on independently licensed software including Python,
NumPy, pandas, matplotlib, PyYAML, BioPython, MDTraj, CCTBX, ReportLab, Pandoc,
Poppler, Conda, Slurm, and system fonts. Environment specifications identify
technical dependencies; they do not replace the corresponding license notices.

## Citation

Using a derived benchmark table or figure does not remove the obligation to cite
the original prediction methods and source datasets. The repository README lists
the method publications used by this benchmark, and `CITATION.cff` provides the
repository citation metadata.
