# License scope and excluded material

## First-party code

Unless a file carries a different notice, the original source code, original
first-party documentation, configuration templates, tests, and static-viewer
assets in this repository are licensed under the GNU Affero General Public
License, version 3 or (at your option) any later version (AGPL-3.0-or-later).
The complete license text is in [`LICENSE.md`](LICENSE.md).

This includes the `complexProteoformTerminomics` R package and the first-party pipeline
runtime invoked by the package, command-line wrappers, and container. The AGPL
applies to a modified version made available for remote network interaction as
described in AGPL section 13.

## Excluded material

This statement explains scope; it does not replace a notice in a specific file
or change another project's license. It does not grant rights in:

- CCprofiler, TermineR, the R interpreter, CRAN/Bioconductor packages, Docker
  base images, operating-system packages, Quarto, or other upstream software;
- DIA-NN, FragPipe, MSFragger, Spectronaut, or their search-engine software;
- downloaded reference resources, including UniProt, CORUM, Complex Portal, and
  hu.MAP snapshots; or
- experimental, collaborator, user-supplied, credential, trademark, patent, or
  institutional material.

Those materials remain subject to their own licenses, terms, provenance, and
redistribution permissions. See [`THIRD_PARTY_NOTICES.md`](THIRD_PARTY_NOTICES.md).

## Data and release boundary

A public or SAGA handoff archive must contain only data explicitly cleared for
redistribution, preferably synthetic/minimal test fixtures. A software license
does not authorize redistribution of study data or third-party reference data.
Each published container or release must include applicable notices and a
release-specific software bill of materials.

## Attribution

Retain legal notices required by each applicable license. Scholarly credit
belongs in project authorship/citation material, not as an extra restriction on
AGPL permissions.
