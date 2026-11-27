# Third-party notices and release checklist

This is a concise project-level notice index. It does not replace the license
texts supplied with dependencies or a release-specific SBOM.

| Component | Role | Required handling |
|---|---|---|
| R and CRAN/Bioconductor packages | Runtime | `renv.lock` records versions; each image needs an SBOM and license/notice bundle. |
| TermineR 1.4.3 | Upstream annotation | GPL-3.0; pinned to `ab2f5724137491d9af605678d4c3b94940b783a9`. It does not import the `diann` R package. Its local DIA-NN helper logic is an attributed adaptation of `diann-rpackage` under CC BY 4.0; retain TermineR's `LICENSE.note` with any redistributed copy. |
| CCprofiler | Upstream scientific runtime | Installed separately. At the pinned commit DESCRIPTION declares GPL-3 and the repository LICENSE contains Apache-2.0. Consult the upstream maintainers for redistribution terms. [DESCRIPTION](https://github.com/CCprofiler/CCprofiler/blob/31a304359f425f0d947827cea2a510ead7e18150/DESCRIPTION) · [LICENSE](https://github.com/CCprofiler/CCprofiler/blob/31a304359f425f0d947827cea2a510ead7e18150/LICENSE). |
| `diann` R package | Not a runtime dependency | SAGA's Python adapter must not install, import, or call it. TermineR 1.4.3 can be loaded without it; attribution for its independently maintained helper adaptation is in TermineR's `LICENSE.note`. |
| DIA-NN, FragPipe, MSFragger, Spectronaut | External search engines | The pipeline consumes exported results; do not bundle, download, or redistribute engines without their own license review. |
| Reference and study data | Inputs/resources | Preserve original license, version, attribution, provenance, and redistribution clearance. |

## ICP55 KO source snapshot

The [source software inventory](dependencies/source-inventory.tsv) covers the first-party runtime, R, locked R packages and the separately installed search tools used for NV000. The [release record](release.json) identifies the source commit, exact lockfile and historical runtime archive. [NV000 data and reference attribution](examples/NV000/docs/attribution.md)

## Publishing checklist

1. Generate an SBOM from the exact image and lockfile.
2. Bundle or link required license texts and copyright notices.
3. Retain corresponding source and build instructions where copyleft terms
   require them.
4. Record the base-image digest, R version, lockfile hash, upstream SHAs, and
   source-repository revision.
5. Exclude uncleared data and search-engine binaries.
6. Confirm that community and commercial distributions contain only material
   for which the required rights are available.