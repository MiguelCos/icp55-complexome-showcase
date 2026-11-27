# Proteolysis and proteoform-aware complexome profiling pipeline - ICP55 KO complexome showcase

This reanalysis uses public HEK293T mitochondrial complexome data to examine ICP55-dependent N-terminal processing. WT-heavy and ICP55-knockout-light material were mixed 1:1. Four biological pairs were separated by BN-PAGE, with 44 planned slices per pair. The two SILAC channels share each raw acquisition. Replicate 1 fraction 11 and replicate 3 fraction 21 have no submitted RAW file. They remain positions on the planned axis. [Source study](https://doi.org/10.1038/s41594-026-01876-7) · [PXD068519](https://www.ebi.ac.uk/pride/archive/projects/PXD068519)

[Explore all 904 proteins and the four selected N termini in the interactive viewer.](https://miguelcos.github.io/icp55-complexome-showcase/)

## Rebuild the figures

Run from the repository root. This uses the frozen lane-level exports and measured peptide observations.

```sh
Rscript --vanilla examples/NV000/scripts/showcase.R reproduction/showcase
```

| Protein | Adjacent starts | Longer peptide, WT / KO lanes | Mature peptide, WT / KO lanes | Regenerated figures |
|---|---|---|---|---|
| HSPD1 (P10809) | Y26 / A27 | 4 / 4 | 4 / 0 | [HSPD1 profiles](figures/NV000/HSPD1.svg) |
| UQCRC1 (P31930) | F38 / A39 | 0 / 2 | 4 / 0 | [UQCRC1 profiles](figures/NV000/UQCRC1.svg) |
| NDUFAF7 (Q7L592) | F29 / S30 | 0 / 4 | 3 / 0 | [NDUFAF7 profiles](figures/NV000/NDUFAF7.svg) |
| MTERF4 (Q7Z6M4) | L43 / T44 | 0 / 3 | 3 / 0 | [MTERF4 profiles](figures/NV000/MTERF4.svg) |

Each count is out of four real biological lanes per genotype and requires a positive source measurement. A blank intensity denotes an unavailable value. An exported zero is retained in a profile. Each panel pairs the two N-terminal traces with independently quantified total protein. MTERF4 L43 has a tryptic N terminus. The exact peptide IDs and specificity assignments are in the [panel selection](data/NV000/showcase/panels.tsv).

Profiles use R5 measurements selected through the R5v6 viewer. The figure script smooths each lane on native fractions (Gaussian σ = 1 fraction, radius = 3), then averages finite values across available lanes in each condition. It also checks the unsmoothed means and the lane count at every position. The SVGs are new renderings of the reference series. [Lane data](data/NV000/showcase/lane_profiles.tsv) · [Reference profiles](data/NV000/showcase/showcase_reference.tsv)

## Start earlier in the workflow

- For the full conventional R5 pipeline, the six original inputs, the submitted YAML and a source archive of the producing runtime are included. A second configuration runs the current optional native cleavage analysis. [Execution commands](../../docs/RUNNING.md)
- For a new search from instrument data, the raw selection, reconstructed search database, both logged FragPipe workflows, and SILAC-to-PCP conversion are available. [Raw download and FragPipe](docs/fragpipe.md)
- Verify every included study object with `python examples/NV000/scripts/verify_files.py` from the repository root. For provenance, inspect the [file and execution inventory](data/metadata), [figure map](reports/NV000/figure_map.tsv), [reproduction endpoints](reports/NV000/reproduction.json) and [verification record](reports/NV000/verification.md). These follow the proteomics publication-package model v0.1.0. Its structural validator passed. Remaining curation includes the missing archive digests and historical retrieval timestamps. [Validation summary](reports/NV000/publication-validation.json)
