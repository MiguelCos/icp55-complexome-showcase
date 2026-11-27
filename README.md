# Proteolysis and proteoform-aware complexome profiling pipeline - ICP55 KO complexome showcase

This R pipeline follows peptides through native gel fractions. It estimates protein abundance, proposes peptide groups with distinct migration profiles, calls migration peaks and scores co-migrating features. An optional analysis traces peptides with a cleaved terminus across fractions and biological replicates. The shared static viewer lets readers inspect the peptides behind an assignment.

## Explore the data

[Open the full interactive viewer](https://miguelcos.github.io/icp55-complexome-showcase/) to inspect all 904 proteins, or start with HSPD1, UQCRC1, NDUFAF7 or MTERF4.

## Reproduce the four profiles

From the repository root, run the following with R 4.4.3. The figure script uses base R and the included measurements.

```sh
Rscript --vanilla examples/NV000/scripts/showcase.R reproduction/showcase
```

Open the four SVGs in `reproduction/showcase/`. The same directory contains the condition means and detection counts. Each output directory is new. The script checks the calculations against the numerical series from the reference figures.

![HSPD1 Y26 and A27 peptide profiles in WT and ICP55 knockout above independently quantified total HSPD1](examples/NV000/figures/NV000/HSPD1.svg)

| What you want to do | Where to start |
|---|---|
| Understand the NV000 experiment, read the figures or rerun them | [NV000 analysis and figure guide](examples/NV000/README.md) |
| Start at peptide quantification and rerun the conventional pipeline or the optional cleavage analysis | [Native R execution and viewer generation](docs/RUNNING.md) |
| Download the 174 public acquisitions, reconstruct the exact search database and run FragPipe | [Raw files and FragPipe](examples/NV000/docs/fragpipe.md) |
| See which scientific version produced each result and which tests passed | [Pipeline status and evidence](docs/STATUS.md) |
| Adapt a stage or inspect the scientific functions | [Source map and development](docs/RUNNING.md#working-on-the-pipeline) |

The included pipeline snapshot is `81a9e7550dcad616edfd783f3bf8783deca69871`, with viewer build `cv-20261126.2`. The four profile figures use the earlier R5 analysis. The interactive viewer uses the later native cleavage analysis. The NV000 guide identifies the producing run for each figure.

## Citation and license

Miguel Cosenza-Contreras maintains the pipeline. First-party software uses **AGPL-3.0-or-later**. The reanalysis uses the public HEK293T ICP55 study by Kücükköse and colleagues and sequence annotations from UniProt. Please cite the original study when reusing the example. [Software citation](CITATION.cff) · [License](LICENSE.md) · [Scope](LICENSE_SCOPE.md) · [Third-party notices](THIRD_PARTY_NOTICES.md) · [Data attribution](examples/NV000/docs/attribution.md) · [Original study](https://doi.org/10.1038/s41594-026-01876-7)
