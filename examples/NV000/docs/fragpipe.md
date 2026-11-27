# From public RAW files to the R5 input

NV000 re-searched 174 DDA instrument files from PXD068519 in FragPipe 24.0. The February search used WT-heavy and knockout-light signals from the same RAW. The full search took 448.7 minutes on the original Linux system with 32 threads. An IonQuant-only continuation took 55.3 minutes. The project’s saved workflow reflected that later state. Both executable templates here come from the configuration blocks in their respective successful logs. [Study](https://doi.org/10.1038/s41594-026-01876-7) · [PRIDE](https://www.ebi.ac.uk/pride/archive/projects/PXD068519)

## 1. Get the selected acquisitions and database

Run from the repository root. The first command prints the required storage. The second retrieves about 172 GB and records a local SHA-256 and UTC check time for each file. Public PRIDE supplied the byte sizes for all 174 files. Its file records did not provide content checksums. The selection matches the original FragPipe file manifest. The original download invocation and per-file retrieval times were unavailable. [Exact public URLs and sizes](../data/metadata/raw_files.tsv)

```sh
python examples/NV000/scripts/raw_files.py
python examples/NV000/scripts/raw_files.py --raw-dir work/raw --download
python examples/NV000/scripts/search_fasta.py work/search.fasta
python examples/NV000/scripts/raw_files.py --raw-dir work/raw --fasta work/search.fasta --setup work/fragpipe-config
```

The database command reconstructs the exact 41,444-entry human target/decoy/cRAP FASTA used for the search. It combines the bundled human sequence snapshot with a pinned public Cambridge Centre for Proteomics contaminant file and reproduces the original headers and reversed decoys. The final SHA-256 must be `87dea41fd1ada07ac8e857c5d0ac6ff27dd2cb822204c1f555636421593634b8`. R5 uses its original target-only FASTA downstream for peptide coordinates. [Database checksum](../config/fragpipe/search-fasta.sha256) · [Contaminant reference](https://github.com/CambridgeCentreForProteomics/camprotR/blob/197a44685aba5e490cab3877f4ac7ec3ef3e989a/inst/extdata/cRAP_20190401.fasta.gz)

## 2. Search and quantify with FragPipe

Use FragPipe **24.0**, MSFragger **4.4.1**, MSBooster **1.4.14**, Percolator **3.7.1**, Philosopher **5.1.3-RC9** and IonQuant **1.11.20**. Install the tools following their upstream access terms and configure those versions in FragPipe. Set `fragpipe` on your PATH. Run the first command in a fresh result directory. Run the second in that same directory so IonQuant can read the search products.

```sh
mkdir -p work/fragpipe-results
fragpipe --headless --workflow work/fragpipe-config/full-search.workflow --manifest work/fragpipe-config/files.fp-manifest --workdir work/fragpipe-results --threads 32
fragpipe --headless --workflow work/fragpipe-config/requantify.workflow --manifest work/fragpipe-config/files.fp-manifest --workdir work/fragpipe-results --threads 32
```

The searched enzyme was strict trypsin (K/R), with one enzymatic terminus, up to two missed cleavages and peptide length 7–40. Fixed C carbamidomethylation and variable Met oxidation, N-terminal acetylation and SILAC K/R labels are recorded in the workflow files. Philosopher used sequential filtering at 0.01 for PSMs and proteins. IonQuant match-between-runs was off. The four-column manifest uses the original empty experiment and biological-replicate fields and sets each file to DDA. Biological pairing and channel identity enter at the next step. [Logged tasks and timing](../reports/NV000/search-history.json) · [Full settings](../config/fragpipe/full-search.workflow) · [Requantification settings](../config/fragpipe/requantify.workflow) · [Official headless options](https://fragpipe.nesvilab.org/docs/tutorial_headless.html)

## 3. Convert the PSMs into channel-resolved peptide abundance

```sh
Rscript --vanilla examples/NV000/scripts/psm_to_pcp.R work/fragpipe-results/psm.tsv examples/NV000/data/NV000/sample_info.tsv work/nv000_summarized_peptide_quant_long.tsv
```

The adapter classifies an assigned K(+8.014x) or R(+10.008x) as heavy and sends the other assignments to light, following the project analysis. It assigns the N-terminal peptide label, maps run and channel to genotype/replicate/fraction, and sums PSM intensity for each peptide form, sequence, protein and sample. The February search also allowed medium K/R labels. The historical downstream classification has two channels. The conversion adds no extra probability or uniqueness filter. In one directly checked light-channel group, three NHEEEMK PSMs in ICP55 replicate 1 fraction 1 summed to 6,817,093. [Sample and channel map](../data/NV000/sample_info.tsv) · [Measured check](../reports/NV000/silac-check.json)

The original final PSM table was 2,487,773,613 bytes. A [SHA-256 for the final psm.tsv](../config/fragpipe/final-psm.sha256) provides a comparison point for a new search. The archived R5 long table has SHA-256 `723d438cd68e531c33af0139ec02eb62de2e832cbf7af2b1ceed0c560af6670e`. To recompute from the checkpoint, use the staging command in the native execution guide. To evaluate a fresh search, stage a **separate** project, use the newly generated long table at the path specified by its YAML, and record its digest before comparing results. [Native execution](../../../docs/RUNNING.md)
