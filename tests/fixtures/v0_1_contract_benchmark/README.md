# Complexome pipeline v0.1 contract benchmark

This fixture is a small, public, deterministic interoperability test.  It
tests the stable exchange boundary, not the implementation-specific details of
CCprofiler feature calling.

The input represents two proteins, each supported by two unmodified peptides,
measured across four fractions in two conditions with two biological
replicates per condition.  `input/existing_pcp.tsv` is deliberately used as
the input format: a framework that reads DIA-NN or FragPipe should first
convert its own search result into the same four-column PCP contract and then
produce the same expected outputs.

## Required agreement

An implementation passes the baseline benchmark when it:

1. accepts all 16 fraction-annotation rows and all 64 PCP rows;
2. preserves four peptide IDs, two protein IDs, the 2,406.5 total intensity,
   and the file-to-condition/replicate/fraction mapping;
3. writes a protein-wide profile matrix equivalent to
   `expected/viewer_profiles.tsv` (column order may differ if identified in
   the accompanying fraction axis);
4. writes metadata with the required four fields in
   `expected/viewer_metadata.json`; and
5. writes a compact per-fraction peptide-evidence table equivalent to
   `expected/fraction_peptide_evidence.tsv`.

The compact evidence table is intentionally peptide-level only: it does not
carry raw spectra, PSM-level scores, or duplicated search-engine fields.  The
compound key is `profile_id + profile_column + peptide_id`.

`release_v0_1/acceptance.json` contains the authoritative numeric and row-count
assertions. Use it with `benchmark_config_verified.yaml`; the older draft
acceptance/evidence files are retained only as construction history.
`benchmark_config.yaml` shows how the fixture maps to the current pipeline.
It contains a calibration table and FASTA so it can also be used for an
implementation's full-path integration testing, but exact proteoform features
and statistics are *not* part of this v0.1 equivalence contract.
